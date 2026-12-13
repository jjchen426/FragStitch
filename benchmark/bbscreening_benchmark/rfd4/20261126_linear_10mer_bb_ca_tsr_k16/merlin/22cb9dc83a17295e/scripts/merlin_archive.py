#!/usr/bin/env python3
"""Incremental scientific-run archives. Requires existing PyYAML, tar, zstd and HDFS.

Examples (launch detached watch with nohup/setsid so SSH disconnects are harmless):
  nohup python scripts/merlin_archive.py watch --config CONFIG --pid PID \
      --hdfs-root hdfs://... --instance-id INSTANCE > /tmp/archive.log 2>&1 &
  python scripts/merlin_archive.py run --config CONFIG --hdfs-root hdfs://... \
      --instance-id INSTANCE -- python DRIVER --config CONFIG

Archive failures never stop inference. Restore increments in publication order;
apply manifest.deleted only (source_absent is observational). Manifests describe observed state, not scientific
quality: every stable scientific output is eligible, including invalid analyses.
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import time
import uuid

import yaml


EXCLUDED_DIRS = {
    '.git', '__pycache__', '.cache', '.venv', 'venv', 'envs', 'node_modules',
    'model_weights', 'weights', 'downloaded_weights', 'logs', 'log', 'runtime_logs',
    'torchinductor', 'torchinductor_cache', 'triton_cache', 'compile_cache',
    'compiled_cache', 'schedule_cache', 'scheduling_cache', '.pytest_cache',
}
METADATA_SUFFIXES = {'.yaml', '.yml', '.json', '.csv', '.tsv', '.txt', '.toml'}
PATH_KEYS = {'inputs_dir', 'input_dir', 'pdb_list', 'analysis_dir', 'analysis_path',
             'analysis_script', 'dataset_config', 'settings', 'script', 'final_dir',
             'pdb_path', 'reference_json', 'reference_npz', 'receptor_pdb',
             'model_residue_mapping', 'receptor_output_mapping', 'hotspots_mapping'}


def atomic_json(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    with tmp.open('w') as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def stamp(path):
    s = path.lstat()
    return [s.st_size, s.st_mtime_ns]


def identity(s):
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_mode


def inside(path, root):
    return path == root or root in path.parents


def document(path):
    try:
        with path.open() as stream:
            value = yaml.safe_load(stream)
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError, yaml.YAMLError):
        return {}


def process_identity(pid):
    try:
        fields = Path('/proc/%d/stat' % pid).read_text().rsplit(')', 1)[1].split()
        return None if fields[0] == 'Z' else fields[19]
    except (OSError, IndexError):
        return None


class HDFSStore:
    def __init__(self, root):
        self.root = root.rstrip('/')
        self.binary = os.environ.get('MERLIN_ARCHIVE_HDFS') or shutil.which('hdfs')
        if not self.binary and Path('/opt/tiger/arnold/hdfs_client/hdfs').exists():
            self.binary = '/opt/tiger/arnold/hdfs_client/hdfs'

    def command(self, *args):
        if not self.binary:
            raise RuntimeError('HDFS executable unavailable; set MERLIN_ARCHIVE_HDFS')
        return subprocess.run([self.binary, 'dfs', *args], check=True,
                              capture_output=True, text=True, timeout=1800).stdout.strip()

    def exists(self, path):
        try:
            self.command('-test', '-e', path)
            return True
        except subprocess.CalledProcessError:
            return False

    def publish(self, local, name):
        final = self.root + '/' + name
        partial = final + '.partial'
        size = local.stat().st_size
        self.command('-mkdir', '-p', self.root)
        if self.exists(final):
            if int(self.command('-stat', '%b', final)) != size:
                raise RuntimeError('owned final archive has unexpected length')
            return final
        if self.exists(partial) and int(self.command('-stat', '%b', partial)) != size:
            self.command('-rm', partial)
        if not self.exists(partial):
            self.command('-put', str(local), partial)
        if int(self.command('-stat', '%b', partial)) != size:
            raise RuntimeError('HDFS byte-length verification failed')
        self.command('-mv', partial, final)
        return final


class ArchiveEngine:
    def __init__(self, config, project_root, hdfs_root, instance_id, store=None):
        self.project = Path(project_root).resolve()
        self.config = Path(config).resolve()
        if not inside(self.config, self.project):
            raise ValueError('config must be inside project-root')
        data = document(self.config)
        cfg = data.get('benchmark', data.get('benchmark_5mer', data))
        output = next((cfg[k] for k in ('output_dir', 'run_dir', 'run_root') if cfg.get(k)), None)
        if not isinstance(output, str):
            raise ValueError('config requires output_dir, run_dir or run_root')
        self.run = self.resolve(output)
        self.run.mkdir(parents=True, exist_ok=True)
        self.state = self.run / '_work' / 'merlin_archive'
        self.state.mkdir(parents=True, exist_ok=True)
        self.lock = (self.state / 'observer.lock').open('a+')
        try:
            fcntl.flock(self.lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            self.lock.close()
            raise RuntimeError('another archive observer owns this run')
        self.roots = {self.run, self.config.parent}
        for path in (self.project / 'src', self.project / 'run.py', self.project / 'AGENTS.md',
                     self.project / 'scripts' / 'merlin_archive.py',
                     self.project / 'method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model'):
            if path.exists():
                self.roots.add(path)
        self.external_dependencies = []
        self.external_files = {}
        self.path_lists = set()
        self.dependency_seen = {}
        def paths(value):
            if isinstance(value, dict):
                for key, child in value.items():
                    if key in PATH_KEYS and isinstance(child, str):
                        candidate = (self.config.parent / child).resolve()
                        if inside(candidate, self.project):
                            self.roots.add(candidate)
                            if key == 'pdb_list':
                                self.path_lists.add(candidate)
                        else:
                            self.external_dependencies.append({'key': key, 'path': child})
                    paths(child)
            elif isinstance(value, list):
                for child in value:
                    paths(child)
        paths(data)
        self.store = store or HDFSStore(hdfs_root.rstrip('/') + '/' + instance_id)
        self.instance = instance_id
        self.pending_path = self.state / 'pending.json'
        self.cursor_path = self.state / 'cursor.json'
        self.cursor = document(self.cursor_path).get('inventory', {})
        self.previous = {}
        self.last_success = time.monotonic()
        self.last_error = None
        self.deferred = []
        self.skipped_links = []

    def resolve(self, value):
        path = (self.config.parent / value).resolve()
        if not inside(path, self.project):
            raise ValueError('configured run path must be inside project-root: ' + str(path))
        return path

    def excluded(self, path):
        rel = path.relative_to(self.project)
        name = path.name.lower()
        return (inside(path, self.state) or any(part.lower() in EXCLUDED_DIRS for part in rel.parts)
                or name.endswith(('.log', '.out', '.err', '.pyc', '.pyo', '.lock', '.partial', '.tmp'))
                or re.search(r'\.(log|out|err|stdout|stderr)(\.|$)', name)
                or name in {'stdout', 'stderr'} or name.startswith(('stdout.', 'stderr.', '.env')))

    def scan(self):
        found, visited = {}, set()
        self.skipped_links = []
        def visit(path):
            if path in visited or self.excluded(path):
                return
            visited.add(path)
            try:
                s = path.lstat()
                if stat.S_ISLNK(s.st_mode):
                    target = path.resolve()
                    if not inside(target, self.project) or self.excluded(target):
                        self.skipped_links.append(str(path.relative_to(self.project)))
                        return
                    found[str(path.relative_to(self.project))] = [s.st_size, s.st_mtime_ns]
                    visit(target)
                elif stat.S_ISDIR(s.st_mode):
                    for child in sorted(path.iterdir()):
                        visit(child)
                elif stat.S_ISREG(s.st_mode):
                    found[str(path.relative_to(self.project))] = [s.st_size, s.st_mtime_ns]
            except FileNotFoundError:
                pass
            except RuntimeError:
                self.skipped_links.append(str(path.relative_to(self.project)))
        for root in sorted(self.roots):
            visit(root)
        # Discover explicit file dependencies without walking external directories.
        def dependency(value, origin, key):
            if not isinstance(value, str) or not value:
                return
            candidate = (origin.parent / value).resolve()
            if not candidate.exists() and not Path(value).is_absolute():
                candidate = (self.config.parent / value).resolve()
            if inside(candidate, self.project):
                self.roots.add(candidate)
                visit(candidate)
                return
            entry = {'source': str(origin.relative_to(self.project)), 'key': key, 'path': value}
            if (inside(candidate, self.project.parent / 'Dpep_benchmark') and candidate.is_file()
                    and candidate.name.lower().endswith(('.pdb', '.cif', '.pdb.gz', '.cif.gz'))):
                relative = str(self.state.relative_to(self.project) / 'external_inputs' /
                               candidate.relative_to(self.project.parent))
                self.external_files[relative] = candidate
                entry.update(archive_path=relative,
                             restore_relative_to_project_parent=str(candidate.relative_to(self.project.parent)))
            if entry not in self.external_dependencies:
                self.external_dependencies.append(entry)
        def walk(value, origin):
            if isinstance(value, dict):
                for key, item in value.items():
                    if key in PATH_KEYS:
                        dependency(item, origin, key)
                    walk(item, origin)
            elif isinstance(value, list):
                for item in value:
                    walk(item, origin)
        inspected = set()
        while True:
            remaining = set(found) - inspected
            if not remaining:
                break
            for relative in sorted(remaining):
                inspected.add(relative)
                origin = self.project / relative
                if self.dependency_seen.get(relative) == found[relative]:
                    continue
                self.dependency_seen[relative] = found[relative]
                try:
                    if origin in self.path_lists:
                        for line in origin.read_text().splitlines():
                            if line.strip() and not line.lstrip().startswith('#'):
                                dependency(line.strip(), origin, 'pdb_list_entry')
                    elif origin.suffix.lower() in {'.yaml', '.yml', '.json'} and origin.stat().st_size < 16 * 1024 * 1024:
                        walk(document(origin), origin)
                    elif origin.suffix.lower() in {'.csv', '.tsv'}:
                        with origin.open() as stream:
                            reader = csv.DictReader(stream, delimiter='\t' if origin.suffix == '.tsv' else ',')
                            fields = PATH_KEYS.intersection(reader.fieldnames or [])
                            if fields:
                                for row in reader:
                                    for key in fields:
                                        dependency(row.get(key), origin, key)
                except (OSError, UnicodeError, csv.Error):
                    pass
        for relative, source in self.external_files.items():
            try:
                found[relative] = stamp(source)
            except FileNotFoundError:
                pass
        return found

    def observed_state(self):
        result = {}
        for name in ('run.yaml', 'run.yml', 'run.json'):
            value = document(self.run / name)
            if value:
                result[name] = value
        return result

    @staticmethod
    def signatures(state):
        stages, counts = [], []
        for name, value in sorted(state.items()):
            stages.append((name, value.get('stage'), value.get('status'), value.get('current_model')))
            counts.append((name, value.get('completed_complexes'), value.get('completed_jobs')))
            for model, details in sorted((value.get('models') or {}).items()):
                if isinstance(details, dict):
                    stages.append((model, details.get('execution_status')))
                    counts.append((model, details.get('completed_complexes'), details.get('completed_jobs')))
        return repr(stages), repr(counts)

    def metadata(self, relative, expected):
        path = self.external_files.get(relative, self.project / relative)
        return path.suffix.lower() in METADATA_SUFFIXES and expected[0] <= 64 * 1024 * 1024

    def copy_stable(self, relative, expected, destination):
        source = self.external_files.get(relative, self.project / relative)
        before = source.lstat()
        if [before.st_size, before.st_mtime_ns] != expected:
            return False
        destination.parent.mkdir(parents=True, exist_ok=True)
        if stat.S_ISLNK(before.st_mode):
            target = source.resolve()
            if not inside(target, self.project):
                return False
            os.symlink(os.path.relpath(target, source.parent), destination)
        else:
            with source.open('rb') as reader, destination.open('wb') as writer:
                if identity(os.fstat(reader.fileno())) != identity(before):
                    return False
                shutil.copyfileobj(reader, writer, length=1024 * 1024)
                if identity(os.fstat(reader.fileno())) != identity(before):
                    return False
            os.chmod(destination, stat.S_IMODE(before.st_mode))
            os.utime(destination, ns=(before.st_atime_ns, before.st_mtime_ns))
        return identity(source.lstat()) == identity(before)

    def status(self, **extra):
        atomic_json(self.state / 'status.json', dict(
            updated_at=time.time(), instance_id=self.instance, last_error=self.last_error,
            deferred=self.deferred, **extra))

    def snapshot(self, reason, inventory, observed, startup=False, terminal=False):
        """Capture coherent bytes first; tar/upload never holds scientific-file locks."""
        if self.pending_path.exists():
            self.publish_pending()
        changed = [key for key, value in inventory.items() if self.cursor.get(key) != value]
        if 'stage' in reason or terminal:
            changed += [key for key in inventory if '/analysis/' in key or '/analysis_tables/' in key
                        or Path(key).suffix.lower() in {'.csv', '.tsv'}]
        candidates = sorted(set(changed))
        source_absent = sorted(set(self.cursor) - set(inventory))
        deleted = []  # Delay restore tombstones until every changed file is captured.
        accepted, links = {}, {}
        self.deferred = []
        staging = self.state / 'staging'
        staging.mkdir(exist_ok=True)
        folder = tempfile.mkdtemp(prefix='snapshot-', dir=staging)
        work = Path(folder)
        try:
            tree = work / 'tree'
            tree.mkdir()
            candidates.sort(key=lambda key: not self.metadata(key, inventory[key]))
            locks = []
            metadata_locked = True
            for lock_path in sorted((self.run / '_work').glob('*/analysis_tables.lock')):
                handle = lock_path.open('r')
                try:
                    fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
                    locks.append(handle)
                except BlockingIOError:
                    handle.close()
                    metadata_locked = False
                    break
            lock_started = time.monotonic()
            for relative in candidates:
                is_metadata = self.metadata(relative, inventory[relative])
                if locks and (not is_metadata or time.monotonic() - lock_started > 0.5):
                    for handle in locks:
                        handle.close()
                    locks.clear()
                    metadata_locked = False
                if is_metadata and not metadata_locked:
                    self.deferred.append(relative)
                    continue
                source = self.external_files.get(relative, self.project / relative)
                try:
                    in_run = inside(source, self.run) and relative not in self.external_files
                    if (in_run and not is_metadata
                            and self.previous.get(relative) != inventory[relative]):
                        self.deferred.append(relative)
                        continue
                    # Startup includes config/input/source immediately; results wait for catch-up.
                    if startup and in_run:
                        self.deferred.append(relative)
                        continue
                    target = tree / relative
                    if not self.copy_stable(relative, inventory[relative], target):
                        target.unlink(missing_ok=True)
                        self.deferred.append(relative)
                        continue
                    accepted[relative] = inventory[relative]
                    if source.is_symlink():
                        links[relative] = os.readlink(source)
                except (FileNotFoundError, OSError) as exc:
                    target = tree / relative
                    target.unlink(missing_ok=True)
                    self.deferred.append(relative)
            for handle in locks:
                handle.close()
            deleted = source_absent if not self.deferred else []
            snapshot_id = time.strftime('%Y%m%dT%H%M%SZ', time.gmtime()) + '-' + uuid.uuid4().hex[:12]
            manifest_rel = str(self.state.relative_to(self.project) / 'manifests' / (snapshot_id + '.json'))
            manifest = dict(snapshot_id=snapshot_id, reason=reason, instance_id=self.instance,
                            created_at=time.time(), config=str(self.config.relative_to(self.project)),
                            run=str(self.run.relative_to(self.project)), observed_state=observed,
                            inventory=accepted, deleted=deleted, source_absent=source_absent, deferred=self.deferred,
                            skipped_links=self.skipped_links, original_symlinks=links,
                            external_dependencies=self.external_dependencies,
                            previous_archive=document(self.cursor_path).get('archive'),
                            restore_external_inputs='Copy each external dependency archive_path to the listed restore_relative_to_project_parent beneath the restored project parent; configs are unchanged.',
                            scientific_completion_inferred=False)
            (tree / manifest_rel).parent.mkdir(parents=True, exist_ok=True)
            atomic_json(tree / manifest_rel, manifest)
            archive = work / (snapshot_id + '.tar.zst')
            subprocess.run(['tar', '--use-compress-program=zstd -T2', '-cf', str(archive),
                            '-C', str(tree), '.'], check=True, capture_output=True, timeout=1800)
            # Copied metadata is coherent at capture time; raw files must remain stable
            # through packing. A changing pack is never published or checkpointed.
            for relative, expected in accepted.items():
                if inside(self.project / relative, self.run) and not self.metadata(relative, expected):
                    if stamp(self.external_files.get(relative, self.project / relative)) != expected:
                        raise RuntimeError('scientific file changed during packing: ' + relative)
            atomic_json(self.pending_path, dict(archive=str(archive.relative_to(self.project)),
                        inventory=accepted, deleted=deleted, source_absent=source_absent, deferred=self.deferred,
                        reason=reason, terminal=terminal, snapshot_id=snapshot_id))
            return self.publish_pending()
        finally:
            for handle in locals().get('locks', []):
                handle.close()
            # Retain a ready package on failed publication for exact-name retries.
            pending = document(self.pending_path)
            if pending.get('archive') != str((work / (locals().get('snapshot_id', '') + '.tar.zst')).relative_to(self.project)):
                shutil.rmtree(work, ignore_errors=True)

    def publish_pending(self):
        pending = document(self.pending_path)
        archive = self.project / pending['archive']
        remote = self.store.publish(archive, archive.name)
        updated = dict(self.cursor)
        for key in pending['deleted']:
            updated.pop(key, None)
        updated.update(pending['inventory'])
        atomic_json(self.cursor_path, dict(inventory=updated, archive=remote,
                    snapshot_id=pending['snapshot_id']))
        self.cursor = updated
        self.last_success = time.monotonic()
        self.last_error = None
        self.deferred = pending['deferred']
        self.status(archive=remote, reason=pending['reason'], publication='published',
                    terminal=pending['terminal'], pending=bool(self.deferred))
        self.pending_path.unlink()
        shutil.rmtree(archive.parent)
        print(json.dumps({'archive': remote, 'reason': pending['reason'],
                          'files': len(pending['inventory']), 'deferred': len(self.deferred)}), flush=True)
        return remote

    def attempt(self, reason, inventory, observed, **kwargs):
        try:
            self.snapshot(reason, inventory, observed, **kwargs)
            return True
        except Exception as exc:
            self.last_error = '%s: %s' % (type(exc).__name__, exc)
            self.status(reason=reason, publication='failed', pending=True,
                        terminal=kwargs.get('terminal', False))
            print('archive retry pending: ' + self.last_error, file=sys.stderr, flush=True)
            return False

    def close(self):
        self.lock.close()


def run_observer(engine, alive, args, stop):
    inventory = engine.scan()
    observed = engine.observed_state()
    okay = engine.attempt('startup', inventory, observed, startup=True)
    engine.previous = inventory
    last_stage, last_count = engine.signatures(observed)
    count_since = None
    catchup = True
    pending = None if okay else 'startup-retry'
    retry_at = time.monotonic() + args.poll_seconds
    backoff = args.poll_seconds
    while alive() and (getattr(args, 'mode', 'watch') == 'run' or not stop[0]):
        time.sleep(args.poll_seconds)
        inventory = engine.scan()
        observed = engine.observed_state()
        stage, count = engine.signatures(observed)
        now = time.monotonic()
        if stage != last_stage:
            if pending == 'stable-file-followup':
                retry_at = now
            pending = 'stage-change'
        if count != last_count and count_since is None:
            count_since = now
        if catchup:
            pending = pending or 'initial-stable-catchup'
        elif count_since is not None and now - count_since >= args.stage_delay_seconds:
            pending = pending or 'completed-target-change'
        elif now - engine.last_success >= args.interval_seconds:
            pending = pending or 'periodic'
        if pending and now >= retry_at:
            if engine.attempt(pending, inventory, observed):
                pending = 'stable-file-followup' if engine.deferred else None
                catchup = False
                count_since = None
                backoff = args.poll_seconds
            else:
                backoff = min(max(backoff * 2, 1), 300)
            retry_at = time.monotonic() + (max(args.stage_delay_seconds, backoff)
                       if pending == 'stable-file-followup' else backoff)
        engine.previous = inventory
        last_stage, last_count = stage, count
    # A terminal snapshot is explicitly bounded; failed archival remains visible.
    reason = 'drain' if stop[0] else 'process-exited'
    for attempt in range(3):
        time.sleep(args.poll_seconds if attempt == 0 else min(args.poll_seconds * 2 ** attempt, 60))
        inventory = engine.scan()
        observed = engine.observed_state()
        okay = engine.attempt(reason, inventory, observed, terminal=True)
        engine.previous = inventory
        if okay and not engine.deferred:
            return True
    engine.status(reason=reason, publication='incomplete', terminal=True, pending=True)
    return False


def parser():
    result = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = result.add_subparsers(dest='mode', required=True)
    for mode in ('watch', 'run'):
        child = sub.add_parser(mode)
        child.add_argument('--config', required=True)
        child.add_argument('--project-root', default=str(Path(__file__).resolve().parents[1]))
        child.add_argument('--hdfs-root', required=True)
        child.add_argument('--instance-id', required=True)
        child.add_argument('--interval-seconds', type=float, default=3600)
        child.add_argument('--poll-seconds', type=float, default=30)
        child.add_argument('--stage-delay-seconds', type=float, default=300)
        if mode == 'watch':
            child.add_argument('--pid', type=int, required=True)
        else:
            child.add_argument('command', nargs=argparse.REMAINDER)
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    if min(args.interval_seconds, args.poll_seconds) <= 0 or args.stage_delay_seconds < 0:
        raise SystemExit('interval and poll must be positive; delay must be nonnegative')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.instance_id) or args.instance_id in {'.', '..'}:
        raise SystemExit('instance-id must be a single safe path component')
    stop = [False]
    child = None
    def stopped(signum, frame):
        if not stop[0] and child is not None and child.poll() is None:
            child.send_signal(signum)
        stop[0] = True
    for signum in (signal.SIGTERM, signal.SIGINT):
        signal.signal(signum, stopped)
    signal.signal(signal.SIGHUP, signal.SIG_IGN)
    child = None
    if args.mode == 'run':
        command = args.command[1:] if args.command[:1] == ['--'] else args.command
        if not command:
            raise SystemExit('run requires a command after --')
        child = subprocess.Popen(command, start_new_session=True)
        alive = lambda: child.poll() is None
    else:
        initial = process_identity(args.pid)
        if initial is None:
            raise SystemExit('attached PID is not alive')
        alive = lambda: process_identity(args.pid) == initial
    try:
        engine = ArchiveEngine(args.config, args.project_root, args.hdfs_root, args.instance_id)
    except Exception as exc:
        print('archive initialization failed: %s' % exc, file=sys.stderr, flush=True)
        if child is not None:
            code = child.wait()
            return code if code >= 0 else 128 - code
        return 1
    try:
        try:
            archived = run_observer(engine, alive, args, stop)
        except Exception as exc:
            engine.last_error = '%s: %s' % (type(exc).__name__, exc)
            engine.status(publication='failed', pending=True, terminal=True)
            print('archive observer failed: ' + engine.last_error, file=sys.stderr, flush=True)
            archived = False
        if child is not None:
            code = child.wait()
            return code if code >= 0 else 128 - code
        return 0 if archived else 1
    finally:
        engine.close()


if __name__ == '__main__':
    sys.exit(main())
