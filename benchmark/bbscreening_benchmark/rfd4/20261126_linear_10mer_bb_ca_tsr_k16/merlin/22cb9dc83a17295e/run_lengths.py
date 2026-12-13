#!/usr/bin/env python3
"""Run RFD4 k16 9mer then 10mer with independent HDFS observers.

Science handoff does not wait for the preceding archive upload. Successful exit
requires both terminal archives to be verified. The shared observer's bounded
retries are unchanged; exhausted archival enters an attention hold without
further automatic retries. A subsequent TERM/INT ends that hold with code 2.
Scientific failures stop the sequence and are archived before a nonzero exit.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.util
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time
from types import SimpleNamespace

import yaml


def emit(event, **values):
    print(json.dumps(dict(event=event, **values)), flush=True)


def science_complete(state):
    model = state.get('models', {}).get('rfd4', {})
    return (state.get('stage') == 'complete'
            and model.get('execution_status') == 'stage_complete'
            and model.get('failed_jobs') == 0
            and model.get('execution_jobs', 0) > 0
            and model.get('completed_jobs') == model.get('execution_jobs')
            and state.get('pending_jobs') == 0
            and state.get('analysis_jobs') == 0
            and state.get('gpu_jobs') == [])


def archive_complete(status):
    return (status.get('publication') == 'published'
            and status.get('terminal') is True
            and status.get('pending') is False
            and status.get('last_error') is None
            and status.get('deferred') == []
            and str(status.get('archive', '')).startswith('hdfs://'))


def group_members(group):
    """Only the scientific session created by this driver can own this group."""
    found = []
    for path in Path('/proc').iterdir():
        if not path.name.isdigit():
            continue
        try:
            fields = (path / 'stat').read_text().rsplit(')', 1)[1].split()
            if fields[0] != 'Z' and int(fields[2]) == group:
                found.append(int(path.name))
        except (FileNotFoundError, PermissionError, ProcessLookupError):
            pass
    return found


def science_alive(process):
    return process.poll() is None or bool(group_members(process.pid))


def wait_science(process, members=group_members, send=os.killpg, pause=time.sleep):
    code = process.wait()
    if not members(process.pid):
        return code
    emit('orphaned_science_children', controller_pid=process.pid, returncode=code)
    for signum, seconds in ((signal.SIGTERM, 30), (signal.SIGKILL, 5)):
        try:
            send(process.pid, signum)
        except ProcessLookupError:
            pass
        for _ in range(seconds):
            if not members(process.pid):
                return code
            pause(1)
    emit('orphan_attention', controller_pid=process.pid,
         message='Owned scientific processes remain alive after termination; worker retained.')
    while members(process.pid):
        pause(1)
    return code


def run_chain(stages, launch, completed, stop, wait=wait_science):
    """Launch the next science stage before joining independent archive futures."""
    observers = []
    code = 0
    try:
        for stage in stages:
            if stop[0]:
                code = 130
                break
            process, observer = launch(stage)
            observers.append((stage, observer))
            result = wait(process)
            if stop[0]:
                code = 130
                break
            if result != 0 or not completed(stage):
                code = result if result > 0 else 128 - result if result < 0 else 1
                emit('science_not_successful', stage=str(stage), returncode=result)
                break
            emit('science_complete', stage=str(stage))
    except Exception as exc:
        code = 1
        emit('chain_error', error=str(exc))
    verified = True
    for stage, observer in observers:
        try:
            okay = observer.result()
        except Exception as exc:
            okay = False
            emit('archive_error', stage=str(stage), error=str(exc))
        verified = bool(okay) and verified
    return (130 if stop[0] and code == 0 else code), verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root', type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument('--instance-id')
    parser.add_argument('--hdfs-root')
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return 0
    if not args.instance_id or not args.hdfs_root:
        parser.error('--instance-id and --hdfs-root are required')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.instance_id) or args.instance_id in ('.', '..'):
        parser.error('--instance-id must be a single safe path component')
    if not args.hdfs_root.startswith('hdfs://'):
        parser.error('--hdfs-root must be an HDFS URI')
    root = args.project_root.resolve()
    configs = [root / ('config_%dmer.yaml' % length) for length in (9, 10)]
    runs, commands = {}, {}
    for length, config in zip((9, 10), configs):
        settings = yaml.safe_load(config.read_text())['benchmark']
        expected = {'model': 'rfd4', 'seed': 42,
                    'samples_per_hotspot': 100, 'peptide_length': length}
        if (settings.get('reference_type') not in ('linear', 'cyclic')
                or settings['rfd4'].get('bb_ca_tsr_k', 16) != 16
                or any(settings.get(key) != value for key, value in expected.items())):
            raise ValueError('Unexpected scientific settings: ' + str(config))
        run = (config.parent / settings['output_dir']).resolve()
        if run != root / ('run_%dmer' % length):
            raise ValueError('Unexpected run path: ' + str(run))
        python = str(settings['analysis_python'])
        if '/' in python:
            python = str((config.parent / Path(python).expanduser()).resolve())
        runs[config] = run
        commands[config] = [python, '-B', '-u', str(root / 'benchmark/run_benchmark.py'),
                            '--config', str(config)]
    spec = importlib.util.spec_from_file_location('rfd_lengths_archive', root / 'scripts/merlin_archive.py')
    archive = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(archive)
    stop, signals, current = [False], [0], [None]

    def stopped(signum, frame):
        signals[0] += 1
        if not stop[0]:
            stop[0] = True
            process = current[0]
            if process is not None and process.poll() is None:
                try:
                    process.send_signal(signum)
                except ProcessLookupError:
                    pass
        emit('stop_requested', signal=signum)

    signal.signal(signal.SIGTERM, stopped)
    signal.signal(signal.SIGINT, stopped)
    signal.signal(signal.SIGHUP, signal.SIG_IGN)

    def observe(config, process):
        engine = None
        try:
            run = runs[config]
            engine = archive.ArchiveEngine(config, root, args.hdfs_root.rstrip('/') + '/' + run.name,
                                           args.instance_id)
            # Flat config parents contain both runs; each observer owns only its own outputs.
            engine.roots = {run, config, root / 'benchmark', root / 'inputs',
                            root / 'scripts', root / 'run_lengths.py'}
            options = SimpleNamespace(mode='run', poll_seconds=30, interval_seconds=3600,
                                      stage_delay_seconds=300)
            okay = archive.run_observer(engine, lambda: science_alive(process), options, stop)
            status = archive.document(engine.state / 'status.json')
            verified = bool(okay) and archive_complete(status) and not engine.pending_path.exists()
            emit('archive_verified' if verified else 'archive_attention', run=str(run),
                 archive=status.get('archive'), publication=status.get('publication'),
                 pending=status.get('pending'), deferred=len(status.get('deferred', [])),
                 error=status.get('last_error'))
            return verified
        except Exception as exc:
            emit('archive_attention', run=str(runs[config]), error=str(exc))
            return False
        finally:
            if engine is not None:
                engine.close()

    with ThreadPoolExecutor(max_workers=2) as pool:
        def launch(config):
            process = subprocess.Popen(commands[config], cwd=root, start_new_session=True)
            current[0] = process
            observer = pool.submit(observe, config, process)
            emit('science_started', config=str(config), run=str(runs[config]), pid=process.pid)
            if stop[0] and process.poll() is None:
                process.send_signal(signal.SIGTERM)
            return process, observer

        code, verified = run_chain(configs, launch,
                                   lambda config: science_complete(archive.document(runs[config] / 'run.yaml')),
                                   stop)
    if not verified:
        emit('attention_hold', message='Terminal HDFS archives remain unverified; worker retained. '
             'Shared retries are exhausted. Recover pending archives before release; '
             'a further TERM/INT explicitly ends this hold with code 2.',
             runs=[str(run) for run in runs.values()])
        held_at = signals[0]
        while signals[0] == held_at:
            time.sleep(1)
        return 2
    emit('chain_complete' if code == 0 else 'chain_stopped', returncode=code,
         archives_verified=True)
    return code


def self_test():
    """Exercise ordering and failure paths without processes, files, GPUs, or HDFS."""
    def simulate(failed_science=None, incomplete=None, failed_archive=None, pause=False):
        events, stop, archives = [], [False], {}

        class Process:
            def __init__(self, stage):
                self.stage = stage

            def wait(self):
                events.append(('science_done', self.stage))
                if pause and self.stage == 3:
                    stop[0] = True
                return 1 if self.stage == failed_science else 0

        class Observer:
            def __init__(self, stage):
                self.stage, self.joined = stage, False

            def result(self):
                self.joined = True
                events.append(('archive_done', self.stage))
                return self.stage != failed_archive

        def launch(stage):
            if stage == 4:
                assert ('science_done', 3) in events
                assert not archives[3].joined, '3mer archival blocked 4mer science'
            events.append(('launch', stage))
            archives[stage] = Observer(stage)
            return Process(stage), archives[stage]

        result = run_chain([3, 4], launch, lambda stage: stage != incomplete, stop,
                           wait=lambda process: process.wait())
        events.append(('returned', result))
        return result, events

    result, events = simulate()
    assert result == (0, True)
    assert events == [('launch', 3), ('science_done', 3), ('launch', 4), ('science_done', 4),
                      ('archive_done', 3), ('archive_done', 4), ('returned', (0, True))]
    for kwargs in ({'failed_science': 3}, {'incomplete': 3}, {'pause': True}):
        result, events = simulate(**kwargs)
        assert result[0] != 0 and result[1]
        assert ('launch', 4) not in events and ('archive_done', 3) in events
    for stage in (3, 4):
        result, events = simulate(failed_archive=stage)
        assert result == (0, False), 'Unverified archives must enter attention hold'
        assert ('science_done', 4) in events and ('archive_done', 4) in events
    state = {'stage': 'complete', 'pending_jobs': 0, 'gpu_jobs': [], 'analysis_jobs': 0,
             'models': {'rfd4': {'execution_status': 'stage_complete', 'failed_jobs': 0,
                                'completed_jobs': 588, 'execution_jobs': 588}}}
    assert science_complete(state)
    for key, value in [('stage', 'paused'), ('analysis_jobs', 1), ('pending_jobs', 1)]:
        assert not science_complete(dict(state, **{key: value}))
    good = {'publication': 'published', 'terminal': True, 'pending': False,
            'last_error': None, 'deferred': [], 'archive': 'hdfs://test/archive.tar.zst'}
    assert archive_complete(good)
    for key, value in [('publication', 'failed'), ('terminal', False), ('pending', True),
                       ('deferred', ['sample']), ('last_error', 'upload failed'), ('archive', '')]:
        assert not archive_complete(dict(good, **{key: value}))
    for die_on in (signal.SIGTERM, signal.SIGKILL):
        alive, sent = [True], []
        process = SimpleNamespace(pid=456, wait=lambda: -9)
        def send(group, signum):
            assert group == 456
            sent.append(signum)
            if signum == die_on:
                alive[0] = False
        result = wait_science(process, members=lambda group: [789] if alive[0] else [],
                              send=send, pause=lambda seconds: None)
        assert result == -9 and not alive[0]
        assert sent == ([signal.SIGTERM] if die_on == signal.SIGTERM
                        else [signal.SIGTERM, signal.SIGKILL])
    process = SimpleNamespace(pid=456, wait=lambda: 0)
    assert wait_science(process, members=lambda group: [],
                        send=lambda *_: (_ for _ in ()).throw(AssertionError('Unexpected signal'))) == 0
    emit('self_test_passed', scenarios=20, gpu_or_hdfs_started=False)


if __name__ == '__main__':
    raise SystemExit(main())
