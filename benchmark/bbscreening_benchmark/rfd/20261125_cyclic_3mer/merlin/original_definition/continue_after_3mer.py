#!/usr/bin/env python3
"""Continue original RFD cyclic 3mer to 4mer after successful analysis, without archive waits.

Adapted from the existing seed142 continuation watcher; request paths are host-specific."""
import argparse
import csv
import datetime
import fcntl
import json
import os
from pathlib import Path
import signal
import sys
import time
import traceback
import yaml

def load(path):
    return yaml.safe_load(Path(path).read_text())

def identity(pid):
    try:
        parts = Path('/proc', str(pid), 'stat').read_text().rsplit(')', 1)[1].split()
        return None if parts[0] == 'Z' else parts[19]
    except FileNotFoundError:
        return None

def lock_free(path):
    path = Path(path)
    if not path.exists():
        return True
    with path.open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return False
        fcntl.flock(handle, fcntl.LOCK_UN)
    return True

def readiness(state, controller_alive):
    model = state.get('models', {}).get('rfd', {})
    if controller_alive:
        return 'waiting'
    if state.get('stage') == 'running':
        return 'controller_exited_unexpectedly'
    if state.get('stage') != 'complete':
        return 'source_not_successful'
    if (model.get('execution_status') != 'stage_complete' or
            model.get('failed_jobs') != 0 or
            state.get('pending_jobs') != 0 or
            state.get('gpu_jobs') or state.get('analysis_jobs') != 0 or
            model.get('completed_jobs') != model.get('execution_jobs')):
        return 'source_incomplete'
    return 'ready'

def validate_scientific_settings(candidate, source, source_hotspots, candidate_hotspots):
    assert source_hotspots == candidate_hotspots == 588
    for settings, length in ((source, 3), (candidate, 4)):
        assert settings.get('model') == 'rfd'
        assert settings.get('reference_type') == 'cyclic'
        assert settings['seed'] == 42
        assert settings['samples_per_hotspot'] == 100
        assert settings['peptide_length'] == length


def full_budget(request):
    candidate = Path(request['candidate_run']).resolve()
    config = Path(request['candidate_config']).resolve()
    cfg = load(config)['benchmark']
    def resolve(value, origin):
        return (origin / Path(value).expanduser()).resolve()
    assert resolve(cfg['output_dir'], config.parent) == candidate
    inputs = resolve(cfg['inputs_dir'], config.parent)
    rows = list(csv.DictReader((inputs / 'hotspots_mapping.csv').open()))
    keys = {(row['complex_id'], row['hotspot_id']) for row in rows}
    assert len(rows) == len(keys) and len({key[0] for key in keys}) == 24
    source = Path(request['source_run'])
    settings = load(source / 'settings.yaml')
    source_inputs = resolve(settings['inputs_dir'], source)
    source_rows = list(csv.DictReader((source_inputs / 'hotspots_mapping.csv').open()))
    source_keys = {(row['complex_id'], row['hotspot_id']) for row in source_rows}
    assert len(source_rows) == len(source_keys)
    assert source_keys == keys, 'Source and candidate hotspot identities differ'
    validate_scientific_settings(cfg, settings, len(source_keys), len(keys))
    assert request['expected_hotspots'] == len(keys)
    assert settings['samples_per_hotspot'] == 100
    for target, hotspot in sorted(source_keys):
        summary = load(source / '_work/rfd' / target / (hotspot + '.summary.yaml'))
        assert summary['status'] == 'complete_budget', (target, hotspot, summary)
        assert sum(int(v) for v in summary['sample_counts'].values()) == 100, (target, hotspot, summary)
    return len(keys)


def self_test():
    import copy
    finished = {'stage': 'complete', 'pending_jobs': 0, 'gpu_jobs': [], 'analysis_jobs': 0,
                'models': {'rfd': {'execution_status': 'stage_complete', 'failed_jobs': 0,
                                   'completed_jobs': 588, 'execution_jobs': 588}}}
    cases = [({'stage': 'running'}, True, 'waiting'),
             ({'stage': 'running'}, False, 'controller_exited_unexpectedly'),
             (finished, True, 'waiting'), (finished, False, 'ready'),
             ({'stage': 'paused'}, False, 'source_not_successful'),
             ({'stage': 'failed_requires_resolution'}, False, 'source_not_successful')]
    for stage in ('waiting_gpu', 'waiting_disk', 'stage_complete', 'paused'):
        cases.append(({'stage': stage}, True, 'waiting'))
    for key, value in (('pending_jobs', 1), ('gpu_jobs', [{'pid': 99}]), ('analysis_jobs', 1)):
        changed = copy.deepcopy(finished); changed[key] = value
        cases.append((changed, False, 'source_incomplete'))
    for key, value in (('execution_status', 'failed_requires_resolution'),
                       ('failed_jobs', 1), ('completed_jobs', 587)):
        changed = copy.deepcopy(finished); changed['models']['rfd'][key] = value
        cases.append((changed, False, 'source_incomplete'))
    for publication in ('pending', 'failed'):
        changed = copy.deepcopy(finished)
        changed['archive'] = {'pending': True, 'publication': publication, 'terminal': False}
        cases.append((changed, False, 'ready'))
    for state, alive, expected in cases:
        assert readiness(state, alive) == expected, (state, alive, expected)
    source = {'model': 'rfd', 'reference_type': 'cyclic', 'seed': 42,
              'samples_per_hotspot': 100, 'peptide_length': 3}
    candidate = dict(source, peptide_length=4)
    validate_scientific_settings(candidate, source, 588, 588)
    rejected = 0
    for which, key, value in [('source', 'peptide_length', 4), ('candidate', 'peptide_length', 3),
                              ('source', 'seed', 142), ('candidate', 'seed', 142),
                              ('source', 'model', 'rfd4'), ('candidate', 'model', 'rfd4'),
                              ('candidate', 'reference_type', 'linear'),
                              ('source', 'samples_per_hotspot', 99)]:
        old, new = dict(source), dict(candidate)
        (old if which == 'source' else new)[key] = value
        try:
            validate_scientific_settings(new, old, 588, 588)
        except AssertionError:
            rejected += 1
        else:
            raise AssertionError('Incorrect scientific setting accepted: ' + key)
    for source_count, candidate_count in ((587, 588), (588, 589)):
        try:
            validate_scientific_settings(candidate, source, source_count, candidate_count)
        except AssertionError:
            rejected += 1
        else:
            raise AssertionError('Incorrect hotspot budget accepted')
    print(json.dumps({'self_test': 'passed', 'cases': len(cases) + 1 + rejected,
                      'archive_wait': False, 'model': 'rfd', 'length_order': [3, 4]}))


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--request', help='JSON or YAML continuation request')
    mode.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    request = load(args.request)
    candidate = Path(request['candidate_run'])
    work = candidate / '_work'
    status_path = work / 'continuation_status.json'
    lock = (work / 'continuation.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    previous = load(status_path) if status_path.exists() else {}
    if previous.get('stage') in ('launching_candidate', 'blocked'):
        raise RuntimeError('Prior transition requires review; refusing duplicate launch')
    signal.signal(signal.SIGHUP, signal.SIG_IGN)
    def save(stage, **kwargs):
        record = dict(stage=stage, updated_at=datetime.datetime.now().astimezone().isoformat(),
                      pid=os.getpid(), cohort=request['cohort'], wait_for_archive=False, **kwargs)
        temporary = status_path.with_suffix('.tmp')
        temporary.write_text(json.dumps(record, indent=2) + '\n')
        temporary.replace(status_path)
    try:
        if (candidate / 'run.yaml').exists():
            raise RuntimeError('Candidate already has a run state; refusing duplicate launch')
        last = None
        while True:
            source = Path(request['source_run'])
            state = load(source / 'run.yaml')
            if state.get('launcher_pid') != request['source_controller_pid']:
                raise RuntimeError('Source controller changed; transition needs review')
            alive = identity(request['source_controller_pid']) == request['source_controller_start_ticks']
            decision = readiness(state, alive)
            if not alive:
                # The controller may finish between the state and process reads.
                state = load(source / 'run.yaml')
                if state.get('launcher_pid') != request['source_controller_pid']:
                    raise RuntimeError('Source controller changed; transition needs review')
                alive = identity(request['source_controller_pid']) == request['source_controller_start_ticks']
                decision = readiness(state, alive)
            progress = {k: state['models']['rfd'].get(k) for k in
                        ('completed_jobs', 'execution_jobs', 'failed_jobs')}
            if decision == 'waiting':
                save('waiting_source_compute', source_stage=state.get('stage'), progress=progress)
                if progress != last:
                    print(json.dumps({'event': 'waiting_source_compute', **progress}), flush=True)
                    last = progress
                time.sleep(15)
                continue
            if decision != 'ready':
                raise RuntimeError(decision)
            if not lock_free(source / '_work/launcher.lock'):
                time.sleep(1)
                continue
            if (candidate / 'run.yaml').exists():
                raise RuntimeError('Candidate was started by another process')
            for name in ('launcher.lock', 'merlin_archive/observer.lock'):
                if not lock_free(work / name):
                    raise RuntimeError('Candidate lock is busy: ' + name)
            verified = full_budget(request)
            save('launching_candidate', source_stage='complete', verified_hotspots=verified,
                 launcher=request['launcher'], archive_wait_bypassed=True)
            print(json.dumps({'event': 'launching_candidate', 'verified_hotspots': verified,
                              'wait_for_archive': False}), flush=True)
            os.set_inheritable(lock.fileno(), True)
            os.execv('/bin/bash', ['/bin/bash', request['launcher']])
    except BaseException as exc:
        save('blocked', error=str(exc), traceback=traceback.format_exc())
        raise

if __name__ == '__main__':
    main()
