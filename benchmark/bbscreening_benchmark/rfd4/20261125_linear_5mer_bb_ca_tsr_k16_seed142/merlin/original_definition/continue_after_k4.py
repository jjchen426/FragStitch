#!/usr/bin/env python3
"""Continue linear k16 seed142 after successful cyclic k4 analysis, without archive waits."""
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
    model = state.get('models', {}).get('rfd4', {})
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

def validate_scientific_settings(cfg, source_hotspots, candidate_hotspots):
    assert source_hotspots == 588
    assert candidate_hotspots == 1329
    assert cfg.get('rfd4', {}).get('bb_ca_tsr_k', 16) == 16
    assert cfg['seed'] == 142 and cfg['samples_per_hotspot'] == 100 and cfg['peptide_length'] == 5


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
    assert len(rows) == len(keys) and len({key[0] for key in keys}) == 67
    source = Path(request['source_run'])
    settings = load(source / 'settings.yaml')
    source_inputs = resolve(settings['inputs_dir'], source)
    source_rows = list(csv.DictReader((source_inputs / 'hotspots_mapping.csv').open()))
    source_keys = {(row['complex_id'], row['hotspot_id']) for row in source_rows}
    assert len(source_rows) == len(source_keys)
    validate_scientific_settings(cfg, len(source_keys), len(keys))
    assert request['expected_hotspots'] == len(keys)
    assert settings['samples_per_hotspot'] == 100
    for target, hotspot in sorted(source_keys):
        summary = load(source / '_work/rfd4' / target / (hotspot + '.summary.yaml'))
        assert summary['status'] == 'complete_budget', (target, hotspot, summary)
        assert sum(int(v) for v in summary['sample_counts'].values()) == 100, (target, hotspot, summary)
    return len(keys)


def self_test():
    import copy
    running = {'stage': 'running'}
    finished = {'stage': 'complete', 'pending_jobs': 0, 'gpu_jobs': [], 'analysis_jobs': 0,
                'models': {'rfd4': {'execution_status': 'stage_complete', 'failed_jobs': 0,
                                    'completed_jobs': 4, 'execution_jobs': 4}}}
    assert readiness(running, True) == 'waiting'
    assert readiness(running, False) == 'controller_exited_unexpectedly'
    assert readiness(finished, True) == 'waiting'
    assert readiness(finished, False) == 'ready'
    finished['archive'] = {'pending': True, 'publication': 'failed', 'terminal': False}
    assert readiness(finished, False) == 'ready'
    failed = copy.deepcopy(finished); failed['models']['rfd4']['failed_jobs'] = 1
    assert readiness(failed, False) == 'source_incomplete'
    active = copy.deepcopy(finished); active['gpu_jobs'] = [{'pid': 99}]
    assert readiness(active, False) == 'source_incomplete'
    assert readiness({'stage': 'paused'}, False) == 'source_not_successful'
    for stage in ('waiting_gpu', 'waiting_disk', 'stage_complete', 'paused'):
        assert readiness({'stage': stage}, True) == 'waiting'
    cfg = {'rfd4': {'bb_ca_tsr_k': 16}, 'seed': 142, 'samples_per_hotspot': 100, 'peptide_length': 5}
    validate_scientific_settings(cfg, 588, 1329)
    native_default = copy.deepcopy(cfg); native_default['rfd4'].pop('bb_ca_tsr_k')
    validate_scientific_settings(native_default, 588, 1329)
    for source_count, candidate_count, seed in [(1329, 1329, 142), (588, 588, 142), (588, 1329, 42)]:
        changed = copy.deepcopy(cfg); changed['seed'] = seed
        try:
            validate_scientific_settings(changed, source_count, candidate_count)
        except AssertionError:
            pass
        else:
            raise AssertionError('incorrect cohort or seed accepted')
    pending = copy.deepcopy(finished); pending['pending_jobs'] = 1
    assert readiness(pending, False) == 'source_incomplete'
    print(json.dumps({'self_test': 'passed', 'cases': 18, 'archive_wait': False,
                      'different_source_candidate_cohorts_allowed': True}))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--request')
    parser.add_argument('--self-test', action='store_true')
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
            progress = {k: state['models']['rfd4'].get(k) for k in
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
