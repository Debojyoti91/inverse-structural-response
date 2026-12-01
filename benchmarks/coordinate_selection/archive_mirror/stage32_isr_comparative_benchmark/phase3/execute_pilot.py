"""Serial, restartable 22-unit controller. Default is a read-only plan, not QM."""
import argparse
import fcntl
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
from pilot_common import HERE, ROOT, PYTHON, atomic_json, now, sha, study, require_authorization


def allocation(wall_s):
    return wall_s * 4 / 3600


def may_launch(spent, reservation, technical_failures):
    return technical_failures < 2 and spent + reservation <= 12.5 and spent < 11.40


def run_unit(unit):
    directory = HERE / 'runs' / unit['unit_id']
    directory.mkdir()  # Never overwrite or automatically retry an interrupted unit.
    (directory / 'tmp').mkdir()
    started = time.monotonic()
    start_epoch = time.time()
    atomic_json(directory / 'status.json', {'status': 'RUNNING', 'unit_id': unit['unit_id'],
                'started_UTC': now(), 'started_epoch': start_epoch, 'threads': 4,
                'controller_pid': os.getpid()})
    env = dict(os.environ)
    env.update({key: '1' for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                                   'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')})
    env['OMP_NUM_THREADS'] = '4'
    env.update({'OMP_MAX_ACTIVE_LEVELS': '1', 'PYTHONDONTWRITEBYTECODE': '1',
                'TMPDIR': str(directory / 'tmp')})
    timeout = unit['reservation_core_h'] * 900
    timed_out, interrupted = False, False
    with (directory / 'worker.stdout.log').open('x') as output, (directory / 'worker.stderr.log').open('x') as errors:
        try:
            process = subprocess.Popen([PYTHON, '-B', str(HERE / 'qm_worker.py'), unit['unit_id']],
                                       cwd=ROOT, env=env, stdout=output, stderr=errors, start_new_session=True)
        except OSError as exc:
            errors.write(str(exc) + '\n')
            atomic_json(directory / 'worker_record.json', {'status': 'FAILED_TECHNICAL', 'launch_error': str(exc)})
            class LaunchFailed:
                returncode = 127
                def poll(self): return self.returncode
            process = LaunchFailed()
        try:
            while process.poll() is None:
                elapsed = time.monotonic() - started
                atomic_json(directory / 'live_cost.json', {'wall_s': elapsed, 'allocated_core_h': allocation(elapsed),
                            'threads': 4, 'updated_UTC': now(), 'worker_pid': process.pid})
                if elapsed >= timeout:
                    timed_out = True
                    break
                time.sleep(min(0.5, max(0.01, timeout - elapsed)))
        except KeyboardInterrupt:
            interrupted = True
        finally:
            if process.poll() is None:
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL); process.wait()
    result_path = directory / 'worker_record.json'
    record = json.loads(result_path.read_text()) if result_path.exists() else {}
    if timed_out or interrupted or process.returncode or not record:
        record['status'] = 'NOT_RUN_BUDGET' if timed_out else 'FAILED_TECHNICAL'
        record['error'] = 'UNIT_WATCHDOG' if timed_out else 'INTERRUPTED_OR_WORKER_ERROR'
    event_path = directory / 'scf_calls.jsonl'
    events = [json.loads(line) for line in event_path.read_text().splitlines()] if event_path.exists() else []
    outputs = {str(path.relative_to(directory)): sha(path) for path in directory.rglob('*')
               if path.is_file() and 'tmp' not in path.relative_to(directory).parts
               and path.name not in ('status.json', 'record.json', 'OUTPUT_MANIFEST_SHA256.json')}
    wall = time.monotonic() - started
    record.update({'unit_id': unit['unit_id'], 'wall_s': wall, 'threads': 4,
                   'n_scf': sum(event.get('event') == 'SCF_BEGIN' for event in events),
                   'started_UTC': json.loads((directory / 'status.json').read_text())['started_UTC'],
                   'completed_UTC': now(), 'worker_returncode': process.returncode,
                   'allocated_core_h': allocation(wall)})
    atomic_json(directory / 'record.json', record)
    outputs['record.json'] = sha(directory / 'record.json')
    atomic_json(directory / 'OUTPUT_MANIFEST_SHA256.json', outputs)
    atomic_json(directory / 'status.json', {'status': record['status'], 'unit_id': unit['unit_id'],
                'completed_UTC': now(), 'allocated_core_h': allocation(wall)})
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    frozen = study()
    if not args.execute:
        print(json.dumps({'mode': 'PLAN_ONLY_NO_QM', 'units': frozen['units'], 'authorization_required': True}, indent=2))
        return
    require_authorization()  # Before mkdir, subprocess, PySCF imports, or any solve.
    if str(Path(sys.executable).resolve()) != str(Path(PYTHON).resolve()):
        raise RuntimeError('Use the archived rl_cdftrsp interpreter')
    runs = HERE / 'runs'; runs.mkdir(exist_ok=True)
    with (runs / 'campaign.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        records = []
        for unit in frozen['units']:
            directory = runs / unit['unit_id']
            if directory.exists():
                record_path = directory / 'record.json'
                if not record_path.exists():
                    raise RuntimeError('Interrupted unit retained; no automatic rerun. Review before continuing: ' + unit['unit_id'])
                manifest = json.loads((directory / 'OUTPUT_MANIFEST_SHA256.json').read_text())
                if any(sha(directory / p) != digest for p, digest in manifest.items()):
                    raise RuntimeError('Completed unit output changed: ' + unit['unit_id'])
                records.append(json.loads(record_path.read_text())); continue
            spent = sum(row['wall_s'] * row['threads'] / 3600 for row in records)
            failures = sum(row['status'] == 'FAILED_TECHNICAL' for row in records)
            if not may_launch(spent, unit['reservation_core_h'], failures):
                atomic_json(runs / 'PAUSED.json', {'reason': 'BUDGET_OR_TWO_TECHNICAL_FAILURES', 'spent_core_h': spent, 'UTC': now()})
                break
            if unit['kind'] != 'reference':
                reference = next(row for row in records if row['unit_id'] == 'REF_' + unit['molecule'])
                from evaluate_adapter import evaluator
                refspec = next(spec for spec in frozen['units'] if spec['unit_id'] == reference['unit_id'])
                if not evaluator().evaluate_unit(frozen, refspec, reference, verify_logs=True)['success']:
                    continue  # Block failed parent's candidates; no replacement R0.
            require_authorization()  # Detect changed sources before every launch.
            print('Launching approved unit', unit['order'], unit['unit_id'], flush=True)
            records.append(run_unit(unit))
            atomic_json(runs / 'records.json', records)
            atomic_json(runs / 'campaign_cost.json', {'allocated_core_h': sum(allocation(r['wall_s']) for r in records),
                        'completed_units': len(records), 'UTC': now()})
        atomic_json(runs / 'records.json', records)
        print('Stopped after frozen units or declared guard. No additional jobs authorized.', flush=True)


if __name__ == '__main__':
    main()
