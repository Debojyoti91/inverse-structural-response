"""Audit completed execution records and output hashes; launches no QM."""
import json
from datetime import datetime
from pilot_common import HERE, ROOT, atomic_json, now, require_authorization, sha, study


def main():
    approval = require_authorization()
    frozen = study()
    records = json.loads((HERE / 'runs/records.json').read_text())
    allowed = {u['unit_id']: u for u in frozen['units']}
    problems, details = [], []
    ids = [r['unit_id'] for r in records]
    if len(ids) != len(set(ids)) or len(ids) > 22 or set(ids) - set(allowed):
        problems.append('DUPLICATE_OR_UNAUTHORIZED_UNITS')
    approved = datetime.fromisoformat(approval['approved_UTC'])
    for record in records:
        identifier = record['unit_id']
        directory = HERE / 'runs' / identifier
        manifest = json.loads((directory / 'OUTPUT_MANIFEST_SHA256.json').read_text())
        changed = [relative for relative, expected in manifest.items() if sha(directory / relative) != expected]
        if changed:problems.append({'unit_id': identifier, 'changed_outputs': changed})
        event_path = directory / 'scf_calls.jsonl'
        events = [json.loads(line) for line in event_path.read_text().splitlines()] if event_path.exists() else []
        starts = sum(e['event'] == 'SCF_BEGIN' for e in events)
        ends = sum(e['event'] == 'SCF_END' for e in events)
        if record['n_scf'] != starts:problems.append({'unit_id': identifier, 'error': 'SCF_COUNT_MISMATCH'})
        if datetime.fromisoformat(record['started_UTC']) < approved:
            problems.append({'unit_id': identifier, 'error': 'EXECUTION_PRECEDES_AUTHORIZATION'})
        cost = record['wall_s'] * record['threads'] / 3600
        if record['threads'] != 4 or abs(cost - record['allocated_core_h']) > 1e-12:
            problems.append({'unit_id': identifier, 'error': 'ALLOCATION_MISMATCH'})
        if record.get('input_sha256') and record['input_sha256'] != sha(HERE / 'inputs' / (identifier + '.json')):
            problems.append({'unit_id': identifier, 'error': 'INPUT_HASH_MISMATCH'})
        details.append({'unit_id': identifier, 'output_hashes_checked': len(manifest),
            'SCF_starts': starts, 'SCF_ends': ends, 'allocated_core_h': cost,
            'reservation_core_h': allowed[identifier]['reservation_core_h'], 'status': record['status']})
    total = sum(r['wall_s'] * r['threads'] / 3600 for r in records)
    if total > 13:problems.append('AUTHORIZATION_CEILING_EXCEEDED')
    rows = [{'unit_id': u['unit_id'], 'attempted': u['unit_id'] in ids} for u in frozen['units']]
    report = {'UTC': now(), 'preparation_and_source_seals_valid': True,
        'authorization_UTC': approval['approved_UTC'], 'authorized_units': 22, 'attempted_units': len(records),
        'all_planned_units_attempted': len(records) == 22, 'allocated_core_h': total,
        'within_13_core_h_ceiling': total <= 13, 'output_hashes_checked': sum(d['output_hashes_checked'] for d in details),
        'unit_details': details, 'planned_unit_coverage': rows,
        'problems': problems, 'all_checks_pass': not problems,
        'scope': 'Execution/provenance audit; scientific success is evaluated separately by the frozen evaluator.'}
    atomic_json(HERE / 'EXECUTION_VERIFICATION.json', report)
    print(json.dumps({k: v for k, v in report.items() if k not in ('unit_details', 'planned_unit_coverage')}, indent=2))
    if problems:raise SystemExit(1)


if __name__ == '__main__':
    main()
