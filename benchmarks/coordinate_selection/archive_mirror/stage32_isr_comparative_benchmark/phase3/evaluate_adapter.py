"""Call the unchanged frozen evaluator, placing new outputs only in Phase III."""
import argparse
import importlib.util
import json
from pathlib import Path
from pilot_common import HERE, P2, now, sha, study, verify_frozen, verify_preparation


def evaluator():
    path = P2 / 'analysis/evaluate_results.py'
    spec = importlib.util.spec_from_file_location('stage32_frozen_evaluator', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def bond_only_sensitivity(results):
    units = {row['unit_id']: row for row in results['units']}
    cells = []
    for sign in ('m', 'p'):
        row = units['acrolein_d2_3_' + sign]
        cells.append({'sign': sign, 'both_selected_id': row['unit_id'],
                      'ISR_success': row['success'], 'gradient_success': row['success'],
                      'paired_success_difference': 0, 'interpretation': 'IDENTICAL_CHOICE_TIE'})
    return {'status': 'SECONDARY_PREDECLARED', 'cells': cells,
            'candidate_set': ['C2-C3', 'C3=O4'], 'new_QM_units': 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if HERE not in output.parents or output.exists():
        raise ValueError('Use a new output path inside Phase III')
    verify_frozen(); verify_preparation()
    records = json.loads(args.records.read_text())
    result = evaluator().evaluate(study(), records, verify_logs=True)
    result['secondary_acrolein_bond_only'] = bond_only_sensitivity(result)
    result['adapter_provenance'] = {'records_sha256': sha(args.records), 'UTC': now(),
                                    'frozen_evaluator_unchanged': True, 'thresholds_unchanged': True}
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('x') as handle:
        json.dump(result, handle, indent=2, allow_nan=False); handle.write('\n')


if __name__ == '__main__':
    main()
