"""Export unchanged frozen-evaluator outcomes. No QM or acceptance-rule changes."""
import csv
import json
from collections import Counter
from pathlib import Path
from pilot_common import HERE, ROOT, P2, atomic_json, now, sha, study, verify_frozen, verify_preparation


def csv_new(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(key for row in rows for key in row))
    with path.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields); writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(value, sort_keys=True) if isinstance(value, (dict, list)) else value
                             for key, value in row.items()})


def text_new(name, text):
    with (HERE / name).open('x') as handle:
        handle.write(text.rstrip() + '\n')


def main():
    verify_preparation(); verify_frozen()
    frozen = study()
    evaluation_path = HERE / 'evaluation/RUN_001.json'
    evaluation = json.loads(evaluation_path.read_text())
    summary = evaluation['summary']
    records = json.loads((HERE / 'runs/records.json').read_text())
    raw = {r['unit_id']: r for r in records}
    outcomes = {r['unit_id']: r for r in evaluation['units']}
    predictions = {p['candidate_id']: p for p in frozen['predictions']}
    rows = []
    for spec in frozen['units']:
        result, record = outcomes[spec['unit_id']], raw.get(spec['unit_id'], {})
        prediction = predictions.get(spec['candidate_id'], {})
        endpoint = record.get('points', {}).get('endpoint', {})
        row = {'order': spec['order'], **result, 'attempted': bool(record),
               'producer_status': record.get('status', 'NOT_RUN'),
               'producer_error': record.get('error', ''), 'role': prediction.get('role', 'REFERENCE'),
               'target_change_eV': prediction.get('target_IP_eV', 0),
               'atoms_1based': prediction.get('atoms_1based', ''),
               'clamp_value_A': prediction.get('clamp_value_A', ''),
               'neutral_E_Eh': endpoint.get('neutral_E_Eh'), 'cation_E_Eh': endpoint.get('cation_E_Eh'),
               'wall_s': record.get('wall_s'), 'threads': record.get('threads'),
               'actual_process_cpu_s': record.get('actual_process_cpu_s'),
               'central_planned_core_h': spec['central_core_h'],
               'reservation_core_h': spec['reservation_core_h'],
               'optimization': record.get('optimization'), 'stability': record.get('stability'),
               'state': endpoint.get('state'),
               'record_path': str((HERE / 'runs' / spec['unit_id'] / 'record.json').relative_to(ROOT)) if record else ''}
        rows.append(row)
    csv_new(HERE / 'PROSPECTIVE_RESULTS.csv', rows)
    pairs = []
    for name in frozen['models']:
        for target in (-0.025, 0.025):
            group = [p for p in frozen['predictions'] if p['molecule'] == name and float(p['target_IP_eV']) == target]
            pair = {'molecule': name, 'target_eV': target, 'primary_inference': summary['primary_verdict'],
                    'common_reference_and_replica_QC': summary['common_reference_and_replica_QC']}
            for method, role in [('ISR', 'ISR'), ('GRADIENT', 'GRADIENT'), ('CHEMISTRY', 'CHEMISTRY'), ('COMPLIANCE', 'ISR')]:
                candidate = next(p['candidate_id'] for p in group if p['role'] == role)
                result = outcomes[candidate]
                for key, value in {'selected_id': candidate, 'success': result['success'], 'complete': result['complete'],
                                   'outcome': result['outcome'], 'failures': result['failures'],
                                   'absolute_error_eV': result.get('absolute_target_error_eV'),
                                   'deformation_kcal': result.get('deformation_kcal'),
                                   'cost_core_h': result.get('cost_core_h')}.items():
                    pair[method + '_' + key] = value
            pair['paired_success_difference'] = int(pair['ISR_success']) - int(pair['GRADIENT_success'])
            pair['ISR_gradient_same_actuator'] = pair['ISR_selected_id'] == pair['GRADIENT_selected_id']
            pair['ISR_compliance_identical'] = pair['ISR_selected_id'] == pair['COMPLIANCE_selected_id']
            pairs.append(pair)
    csv_new(HERE / 'PAIRED_SELECTION_COMPARISON.csv', pairs)
    csv_new(HERE / 'ENERGY_COMPARISON.csv', summary['secondary_energy_cells'])
    spent = sum(r['wall_s'] * r['threads'] / 3600 for r in records)
    scfs = sum(r['n_scf'] for r in records)
    specs = {u['unit_id']: u for u in frozen['units']}
    costs = [{'unit_id': r['unit_id'], 'molecule': specs[r['unit_id']]['molecule'],
              'kind': specs[r['unit_id']]['kind'], 'wall_s': r['wall_s'], 'threads': r['threads'],
              'allocated_core_h': r['wall_s'] * r['threads'] / 3600, 'n_scf': r['n_scf'],
              'actual_process_cpu_s': r.get('actual_process_cpu_s')} for r in records]
    csv_new(HERE / 'COMPUTATIONAL_COST_SOURCE.csv', costs)
    kinds = {kind: {'planned': sum(u['kind'] == kind for u in frozen['units']),
                    'attempted': sum(specs[r['unit_id']]['kind'] == kind for r in records),
                    'complete': sum(o['kind'] == kind and o['complete'] for o in outcomes.values()),
                    'success': sum(o['kind'] == kind and o['success'] for o in outcomes.values())}
             for kind in ('reference', 'candidate', 'replica')}
    verdict = summary['primary_verdict']
    resolved = verdict != 'INCONCLUSIVE_QC_OR_MISSING_DATA'
    success_a = summary['methods']['ISR']['successful_selections']
    success_b = summary['methods']['GRADIENT']['successful_selections']
    differences = summary['primary_paired_success_difference']
    molecular_differences = {name:
        summary['methods']['ISR']['per_molecule_success_count_of_two'][name]
        - summary['methods']['GRADIENT']['per_molecule_success_count_of_two'][name]
        for name in frozen['models']}
    positive_in_both = resolved and all(value > 0 for value in molecular_differences.values())
    failure_counts = Counter(o['outcome'] for o in outcomes.values())
    reason_counts = Counter(reason for o in outcomes.values() for reason in o['failures'])
    observed = f'ISR {success_a}/4, normalized gradient {success_b}/4; descriptive D_S={differences:+.2f}.'
    if not resolved:
        finding = ('The frozen comparison is INCONCLUSIVE because required primary/reference/replica quality data are incomplete '
                   'or fail their gates. Fixed-denominator observed counts do not establish equivalence or an algorithmic advantage.')
    elif differences > 0:
        finding = 'ISR has a higher primary success count on this selected two-molecule panel; this is descriptive, not population superiority.'
        if not positive_in_both:
            finding += ' A positive success-count difference is not reproduced in both molecular settings.'
    elif differences < 0:
        finding = 'Normalized gradient selection has a higher primary success count on this selected panel, a negative result for the proposed ISR primary advantage.'
    else:
        finding = 'There is no primary success-rate advantage on this panel. A secondary energy finding cannot change that primary result.'
    def error_meV(pair, method):
        value = pair[method + '_absolute_error_eV']
        return f'{1000 * value:.6f}' if value is not None else 'NA'
    cells_md = '\n'.join(f"| {p['molecule']} | {p['target_eV']:+.3f} | {int(p['ISR_success'])} | {int(p['GRADIENT_success'])} | {p['paired_success_difference']:+d} | {error_meV(p, 'ISR')} | {error_meV(p, 'GRADIENT')} | {p['ISR_outcome']} / {p['GRADIENT_outcome']} |" for p in pairs)
    ref_md = '\n'.join(f"| {u['unit_id']} | {outcomes[u['unit_id']]['outcome']} | {'; '.join(outcomes[u['unit_id']]['failures']) or raw.get(u['unit_id'], {}).get('error', '')} |" for u in frozen['units'] if u['kind'] == 'reference')
    status_md = '\n'.join(f'| {status} | {count} |' for status, count in sorted(failure_counts.items()))
    method_md = '\n'.join(f"| {m} | {v['successful_selections']}/4 | {v['replay_core_h_per_success'] if v['replay_core_h_per_success'] is not None else 'undefined'} |" for m, v in summary['methods'].items())
    date = now()
    text_new('TARGET_ATTAINMENT_ANALYSIS.md', f'''# Prospective target attainment

Frozen evaluator verdict: **{verdict}**. {observed}

{finding}

Success requires absolute vertical-IP target error≤.002 eV and every frozen state, neutral-optimization, geometry and feasibility criterion. All four first planned selections per method remain in the denominator. Replicas do not replace them. Missing results are not certified successes and do not demonstrate failure of a physically evaluated actuator.

| Molecule | Target change/eV | ISR S | Gradient S | Paired difference | ISR absolute error/meV | Gradient absolute error/meV | Outcomes |
|---|---:|---:|---:|---:|---:|---:|---|
{cells_md}

Common reference and balanced-replica QC: **{summary['common_reference_and_replica_QC']}**. Primary records complete: **{summary['primary_complete']}**. These gates determine whether the observed paired difference is interpretable. See `evaluation/RUN_001.json` for each gate and `PROSPECTIVE_RESULTS.csv` for all22 planned units.

Per-molecule ISR-minus-gradient successful-selection counts (out of two targets each): `{json.dumps(molecular_differences, sort_keys=True)}`. The Phase-II descriptive consistency criterion requires positive molecular differences in both settings; this is met: **{positive_in_both}**. This does not change the frozen pooled verdict or create a population test.

There are two molecular clusters and four correlated molecule/sign cells. The16 candidate calculations and four numerical replicas are not independent molecular replicates. No population significance test is performed.

For acrolein's predeclared bond-only sensitivity both methods select C2–C3. Its algorithmic selection contrast is a tie; absent or failed QC cannot be relabeled as empirical equivalence. Primary nonbonded candidates remain in the full analysis. The chemistry alternative is reported from existing panel outcomes only. Conventional compliance is identical to ISR and shares exactly its states.
''')
    text_new('COMPUTATIONAL_COST_ANALYSIS.md', f'''# Actual computational cost

Attempted scientific units: **{len(records)}/22**. Measured allocated cost of all attempted units: **{spent:.9f} core-hours**. Actual recorded primitive SCF starts: **{scfs}**. Allocated cost is each unit's active monotonic wall time×4/3600; process CPU seconds are separate fields, never substituted.

The central/conservative full-plan estimates were4.559186491701/11.397966229253 core-hours, with per-job watchdogs and13/12.5 ceiling/stop. A partial campaign's cost cannot be compared as though it bought22 completed units. Missing planned unit cost fields in the frozen evaluator are retained as missing; recorded attempted expenditure is not a fictional estimate of their cost.

| Method | Observed target successes | Deployment replay core-hours/success |
|---|---:|---:|
{method_md}

Replay values are undefined when there are no successes or required costs are missing. Even a computed replay excludes original H/g acquisition, oracle-only candidates and balanced replicas. Do not turn benchmark cost or tiny formula-evaluation time into a cold-start efficiency advantage. Conventional compliance has identical reusable inputs and prediction cost. This panel does not measure an amortization break-even point.

All failures and interrupted work retain allocation. Unit-level source: `COMPUTATIONAL_COST_SOURCE.csv`, `runs/*/record.json`, `runs/*/live_cost.json` and durable `scf_calls.jsonl`. Initial-guess atomic solves may make actual SCF starts exceed the nominal130-property-SCF plan; starts are measured, not inferred from optimizer steps. No additional unit or free retry was added.
''')
    text_new('FAILURE_AND_CONVERGENCE_REPORT.md', f'''# Failures and convergence

| Frozen evaluated outcome | Count among22 planned units |
|---|---:|
{status_md}

| Reference | Outcome | Reasons |
|---|---|---|
{ref_md}

Frozen evaluator failure reasons: `{json.dumps(dict(reason_counts), sort_keys=True)}`.

Producer errors and statuses are preserved in `PROSPECTIVE_RESULTS.csv`; original traceback/logs and partially completed scientific data remain in each attempted unit directory. SCF nonconvergence, clamp nonconvergence, state failure, geometry infeasibility, target miss, technical error, timeout and not-run results are distinct. A missing endpoint has no fabricated target error or deformation energy.

Reference failure blocks the corresponding molecular block. Two infrastructure failures or budget guards pause execution. Scientific failures do not selectively suppress the competing method. No attempt is retried or replaced under this authorization. Endpoint convergence is not a nuclear-Hessian proof of a constrained minimum. See `evaluation/RUN_001.json:summary.replica_QC` for balanced numerical reproducibility.
''')
    text_new('STATISTICAL_LIMITATIONS.md', '''# Statistical and scientific limitations

The independent chemical cohort is n=2: acrolein and vinylacetylene, selected retrospectively because model actuator choices disagree. Two target signs within a molecule are correlated, as are four actuator evaluations under one target. Four numerical replicas add no chemical sample. No broad significance, cross-chemistry generalization or universal superiority claim is justified.

The18/20 archived selector agreement is preserved, not replaced by the disagreement-enriched prospective population. Acrolein's contrast depends on allowing nonbonded clamps; its bond-only subset gives identical choices. Vinylacetylene's alternative chemistry heuristic already selects ISR's alkene. No positive panel result establishes superiority to every chemistry heuristic or the mathematically identical compliance method.

The frozen primary endpoint is target attainment with common feasibility/state gates. An energy benefit is secondary and only comparable when both states attain the common band; differing actual attainment within that band is disclosed through the frozen normalization diagnostic. No exact-target nonlinear optimum, laboratory actuator feasibility or constrained vibrational stability is demonstrated.

Missing/technical/QC-invalid results make comparison inconclusive, even if fixed-denominator success counts are both zero. A reproducible scientific failure remains a negative observation under the frozen rules. Positive-target replicas do not separately replicate negative-target relaxation. Finite numerical reproducibility does not bound DFT method/basis error. No threshold was selected from these outcomes.
''')
    text_new('SCIENTIFIC_INTERPRETATION.md', f'''# Scientific interpretation

**{verdict}**. {finding}

{observed} Complete primary data: {summary['primary_complete']}; common reference/replica quality: {summary['common_reference_and_replica_QC']}.

Molecular successful-selection differences (of two): `{json.dumps(molecular_differences, sort_keys=True)}`. Positive differences in both settings under the predeclared consistency criterion: **{positive_in_both}**. An effect restricted to acrolein is also restricted to its nonbonded-actuator universe; it must not be described as independent of candidate-set definition. In the separately declared two-bond subset A/B select the same C2–C3 states and have identical outcomes, including any misses.

VERIFIED here means directly reconstructed or checked from the authorized records under the unchanged frozen evaluator. Raw energy/geometry consistency is checked independently; state and optimizer diagnostics are enforced from their provenance-linked records. SOURCE-REPORTED covers retained historical claims. INCONCLUSIVE covers missing or unresolved comparisons; FAIL denotes a failed declared criterion, not evidence of universal method failure.

The experiment asks about independent electronic-target attainment after nonlinear neutral clamp relaxation. Harmonic compliance optimality and A/D equivalence are established mathematical facts, not discoveries. All predictors, candidates, thresholds and reference targets remain frozen. A lower-energy missed target is not useful success.

The preserved Phase-I evidence includes conventional optimization success8/9 versus ISR7/9 and no established Stage31 acquisition-efficiency superiority over chemistry-only selection. This new pilot tests a different, narrower comparator and does not overturn those findings. A benefit over normalized-gradient selection cannot be promoted to superiority over full nonlinear constrained QM optimization.

Energy comparison, candidate yield and oracle regret are in `ENERGY_COMPARISON.csv`. Censored/missing values remain empty. A lack of primary success-rate difference is not overcome by promoting secondary energy or model agreement. If the campaign is incomplete, neither favorable nor unfavorable selector superiority is established by unobserved candidates.

Any positive outcome is limited to this selected panel and available intervention universe. Any gradient advantage, tie, infeasible ISR state or model target miss is retained. The results alone cannot guarantee flagship-Nature significance. No manuscript edits or expanded QM campaign are made.
''')
    text_new('FINAL_STAGE32_SCIENTIFIC_AUDIT.md', f'''# Final Stage32 scientific audit

Execution/evaluation timestamp: {date}. Frozen verdict: **{verdict}**.

{finding}

Authorized units22; attempted{len(records)}. Categories: `{json.dumps(kinds, sort_keys=True)}`. Actual attempted allocation{spent:.9f} core-hours, SCF starts{scfs}. {observed}

The observed success counts are not interpreted as method equivalence when primary/QC data are incomplete. Original Phase-I/II records, all592 source/29 frozen-artifact hashes and the preparation seal were verified before execution and evaluation. Original manuscript and earlier datasets were not edited. Historical integrity scope remains the named baseline/source manifests; no complete historical Stage31 whole-tree baseline is invented.

The literal human authorization is in `HUMAN_AUTHORIZATION.json`. Only frozen units were attempted, under the per-unit watchdog and resource guards. No original D1 execution, new reference property-gradient acquisition, electronic nuclear Hessian, cation geometry relaxation, changed target, candidate removal or replacement job occurred. Neutral force evaluations intrinsic to the approved clamp optimizations are included in those units. Completed/failed jobs were not rerun.

ISR is conventional constrained compliance with identical derivatives and constraints. Both primary success and numerical/physical criteria were applied to all methods without reranking. The primary candidate set includes acrolein's nonbonded coordinates; its separate bond-only sensitivity is an identical-choice tie. Two molecules and four sign cells support only paired descriptive reporting.

The frozen evaluator was used unchanged with raw-log verification. Any additional raw-diagnostic investigation is explicitly exploratory and cannot alter its verdict. No experimental superiority or total-cost advantage is inferred from incomplete data, harmonic mathematics or numerical replicas. Further QM, retries or a broader campaign require separate instructions; the current authorized run is stopped at its frozen boundaries.
''')
    text_new('REPRODUCIBILITY.md', '''# Reproducibility

All paths below are project-relative under `stage32_isr_comparative_benchmark/phase3/` unless stated otherwise. `HUMAN_AUTHORIZATION.json` binds the exact human phrase, study/preparation hashes and22-unit resource limits. The unmodified pre-execution plan and its historical NOT_AUTHORIZED labels remain preserved snapshots; authorization is a separate record.

`PREPARATION_MANIFEST_SHA256.json` seals prepared code, input configurations and preflight reports. `../phase2/SOURCE_DATA_MANIFEST_SHA256.json` binds592 archived sources and29 frozen artifacts. `ADAPTER_SOURCE_SHA256.json` records copied helper and installed API hashes; `ENVIRONMENT.json` identifies the existing interpreter and package versions. Relevant Python API hashes are not a full binary distribution seal.

Per attempted unit, `runs/<unit_id>/` retains its input-linked record, SCF-call events, raw logs, orbital arrays/checkpoints when produced, optimizer traces, status, measured cost and output hashes. Failed or partial attempts are not removed or overwritten. `runs/records.json` is the attempted-record list. Unattempted units are represented by the unchanged evaluator as NOT_RUN.

The exact evaluation command from project root is:

```sh
/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B stage32_isr_comparative_benchmark/phase3/evaluate_adapter.py stage32_isr_comparative_benchmark/phase3/runs/records.json --output stage32_isr_comparative_benchmark/phase3/evaluation/NEW_NAME.json
```

This launches no QM and refuses an existing output filename. `evaluate_adapter.py` calls the unchanged Phase-II evaluator with raw-log verification. `export_results.py` writes the required tables/reports to new filenames only; it does not change acceptance rules. `plot_results.py` creates standalone figures and source CSV files from the evaluated data. Figure layout choices are presentation, not predeclared new scientific endpoints. Original12 evaluator tests passed again before launch; preflight operational tests were synthetic and are not scientific evidence.

`MANIFEST_SHA256.json` seals final Phase-III outputs and references the preparation/study hashes. Timestamps use the local UTC system clock without external attestation. Reproducing a new QM run is not authorized by this documentation; do not delete or reuse completed job directories. Any amendment, repair or additional calculation must preserve originals and disclose its scope before proceeding.
''')
    atomic_json(HERE / 'RESULT_EXPORT_PROVENANCE.json', {'UTC': date, 'evaluation_sha256': sha(evaluation_path),
                'records_sha256': sha(HERE / 'runs/records.json'), 'frozen_rules_changed': False,
                'attempted_units': len(records), 'actual_attempted_allocated_core_h': spent,
                'primitive_SCF_starts': scfs, 'primary_verdict': verdict, 'unit_category_counts': kinds})
    print(json.dumps({'verdict': verdict, 'attempted': len(records), 'allocated_core_h': spent}, indent=2))


if __name__ == '__main__':
    main()
