"""Final QC for the Stage-32 finalization package, then write MANIFEST_SHA256.json.

Read-only with respect to all QM data and frozen files. Launches no QM.
Exit code 1 if any check fails (the manifest is still written, with all_pass=false).
"""
import csv
import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

FIN = Path(__file__).resolve().parents[1]
P3 = FIN.parent
S32 = P3.parent
P2 = S32 / 'phase2'
ROOT = S32.parent
REQUIRED = ['README.md', 'EXECUTION_AND_PROVENANCE_AUDIT.md', 'COMPLETE_QM_RESULTS.csv', 'REFERENCE_AND_REPLICA_ANALYSIS.md',
            'FROZEN_EVALUATOR_AUDIT.md', 'PRIMARY_PAIRED_COMPARISON.csv', 'PRIMARY_ENDPOINT_RESULTS.md',
            'SECONDARY_ENDPOINT_RESULTS.md', 'ENERGY_COMPARISON.csv', 'CANDIDATE_SET_SENSITIVITY.md',
            'COMPUTATIONAL_COST_AUDIT.md', 'PHYSICAL_INTERPRETATION.md', 'FIGURE_CAPTIONS.md', 'SCIENTIFIC_CLAIM_AUDIT.md',
            'LIMITATIONS.md', 'FINAL_STAGE32_SCIENTIFIC_REPORT.md', 'NATURE_MANUSCRIPT_IMPLICATIONS.md', 'REPRODUCIBILITY.md']


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for c in iter(lambda: f.read(1 << 20), b''):
            h.update(c)
    return h.hexdigest()


def rows(p):
    return list(csv.DictReader(Path(p).open()))


def close(a, b, tol=1e-12):
    return abs(float(a) - float(b)) <= tol


def main():
    checks = {}
    ev = json.loads((P3 / 'evaluation/RUN_001.json').read_text())
    evu = {u['unit_id']: u for u in ev['units']}
    audit = json.loads((FIN / 'data/EXECUTION_AUDIT.json').read_text())
    study = json.loads((P2 / 'FROZEN_STUDY.json').read_text())
    # 1-2 execution integrity, 22/22
    checks['01_execution_audit_all_pass'] = audit['all_execution_checks_pass']
    recs = json.loads((P3 / 'runs/records.json').read_text())
    checks['02_22_of_22_units'] = len(recs) == 22 and {r['unit_id'] for r in recs} == {u['unit_id'] for u in study['units']} and all(r['status'] == 'DONE' for r in recs)
    # 3 no new QM since campaign end
    last = datetime.fromisoformat(audit['last_completion_UTC']).timestamp()
    newest = max(p.stat().st_mtime for p in (P3 / 'runs').rglob('*') if p.is_file())
    run_dirs = [p for p in (P3 / 'runs').iterdir() if p.is_dir()]
    ps = subprocess.run(['ps', '-axo', 'command'], capture_output=True, text=True).stdout
    checks['03_no_new_QM'] = (newest <= last + 5 and len(run_dirs) == 22
                              and not [l for l in ps.splitlines() if 'qm_worker.py' in l or 'execute_pilot.py' in l]
                              and not list(FIN.rglob('*.out')) and not list(FIN.rglob('*.chk')))
    # 4 frozen files unchanged (fast re-hash of frozen package + preparation seal)
    m2 = json.loads((P2 / 'SOURCE_DATA_MANIFEST_SHA256.json').read_text())
    fro = all(sha(ROOT / k) == v['sha256'] for k, v in {**m2['source_data'], **m2['frozen_artifacts']}.items())
    prep = json.loads((P3 / 'PREPARATION_MANIFEST_SHA256.json').read_text())
    fro = fro and all(sha(P3 / k) == v for k, v in prep['files'].items())
    m1 = json.loads((S32 / 'DELIVERABLE_MANIFEST_SHA256.json').read_text())
    fro = fro and all(sha(S32 / k) == (v['sha256'] if isinstance(v, dict) else v) for k, v in m1.items())
    checks['04_frozen_phase1_phase2_preparation_unchanged'] = fro
    # 5 manuscript
    ms = Path('/Users/ddas/Downloads/Inverse Structural Response — Nature Manuscript — Numbered Rendered LaTeX Equations — 2026-10-23.docx')
    checks['05_original_manuscript_unchanged'] = sha(ms) == '6e7be4e56764eb3165c4259cc707e41b008ff0c78d02d6a7c0eecc53df4dc34d'
    # 6 frozen evaluator used, re-run identical
    rerun = json.loads((FIN / 'evaluation/FROZEN_EVALUATOR_RERUN.json').read_text())
    a, b = dict(ev), dict(rerun)
    a.pop('adapter_provenance'); b.pop('adapter_provenance')
    checks['06_frozen_evaluator_used_and_reproduced'] = (a == b and sha(P2 / 'analysis/evaluate_results.py') == m2['frozen_artifacts']['stage32_isr_comparative_benchmark/phase2/analysis/evaluate_results.py']['sha256'])
    # 7 primary endpoint unchanged
    checks['07_primary_endpoint_unchanged'] = study['criteria']['target_tolerance_eV'] == 0.002 and ev['summary']['primary_verdict'] == 'ISR_HIGHER_PRIMARY_SUCCESS'
    # 8 fair treatment: identical configuration/criteria in every input; identical code path
    inputs = [json.loads((P3 / 'inputs' / (u['unit_id'] + '.json')).read_text()) for u in study['units']]
    checks['08_equal_treatment'] = all(i['configuration'] == study['configuration'] and i['criteria'] == study['criteria'] for i in inputs)
    # 9 target errors + 10 energy units: COMPLETE_QM_RESULTS vs evaluator
    full = rows(FIN / 'COMPLETE_QM_RESULTS.csv')
    ok9 = ok10 = True
    for r in full:
        e = evu[r['unit_id']]
        if r['kind'] != 'reference':
            ok9 &= close(r['signed_target_error_eV'], e['target_error_eV']) and close(r['absolute_target_error_eV'], e['absolute_target_error_eV'])
            ok9 &= close(float(r['actual_delta_IP_eV']) - float(r['requested_delta_IP_eV']), e['target_error_eV'], 1e-10)
            ok10 &= close(r['QM_deformation_kcal'], e['deformation_kcal'])
            # kcal/mol deformation must equal (E_endpoint - E_ref) [Eh] x 627.509474, from the endpoint record
            rec = next(x for x in recs if x['unit_id'] == r['unit_id'])
            ok10 &= close((rec['points']['endpoint']['neutral_E_Eh'] - study['models'][r['molecule']]['reference_neutral_Eh']) * 627.509474,
                          r['QM_deformation_kcal'], 1e-9)
    checks['09_target_errors_match_evaluator'] = ok9
    checks['10_energy_units_kcal_consistent'] = ok10
    # 11 replicas
    reps = rows(FIN / 'data/REPLICA_COMPARISON.csv')
    checks['11_replicas_within_frozen_limits'] = all(abs(float(r['IP_difference_eV'])) <= 2e-4 and abs(float(r['energy_difference_kcal'])) <= 0.005 and float(r['aligned_RMSD_A']) <= 0.002 for r in reps) and len(reps) == 4
    # 12 claims vs tables: key numbers present in reports and equal to computed values
    s = json.loads((FIN / 'data/ANALYSIS_SUMMARY.json').read_text())
    report = (FIN / 'FINAL_STAGE32_SCIENTIFIC_REPORT.md').read_text()
    prim = s['primary']
    key = [f"**{prim['ISR_successes']}/4**", f"**{prim['gradient_successes']}/4**", f"D_S = +{prim['D_S_molecule_weighted']:.2f}",
           f"{s['cost']['stage32_validation_total_alloc_core_h']:.4f}", '−4.182', '−4.279', '−0.031', '−0.024']
    pairs = rows(FIN / 'PRIMARY_PAIRED_COMPARISON.csv')
    checks['12_claims_match_tables'] = (all(k in report for k in key) and prim['frozen_evaluator_D_S'] == prim['D_S_molecule_weighted'] == 0.5
                                        and sum(int(p['ISR_success']) for p in pairs) == 4 and sum(int(p['gradient_success']) for p in pairs) == 2
                                        and ev['summary']['methods']['ISR']['successful_selections'] == 4 and ev['summary']['methods']['GRADIENT']['successful_selections'] == 2)
    # 13 figures vs source data vs tables
    byid = {r['unit_id']: r for r in full}
    f1 = rows(FIN / 'figures/FIGURE_1_SOURCE_DATA.csv')
    ok13 = len(f1) == 16 and all(close(float(r['signed_target_error_meV']) / 1000, evu[r['unit_id']]['target_error_eV'], 1e-12) and (r['primary_success'] == str(evu[r['unit_id']]['success'])) for r in f1)
    f2 = rows(FIN / 'figures/FIGURE_2_SOURCE_DATA.csv')
    ok13 &= all(close(float(r['ISR_abs_error_meV']) / 1000, next(float(p['ISR_target_error_eV']) for p in pairs if p['molecule'] == r['molecule'] and p['target_eV'] == r['target_eV']), 1e-12) for r in f2 if r['figure'] == 'F2a')
    f3 = rows(FIN / 'figures/FIGURE_3_SOURCE_DATA.csv')
    ok13 &= all(close(r['QM_deformation_kcal'], evu[r['unit_id']]['deformation_kcal']) for r in f3 if r['figure'] == 'F3a')
    f5 = rows(FIN / 'figures/FIGURE_5_SOURCE_DATA.csv')
    ok13 &= close(sum(float(r['allocated_core_h']) for r in f5 if r['figure'] == 'F5a' and r['component'].startswith('Stage 32')), ev['summary']['campaign_spent_core_h_lower_bound'], 1e-9)
    ok13 &= all((FIN / 'figures' / f'{n}.{x}').exists() for n in ('FIGURE_1_TARGET_ATTAINMENT_ALL_CANDIDATES', 'FIGURE_2_PAIRED_PRIMARY_OUTCOME', 'FIGURE_3_DEFORMATION_ENERGIES', 'FIGURE_4_MECHANISM_AND_SENSITIVITY', 'FIGURE_5_COST_AND_REPRODUCIBILITY') for x in ('pdf', 'png'))
    checks['13_figures_match_source_data'] = ok13
    # 14 failures preserved
    fails = [u for u in ev['units'] if u['outcome'] == 'FAIL']
    checks['14_failures_preserved'] = len(fails) == 7 and all((P3 / 'runs' / u['unit_id'] / 'endpoint_C.out').exists() for u in fails) and sum(r['frozen_evaluator_outcome'] == 'FAIL' for r in full) == 7
    # 15 statistics respect n: no significance claims in final report
    checks['15_no_significance_claims'] = not re.search(r'statistically significant|p\s*<\s*0\.05', report, re.I)
    # 16 cost conventions stated
    cost_md = (FIN / 'COMPUTATIONAL_COST_AUDIT.md').read_text()
    checks['16_cost_conventions_and_limits_stated'] = 'wall time × 4' in cost_md and 'Hessian-free' in cost_md and 'not' in cost_md
    # 17 post hoc labelled
    phys = (FIN / 'PHYSICAL_INTERPRETATION.md').read_text()
    checks['17_post_hoc_labelled_exploratory'] = 'EXPLORATORY' in phys and 'post hoc' in phys and 'Exploratory' in (FIN / 'CANDIDATE_SET_SENSITIVITY.md').read_text()
    # 18 archived outputs present
    checks['18_all_required_outputs_present'] = all((FIN / f).exists() and (FIN / f).stat().st_size > 0 for f in REQUIRED)
    # extra: optimizer logs use the frozen electronic settings
    opt_ok = True
    for d in (P3 / 'runs').iterdir():
        o = d / 'optimization.out'
        if o.exists():
            t = o.read_text(errors='replace').split('#INFO: ******************** input file end ********************', 1)[1]
            opt_ok &= all(x in t for x in ('basis = aug-cc-pvdz', 'XC functionals = b3lyp', 'version=d3bj', 'grids dens level: 5', 'SCF conv_tol = 1e-10', "<class 'pyscf.dft.rks.RKS'>", '[INPUT] charge = 0'))
    checks['19_optimizer_logs_frozen_method'] = opt_ok
    all_pass = all(checks.values())
    manifest = {'UTC': datetime.now(timezone.utc).isoformat(), 'scope': 'Stage-32 Phase-III finalization package; no QM launched',
                'qc_checks': checks, 'all_pass': all_pass, 'self_hash_excluded': True,
                'phase2_manifest_sha256': sha(P2 / 'SOURCE_DATA_MANIFEST_SHA256.json'),
                'preparation_manifest_sha256': sha(P3 / 'PREPARATION_MANIFEST_SHA256.json'),
                'evaluation_RUN_001_sha256': sha(P3 / 'evaluation/RUN_001.json'),
                'records_sha256': sha(P3 / 'runs/records.json'),
                'finalization_files': {str(p.relative_to(FIN)): sha(p) for p in sorted(FIN.rglob('*'))
                                       if p.is_file() and p.name != 'MANIFEST_SHA256.json' and '.mplcache' not in p.parts},
                'phase3_preexisting_outputs_as_found': {str(p.relative_to(P3)): sha(p) for p in sorted(P3.rglob('*'))
                                                        if p.is_file() and FIN not in p.parents and 'plot_cache' not in p.parts}}
    (FIN / 'MANIFEST_SHA256.json').write_text(json.dumps(manifest, indent=1) + '\n')
    print(json.dumps(checks, indent=1)); print('ALL_PASS', all_pass, 'files', len(manifest['finalization_files']), len(manifest['phase3_preexisting_outputs_as_found']))
    raise SystemExit(0 if all_pass else 1)


if __name__ == '__main__':
    main()
