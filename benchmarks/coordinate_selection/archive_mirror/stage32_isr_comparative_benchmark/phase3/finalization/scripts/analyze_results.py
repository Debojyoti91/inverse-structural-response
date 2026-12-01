"""Stage-32 finalization analysis from the completed QM records. No QM.

Inputs (read only): frozen Phase-II study/predictions, phase3/runs/*, the frozen
evaluator output phase3/evaluation/RUN_001.json, the independent audit written
by audit_execution.py, archived Stage-28 arrays and the Stage-28 cost ledger.
Outputs: finalization/*.csv and finalization/data/*.{csv,json}.

PRIMARY numbers are copied from the frozen evaluator and cross-checked against
the independent recomputation. Everything labelled EXPLORATORY is post hoc and
never alters the frozen primary endpoint.
"""
import csv
import json
from pathlib import Path

import numpy as np

FIN = Path(__file__).resolve().parents[1]
P3 = FIN.parent
S32 = P3.parent
P2 = S32 / 'phase2'
ROOT = S32.parent
DATA = FIN / 'data'
EV, KCAL, BOHR = 27.211386245988, 627.509474, 0.52917721092
TOL = 0.002
LABEL = {('acrolein', '1;3'): 'C1···C3', ('acrolein', '2;3'): 'C2–C3', ('acrolein', '3;4'): 'C3=O4',
         ('acrolein', '1;4'): 'C1···O4', ('vinylacetylene', '1;2'): 'C1=C2', ('vinylacetylene', '2;3'): 'C2–C3',
         ('vinylacetylene', '3;4'): 'C3≡C4', ('vinylacetylene', '1;3'): 'C1···C3'}
BONDED = {'C1···C3': False, 'C1···O4': False, 'C2–C3': True, 'C3=O4': True, 'C1=C2': True, 'C3≡C4': True}


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open('w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in r.items()})


def kabsch_mass(r0, x, m):
    a = r0 - np.average(r0, axis=0, weights=m)
    b = x - np.average(x, axis=0, weights=m)
    u, _, vt = np.linalg.svd(b.T @ (m[:, None] * a))
    d = np.eye(3); d[-1, -1] = np.sign(np.linalg.det(u @ vt))
    return b @ (u @ d @ vt) - a


def kabsch(a, b):
    a0, b0 = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(b0.T @ a0)
    d = np.eye(3); d[-1, -1] = np.sign(np.linalg.det(u @ vt))
    return b0 @ (u @ d @ vt) - a0


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    study = json.loads((P2 / 'FROZEN_STUDY.json').read_text())
    preds = {r['candidate_id']: r for r in csv.DictReader((P2 / 'FROZEN_PREDICTIONS.csv').open())}
    ev = json.loads((P3 / 'evaluation/RUN_001.json').read_text())
    evu = {u['unit_id']: u for u in ev['units']}
    ind = {r['unit_id']: r for r in json.loads((DATA / 'INDEPENDENT_UNIT_RECOMPUTATION.json').read_text())}
    recs = {r['unit_id']: r for r in json.loads((P3 / 'runs/records.json').read_text())}
    audit = json.loads((DATA / 'EXECUTION_AUDIT.json').read_text())
    audu = {u['unit_id']: u for u in audit['units']}
    models = study['models']
    sel = study['selectors']
    alt = study['alternative_chemistry']
    out = {}

    # ------------------------------------------------ frozen ranking verification
    rank_check = {}
    for name in models:
        group = [p for p in preds.values() if p['molecule'] == name and p['target_IP_eV'] == '0.025']
        by_ret = [LABEL[(name, p['atoms_1based'])] for p in sorted(group, key=lambda p: -float(p['retention']))]
        by_grad = [LABEL[(name, p['atoms_1based'])] for p in sorted(group, key=lambda p: -float(p['gradient_score']))]
        neg = [p for p in preds.values() if p['molecule'] == name and p['target_IP_eV'] == '-0.025']
        same_sign = (sorted(neg, key=lambda p: -float(p['retention']))[0]['role'] == sorted(group, key=lambda p: -float(p['retention']))[0]['role']
                     and sorted(neg, key=lambda p: -float(p['gradient_score']))[0]['role'] == sorted(group, key=lambda p: -float(p['gradient_score']))[0]['role'])
        rank_check[name] = {'ISR_compliance_order_by_retention': by_ret, 'gradient_order_by_score': by_grad,
                            'chemistry_choice': LABEL[(name, next(p['atoms_1based'] for p in group if p['role'] == 'CHEMISTRY'))],
                            'chemistry_alternative_choice': LABEL[(name, next(p['atoms_1based'] for p in group if p['role'] == alt[name]))],
                            'retention': {LABEL[(name, p['atoms_1based'])]: float(p['retention']) for p in group},
                            'gradient_score': {LABEL[(name, p['atoms_1based'])]: float(p['gradient_score']) for p in group},
                            'csv_rank_columns_consistent': all(
                                int(p['ISR_rank']) == by_ret.index(LABEL[(name, p['atoms_1based'])]) + 1 and
                                int(p['gradient_rank']) == by_grad.index(LABEL[(name, p['atoms_1based'])]) + 1 and
                                p['ISR_rank'] == p['compliance_rank'] for p in group),
                            'top_choices_sign_independent': same_sign}
    # bond-only universe (frozen secondary sensitivity for acrolein; applied to both for completeness)
    for name in models:
        group = [p for p in preds.values() if p['molecule'] == name and p['target_IP_eV'] == '0.025' and BONDED[LABEL[(name, p['atoms_1based'])]]]
        rank_check[name]['bond_only_ISR_choice'] = LABEL[(name, max(group, key=lambda p: float(p['retention']))['atoms_1based'])]
        rank_check[name]['bond_only_gradient_choice'] = LABEL[(name, max(group, key=lambda p: float(p['gradient_score']))['atoms_1based'])]
    out['frozen_rankings'] = rank_check

    # ------------------------------------------------ archived linear model at actual geometry (exploratory)
    arch = {}
    for name, model in models.items():
        with np.load(ROOT / model['source']) as z:
            arch[name] = {k: np.array(z[k]) for k in ('N', 'K', 'J_ip', 'masses', 'r0')}
        with np.load(ROOT / Path(model['source']).parent / 'r0_ref.npz') as z:
            arch[name]['n_grad'] = np.array(z['n_grad']).reshape(-1)

    def linear_model(name, geom):
        a = arch[name]
        m = a['masses'].ravel()
        r0 = np.array(models[name]['geometry_A'])
        dx = (kabsch_mass(r0, geom, m) / BOHR).reshape(-1)
        mv = np.repeat(m, 3)
        q = a['N'].T @ (mv * dx)
        resid = dx - a['N'] @ q
        return {'q': q, 'JTq_eV': float(a['J_ip'] @ q), 'harmonic_kcal': float(0.5 * q @ (a['K'] * q) * KCAL),
                'force_term_kcal': float(a['n_grad'] @ dx * KCAL), 'q_norm': float(np.linalg.norm(q)),
                'projection_residual_bohr': float(np.abs(resid).max()),
                'gram_error': float(np.abs(a['N'].T @ (mv[:, None] * a['N']) - np.eye(a['N'].shape[1])).max())}

    # ------------------------------------------------ complete results table
    method_of = {}
    for cid, p in preds.items():
        names = [m for m, role in sel.items() if role == p['role']]
        if alt[p['molecule']] == p['role']:
            names.append('CHEMISTRY_ALT')
        method_of[cid] = names
    ref_fresh = {name: ind['REF_' + name]['endpoint_IP_eV'] for name in models}
    rows = []
    for spec in study['units']:
        uid = spec['unit_id']
        e, i, r, a = evu[uid], ind[uid], recs[uid], audu[uid]
        name = spec['molecule']
        model = models[name]
        row = {'order': spec['order'], 'unit_id': uid, 'kind': spec['kind'], 'molecule': name}
        if spec['kind'] == 'reference':
            row.update({'target_sign': '', 'actuator': '(reference R0)', 'selected_by': '',
                        'archived_reference_IP_eV': model['reference_IP_eV'], 'fresh_reference_IP_eV': i['endpoint_IP_eV'],
                        'endpoint_IP_eV': i['endpoint_IP_eV'], 'actual_delta_IP_eV': i['delta_IP_vs_archived_reference_eV'],
                        'endpoint_neutral_E_Eh': i['endpoint_neutral_E_Eh'], 'endpoint_cation_E_Eh': i['endpoint_cation_E_Eh'],
                        'neutral_minus_archived_Eh': i['neutral_minus_archived_Eh'], 'cation_minus_archived_Eh': i['cation_minus_archived_Eh'],
                        'cation_state_gap_eV': i['cation_state_gap_eV'],
                        'electronic_state_status': 'PASS' if not [f for f in i['independent_failures'] if 'REFERENCE' not in f] else 'FAIL',
                        'primary_success': '', 'frozen_evaluator_outcome': e['outcome'], 'failure_reason': ';'.join(e['failures']),
                        'numerical_convergence': 'all SCF converged' if a['unconverged_scf_events'] == 0 else 'UNCONVERGED SCF PRESENT'})
        else:
            cid = spec['candidate_id']
            p = preds[cid]
            lab = LABEL[(name, p['atoms_1based'])]
            lm = linear_model(name, np.array(r['points']['endpoint']['geometry_A']))
            row.update({'target_sign': '+' if float(p['target_IP_eV']) > 0 else '-', 'actuator': lab,
                        'atoms_1based': p['atoms_1based'], 'coordinate_class': 'bonded' if BONDED[lab] else 'nonbonded',
                        'role': p['role'], 'selected_by': ';'.join(method_of[cid]) if spec['kind'] == 'candidate' else 'REPLICA of ' + ';'.join(method_of[cid]),
                        'ISR_rank': int(p['ISR_rank']), 'gradient_rank': int(p['gradient_rank']),
                        'retention': float(p['retention']), 'gradient_score': float(p['gradient_score']),
                        'reference_distance_A': float(p['reference_distance_A']), 'clamp_change_A': float(p['clamp_change_A']),
                        'clamp_value_A': float(p['clamp_value_A']), 'achieved_clamp_distance_A': i['clamp_distance_A'],
                        'clamp_error_A': i['clamp_error_A'],
                        'archived_reference_IP_eV': model['reference_IP_eV'], 'fresh_reference_IP_eV': ref_fresh[name],
                        'endpoint_IP_eV': i['endpoint_IP_eV'], 'actual_delta_IP_eV': i['delta_IP_vs_archived_reference_eV'],
                        'requested_delta_IP_eV': float(p['target_IP_eV']), 'signed_target_error_eV': e['target_error_eV'],
                        'absolute_target_error_eV': e['absolute_target_error_eV'],
                        'relative_target_error': e['absolute_target_error_eV'] / 0.025,
                        'signed_error_vs_fresh_reference_eV_EXPLORATORY': i['endpoint_IP_eV'] - ref_fresh[name] - float(p['target_IP_eV']),
                        'predicted_delta_IP_eV': float(p['predicted_IP_change_eV']),
                        'predicted_deformation_kcal': float(p['harmonic_deformation_kcal']),
                        'QM_deformation_kcal': e['deformation_kcal'],
                        'QM_minus_harmonic_kcal': e['energy_prediction_error_kcal'],
                        'QM_over_harmonic': e['QM_over_harmonic_energy'],
                        'half_point_delta_IP_eV': i['half_IP_change_eV'],
                        'linear_model_JTq_at_actual_geometry_eV_EXPLORATORY': lm['JTq_eV'],
                        'electronic_residual_dIP_minus_JTq_eV_EXPLORATORY': i['delta_IP_vs_archived_reference_eV'] - lm['JTq_eV'],
                        'structural_delivery_JTq_minus_target_eV_EXPLORATORY': lm['JTq_eV'] - float(p['target_IP_eV']),
                        'harmonic_energy_at_actual_geometry_kcal_EXPLORATORY': lm['harmonic_kcal'],
                        'mass_weighted_amplitude_norm_EXPLORATORY': lm['q_norm'],
                        'mode_projection_residual_max_bohr': lm['projection_residual_bohr'],
                        'max_aligned_atom_displacement_A': i['max_aligned_atom_displacement_A'],
                        'max_reference_bond_change_A': i['max_reference_bond_change_A'],
                        'max_bond_angle_change_deg': i['max_bond_angle_change_deg'],
                        'torsion_change_deg': i['torsion_change_deg'], 'plane_RMS_A': i['plane_RMS_A'],
                        'min_pair_distance_A': i['min_pair_distance_A'], 'connectivity_unchanged': i['connectivity_unchanged'],
                        'feasibility_status': 'PASS' if not [f for f in e['failures'] if f in {'MAX_DISPLACEMENT', 'BOND_CHANGE', 'ANGLE_CHANGE', 'SHORT_CONTACT', 'CONNECTIVITY_CHANGE', 'OUT_OF_PLANE', 'CONFORMER_CHANGE', 'CLAMP_NOT_HELD', 'NEGATIVE_DEFORMATION'}] else 'FAIL',
                        'electronic_state_status': 'PASS' if e.get('numerically_valid') else 'FAIL',
                        'S2_cation_endpoint': r['points']['endpoint']['state']['S2_cation'],
                        'min_occupied_overlap_any_point': min(min(r['points'][k]['state']['neutral_occupied_overlap'], r['points'][k]['state']['cation_occupied_overlap']) for k in r['points']),
                        'min_hole_overlap_any_point': min(r['points'][k]['state']['hole_overlap'] for k in r['points']),
                        'fresh_minus_endpoint_neutral_Eh': i['fresh_minus_endpoint_neutral_Eh'],
                        'fresh_minus_endpoint_IP_eV': i['fresh_minus_endpoint_IP_eV'],
                        'stability_all_pass': i['stability_all_true'],
                        'primary_success': bool(e['success']) if spec['kind'] == 'candidate' else '',
                        'unit_target_attained': bool(e['success']),
                        'frozen_evaluator_outcome': e['outcome'], 'failure_reason': ';'.join(e['failures']),
                        'optimizer_converged': r['optimization']['converged'], 'optimizer_steps': r['optimization']['steps'],
                        'final_grms_Eh_bohr': r['optimization']['convergence_grms_Eh_bohr'],
                        'final_gmax_Eh_bohr': r['optimization']['convergence_gmax_Eh_bohr'],
                        'numerical_convergence': ('optimizer converged; all SCF converged' if r['optimization']['converged'] and a['unconverged_scf_events'] == 0 else 'NONCONVERGENCE'),
                        'optimizer_initial_guess': i['optimizer_initial_guess_logged']})
        row.update({'n_scf_events': a['n_scf_events'], 'wall_s': r['wall_s'], 'allocated_core_h': e['cost_core_h'],
                    'process_cpu_core_h': r['actual_process_cpu_s'] / 3600,
                    'record_path': f'stage32_isr_comparative_benchmark/phase3/runs/{uid}/record.json',
                    'endpoint_neutral_log': r['points']['endpoint']['neutral_log'],
                    'endpoint_cation_log': r['points']['endpoint']['cation_log'],
                    'independent_recomputation_agrees': bool(e['success'] == i['independent_success'] and sorted(e['failures']) == sorted(i['independent_failures']))})
        rows.append(row)
    write_csv(FIN / 'COMPLETE_QM_RESULTS.csv', rows)
    byid = {r['unit_id']: r for r in rows}

    # ------------------------------------------------ primary paired comparison
    cells = []
    for name in models:
        for target in (-0.025, 0.025):
            sign = 'm' if target < 0 else 'p'
            def cid(role):
                return next(p['candidate_id'] for p in preds.values() if p['molecule'] == name and p['role'] == role and float(p['target_IP_eV']) == target)
            a, b = byid[cid('ISR')], byid[cid('GRADIENT')]
            sa, sb = bool(a['primary_success']), bool(b['primary_success'])
            outcome = ('BOTH_SUCCESS_TIE' if sa and sb else 'ISR_ONLY_SUCCESS' if sa else 'GRADIENT_ONLY_SUCCESS' if sb else 'BOTH_FAIL_TIE')
            cells.append({'molecule': name, 'target_eV': target, 'ISR_choice': a['actuator'], 'gradient_choice': b['actuator'],
                          'ISR_unit': a['unit_id'], 'gradient_unit': b['unit_id'],
                          'ISR_actual_delta_IP_eV': a['actual_delta_IP_eV'], 'gradient_actual_delta_IP_eV': b['actual_delta_IP_eV'],
                          'ISR_signed_error_eV': a['signed_target_error_eV'], 'gradient_signed_error_eV': b['signed_target_error_eV'],
                          'ISR_target_error_eV': a['absolute_target_error_eV'], 'gradient_target_error_eV': b['absolute_target_error_eV'],
                          'ISR_feasibility': a['feasibility_status'], 'gradient_feasibility': b['feasibility_status'],
                          'ISR_state': a['electronic_state_status'], 'gradient_state': b['electronic_state_status'],
                          'ISR_success': int(sa), 'gradient_success': int(sb), 'paired_difference_ISR_minus_gradient': int(sa) - int(sb),
                          'outcome': outcome, 'favours': 'ISR' if sa > sb else 'GRADIENT' if sb > sa else 'NEITHER',
                          'gradient_failure_reason': b['failure_reason'], 'ISR_failure_reason': a['failure_reason']})
    write_csv(FIN / 'PRIMARY_PAIRED_COMPARISON.csv', cells)
    D = sum(c['paired_difference_ISR_minus_gradient'] for c in cells) / 4
    prim = {'ISR_successes': sum(c['ISR_success'] for c in cells), 'gradient_successes': sum(c['gradient_success'] for c in cells),
            'D_S_molecule_weighted': 0.5 * sum(0.5 * sum(c['paired_difference_ISR_minus_gradient'] for c in cells if c['molecule'] == n) for n in models),
            'D_S_cell_mean': D,
            'ISR_only': sum(c['outcome'] == 'ISR_ONLY_SUCCESS' for c in cells), 'gradient_only': sum(c['outcome'] == 'GRADIENT_ONLY_SUCCESS' for c in cells),
            'both_success': sum(c['outcome'] == 'BOTH_SUCCESS_TIE' for c in cells), 'both_fail': sum(c['outcome'] == 'BOTH_FAIL_TIE' for c in cells),
            'per_molecule_difference': {n: sum(c['paired_difference_ISR_minus_gradient'] for c in cells if c['molecule'] == n) for n in models},
            'per_sign_difference': {s: sum(c['paired_difference_ISR_minus_gradient'] for c in cells if (c['target_eV'] > 0) == (s == '+')) for s in '-+'},
            'frozen_evaluator_verdict': ev['summary']['primary_verdict'],
            'frozen_evaluator_D_S': ev['summary']['primary_paired_success_difference'],
            'positive_in_both_molecules': all(v > 0 for v in [sum(c['paired_difference_ISR_minus_gradient'] for c in cells if c['molecule'] == n) for n in models]),
            'primary_complete': ev['summary']['primary_complete'], 'common_QC': ev['summary']['common_reference_and_replica_QC']}
    # exact sign-flip enumeration over the 2 discordant cells (descriptive context only)
    prim['exact_two_sided_sign_test_p_over_discordant_cells_DESCRIPTIVE'] = 0.5 if prim['ISR_only'] + prim['gradient_only'] == 2 else None
    out['primary'] = prim

    # ------------------------------------------------ secondary: energies / regret / chemistry
    energy_rows = []
    secondary_cells = {(c['molecule'], c['target_eV']): c for c in ev['summary']['secondary_energy_cells']}
    for name in models:
        for target in (-0.025, 0.025):
            group = [byid[p['candidate_id']] for p in preds.values() if p['molecule'] == name and float(p['target_IP_eV']) == target]
            role = {g['role']: g for g in group}
            succ = [g for g in group if g['primary_success']]
            best = min(succ, key=lambda g: g['QM_deformation_kcal']) if succ else None
            sc = secondary_cells[(name, target)]
            def norm(g):
                return g['QM_deformation_kcal'] / g['actual_delta_IP_eV'] ** 2
            row = {'molecule': name, 'target_eV': target,
                   'ISR_actuator': role['ISR']['actuator'], 'gradient_actuator': role['GRADIENT']['actuator'],
                   'ISR_success': role['ISR']['primary_success'], 'gradient_success': role['GRADIENT']['primary_success'],
                   'ISR_QM_deformation_kcal': role['ISR']['QM_deformation_kcal'], 'gradient_QM_deformation_kcal': role['GRADIENT']['QM_deformation_kcal'],
                   'chemistry_QM_deformation_kcal': role['CHEMISTRY']['QM_deformation_kcal'], 'control_QM_deformation_kcal': role['CONTROL']['QM_deformation_kcal'],
                   'ISR_predicted_kcal': role['ISR']['predicted_deformation_kcal'], 'gradient_predicted_kcal': role['GRADIENT']['predicted_deformation_kcal'],
                   'paired_energy_comparison_eligible': bool(role['ISR']['primary_success'] and role['GRADIENT']['primary_success']),
                   'ISR_minus_gradient_kcal': sc['ISR_minus_gradient_energy_kcal'],
                   'ISR_over_gradient_ratio': (role['ISR']['QM_deformation_kcal'] / role['GRADIENT']['QM_deformation_kcal']) if sc['ISR_minus_gradient_energy_kcal'] is not None else None,
                   'resolution_threshold_kcal': sc['comparison_resolution_kcal'],
                   'ISR_E_over_dIP2_kcal_per_eV2': norm(role['ISR']), 'gradient_E_over_dIP2_kcal_per_eV2': norm(role['GRADIENT']),
                   'normalization_ordering_conflict': sc['ordering_conflict_after_attainment_normalization'],
                   'energy_ordering_resolved_frozen_rule': sc['energy_comparison_resolved'],
                   'energy_finding': ('ISR lower (resolved)' if sc['energy_comparison_resolved'] and sc['ISR_minus_gradient_energy_kcal'] < 0 else
                                      'gradient lower (resolved)' if sc['energy_comparison_resolved'] else
                                      'not comparable: gradient missed target' if not role['GRADIENT']['primary_success'] else 'unresolved'),
                   'successful_candidates_of_4': len(succ), 'oracle_complete': sc['oracle_complete'],
                   'best_verified_feasible_actuator': best['actuator'] if best else None,
                   'best_verified_feasible_energy_kcal': best['QM_deformation_kcal'] if best else None,
                   'ISR_regret_kcal': sc['ISR_regret_kcal'], 'gradient_regret_kcal': sc['gradient_regret_kcal'],
                   'ISR_relative_regret': (sc['ISR_regret_kcal'] / best['QM_deformation_kcal']) if sc['ISR_regret_kcal'] is not None else None,
                   'gradient_relative_regret': (sc['gradient_regret_kcal'] / best['QM_deformation_kcal']) if sc['gradient_regret_kcal'] is not None else None,
                   'chemistry_actuator': role['CHEMISTRY']['actuator'], 'chemistry_success': role['CHEMISTRY']['primary_success'],
                   'chemistry_target_error_eV': role['CHEMISTRY']['absolute_target_error_eV'],
                   'chemistry_regret_kcal': (role['CHEMISTRY']['QM_deformation_kcal'] - best['QM_deformation_kcal']) if role['CHEMISTRY']['primary_success'] and best else None,
                   'chemistry_alt_actuator': role[alt[name]]['actuator'], 'chemistry_alt_success': role[alt[name]]['primary_success'],
                   'regret_definition': 'E_selected - min E over target-attaining feasible candidates of the 4 evaluated; undefined when the selected state fails (frozen rule)'}
            energy_rows.append(row)
    write_csv(FIN / 'ENERGY_COMPARISON.csv', energy_rows)
    out['energy_cells'] = energy_rows

    # ------------------------------------------------ method summary (incl. chemistry and alt)
    methods = {}
    for m, v in ev['summary']['methods'].items():
        sel_ids = v['selected_candidate_ids']
        methods[m] = {'selected': [byid[c]['actuator'] + '(' + byid[c]['target_sign'] + ')' + '@' + byid[c]['molecule'] for c in sel_ids],
                      'successes_of_4': v['successful_selections'], 'per_molecule': v['per_molecule_success_count_of_two'],
                      'per_sign': v['per_sign_success_count_of_two'],
                      'mean_abs_error_meV': 1000 * float(np.mean([byid[c]['absolute_target_error_eV'] for c in sel_ids])),
                      'max_abs_error_meV': 1000 * float(np.max([byid[c]['absolute_target_error_eV'] for c in sel_ids])),
                      'deployment_replay_core_h': v['deployment_replay_core_h_excluding_derivatives_and_benchmark_replicas'],
                      'replay_core_h_per_success': v['replay_core_h_per_success']}
    out['methods'] = methods

    # ------------------------------------------------ candidate-set sensitivity
    sens = {'bond_only_frozen_secondary': ev['secondary_acrolein_bond_only']}
    bo = {}
    for name in models:
        for target in (-0.025, 0.025):
            ia = rank_check[name]['bond_only_ISR_choice']; gb = rank_check[name]['bond_only_gradient_choice']
            pick = lambda lab: next(r for r in rows if r['kind'] == 'candidate' and r['molecule'] == name and r['actuator'] == lab and r['requested_delta_IP_eV'] == target)
            bo[f'{name}_{target:+.3f}'] = {'ISR_choice': ia, 'gradient_choice': gb, 'ISR_success': pick(ia)['primary_success'], 'gradient_success': pick(gb)['primary_success']}
    sens['bond_only_universe_all_cells'] = bo
    sens['bond_only_ISR_successes'] = sum(v['ISR_success'] for v in bo.values())
    sens['bond_only_gradient_successes'] = sum(v['gradient_success'] for v in bo.values())
    sens['bond_only_D_S'] = (sens['bond_only_ISR_successes'] - sens['bond_only_gradient_successes']) / 4
    # EXPLORATORY: tolerance at which each outcome would change (frozen 0.002 eV is unchanged)
    cand = [r for r in rows if r['kind'] == 'candidate']
    tol_grid = [0.001, 0.0015, 0.002, 0.003, 0.004, 0.0043, 0.005, 0.0075, 0.01, 0.02]
    tol_rows = []
    for t in tol_grid:
        s_isr = sum(byid[c['ISR_unit']]['absolute_target_error_eV'] <= t for c in cells)
        s_gr = sum(byid[c['gradient_unit']]['absolute_target_error_eV'] <= t for c in cells)
        tol_rows.append({'tolerance_eV': t, 'frozen_primary_tolerance': t == TOL, 'ISR_successes_target_only': s_isr,
                         'gradient_successes_target_only': s_gr, 'D_S_target_only': (s_isr - s_gr) / 4,
                         'all_candidate_target_attainments_of_16': sum(r['absolute_target_error_eV'] <= t for r in cand)})
    write_csv(DATA / 'EXPLORATORY_TOLERANCE_SENSITIVITY.csv', tol_rows)
    sens['exploratory_tolerance_sensitivity'] = tol_rows
    sens['gradient_acrolein_errors_meV'] = [1000 * byid[c['gradient_unit']]['absolute_target_error_eV'] for c in cells if c['molecule'] == 'acrolein']
    sens['ISR_max_error_meV'] = 1000 * max(byid[c['ISR_unit']]['absolute_target_error_eV'] for c in cells)
    sens['reference_recentering_exploratory'] = {
        name: {'fresh_minus_archived_IP_eV': ref_fresh[name] - models[name]['reference_IP_eV']} for name in models}
    sens['reference_recentering_changes_any_outcome'] = any(
        (abs(r['signed_error_vs_fresh_reference_eV_EXPLORATORY']) <= TOL) != (r['absolute_target_error_eV'] <= TOL) for r in cand)
    out['candidate_set_sensitivity'] = sens

    # ------------------------------------------------ target sign
    sign = {}
    for s, t in (('-', -0.025), ('+', 0.025)):
        cs = [r for r in cand if r['requested_delta_IP_eV'] == t]
        sign[s] = {'candidate_successes_of_8': sum(bool(r['primary_success']) for r in cs),
                   'ISR': sum(c['ISR_success'] for c in cells if c['target_eV'] == t),
                   'gradient': sum(c['gradient_success'] for c in cells if c['target_eV'] == t),
                   'mean_signed_error_meV': 1000 * float(np.mean([r['signed_target_error_eV'] for r in cs])),
                   'mean_abs_error_meV': 1000 * float(np.mean([r['absolute_target_error_eV'] for r in cs]))}
    out['target_sign'] = sign

    # ------------------------------------------------ mechanism (EXPLORATORY): odd/even decomposition
    mech = []
    for name in models:
        for role in ('ISR', 'GRADIENT', 'CHEMISTRY', 'CONTROL'):
            pm = next(r for r in cand if r['molecule'] == name and r['role'] == role and r['requested_delta_IP_eV'] < 0)
            pp = next(r for r in cand if r['molecule'] == name and r['role'] == role and r['requested_delta_IP_eV'] > 0)
            odd = (pp['actual_delta_IP_eV'] - pm['actual_delta_IP_eV']) / 2
            even = (pp['actual_delta_IP_eV'] + pm['actual_delta_IP_eV']) / 2
            lin_odd = (pp['linear_model_JTq_at_actual_geometry_eV_EXPLORATORY'] - pm['linear_model_JTq_at_actual_geometry_eV_EXPLORATORY']) / 2
            lin_even = (pp['linear_model_JTq_at_actual_geometry_eV_EXPLORATORY'] + pm['linear_model_JTq_at_actual_geometry_eV_EXPLORATORY']) / 2
            # straight-line (R0 -> endpoint) quadratic from the half-point property calculation
            beta = {}
            for tag, r in (('m', pm), ('p', pp)):
                beta[tag] = 2 * (r['actual_delta_IP_eV'] - 2 * r['half_point_delta_IP_eV'])
            mech.append({'molecule': name, 'role': role, 'actuator': pm['actuator'], 'coordinate_class': pm['coordinate_class'],
                         'retention': pm['retention'], 'gradient_score': pm['gradient_score'],
                         'ISR_rank': pm['ISR_rank'], 'gradient_rank': pm['gradient_rank'],
                         'relaxed_force_constant_Eh_per_bohr2': float(preds[pm['unit_id']]['relaxed_force_constant_Eh_per_bohr2']),
                         'relaxed_IP_slope_eV_per_A': float(preds[pm['unit_id']]['relaxed_IP_slope_eV_per_A']),
                         'direct_IP_slope_eV_per_A': float(preds[pm['unit_id']]['direct_IP_slope_eV_per_A']),
                         '|clamp_change|_A': abs(pm['clamp_change_A']),
                         'predicted_deformation_kcal': pm['predicted_deformation_kcal'],
                         'mean_QM_deformation_kcal': (pm['QM_deformation_kcal'] + pp['QM_deformation_kcal']) / 2,
                         'mass_weighted_amplitude_norm': (pm['mass_weighted_amplitude_norm_EXPLORATORY'] + pp['mass_weighted_amplitude_norm_EXPLORATORY']) / 2,
                         'max_aligned_atom_displacement_A': max(pm['max_aligned_atom_displacement_A'], pp['max_aligned_atom_displacement_A']),
                         'dIP_minus_eV': pm['actual_delta_IP_eV'], 'dIP_plus_eV': pp['actual_delta_IP_eV'],
                         'odd_part_eV': odd, 'odd_part_minus_0.025_eV': odd - 0.025, 'even_part_eV': even,
                         'linear_model_odd_part_eV': lin_odd, 'linear_model_even_part_eV': lin_even,
                         'even_part_minus_linear_even_eV': even - lin_even,
                         'straight_line_quadratic_beta_minus_eV': beta['m'], 'straight_line_quadratic_beta_plus_eV': beta['p'],
                         'signed_error_minus_eV': pm['signed_target_error_eV'], 'signed_error_plus_eV': pp['signed_target_error_eV'],
                         'success_minus': pm['primary_success'], 'success_plus': pp['primary_success'],
                         'electronic_residual_minus_eV': pm['electronic_residual_dIP_minus_JTq_eV_EXPLORATORY'],
                         'electronic_residual_plus_eV': pp['electronic_residual_dIP_minus_JTq_eV_EXPLORATORY'],
                         'structural_delivery_minus_eV': pm['structural_delivery_JTq_minus_target_eV_EXPLORATORY'],
                         'structural_delivery_plus_eV': pp['structural_delivery_JTq_minus_target_eV_EXPLORATORY']})
    write_csv(DATA / 'EXPLORATORY_MECHANISM_DECOMPOSITION.csv', mech)
    assoc = {}
    for key in ('predicted_deformation_kcal', 'mass_weighted_amplitude_norm', 'max_aligned_atom_displacement_A', '|clamp_change|_A', 'retention', 'gradient_score', 'relaxed_force_constant_Eh_per_bohr2'):
        for scope in ('acrolein', 'vinylacetylene', 'both'):
            sub = [m for m in mech if scope == 'both' or m['molecule'] == scope]
            assoc[f'{key}|{scope}'] = spearman([m[key] for m in sub], [abs(m['even_part_eV']) for m in sub])
    out['mechanism_spearman_vs_abs_even_part_EXPLORATORY'] = assoc
    out['mechanism'] = mech

    # ------------------------------------------------ replicas
    reps = []
    for spec in study['units']:
        if spec['kind'] != 'replica':
            continue
        r, o = recs[spec['unit_id']], recs[spec['candidate_id']]
        rg, og = np.array(r['points']['endpoint']['geometry_A']), np.array(o['points']['endpoint']['geometry_A'])
        d = kabsch(og, rg)
        tr_r = json.loads((P3 / 'runs' / spec['unit_id'] / 'optimization_scf_points.json').read_text())
        tr_o = json.loads((P3 / 'runs' / spec['candidate_id'] / 'optimization_scf_points.json').read_text())
        n = min(len(tr_r), len(tr_o))
        step_dE = max(abs(tr_r[k]['energy_Eh'] - tr_o[k]['energy_Eh']) for k in range(n))
        step_dx = max(float(np.abs(np.array(tr_r[k]['geometry_A']) - np.array(tr_o[k]['geometry_A'])).max()) for k in range(n))
        rr, oo = byid[spec['unit_id']], byid[spec['candidate_id']]
        reps.append({'replica': spec['unit_id'], 'primary': spec['candidate_id'], 'selector': oo['selected_by'],
                     'actuator': oo['actuator'], 'primary_outcome': oo['frozen_evaluator_outcome'], 'replica_outcome': rr['frozen_evaluator_outcome'],
                     'IP_difference_eV': rr['endpoint_IP_eV'] - oo['endpoint_IP_eV'],
                     'IP_difference_over_tolerance_0.002': abs(rr['endpoint_IP_eV'] - oo['endpoint_IP_eV']) / TOL,
                     'energy_difference_kcal': rr['QM_deformation_kcal'] - oo['QM_deformation_kcal'],
                     'aligned_RMSD_A': float(np.sqrt(np.mean(np.sum(d ** 2, axis=1)))),
                     'unaligned_max_atom_difference_A': float(np.abs(rg - og).max()),
                     'signed_error_primary_eV': oo['signed_target_error_eV'], 'signed_error_replica_eV': rr['signed_target_error_eV'],
                     'optimizer_steps_primary': oo['optimizer_steps'], 'optimizer_steps_replica': rr['optimizer_steps'],
                     'optimizer_initial_guess_primary': oo['optimizer_initial_guess'], 'optimizer_initial_guess_replica': rr['optimizer_initial_guess'],
                     'max_per_step_energy_difference_Eh': step_dE, 'max_per_step_geometry_difference_A': step_dx,
                     'frozen_limits': 'IP<=2e-4 eV; E<=0.005 kcal/mol; RMSD<=0.002 A',
                     'frozen_QC_pass': next(q['pass'] for q in ev['summary']['replica_QC'] if q['unit_id'] == spec['unit_id']),
                     'frozen_interpretation': next(q['interpretation'] for q in ev['summary']['replica_QC'] if q['unit_id'] == spec['unit_id'])})
    write_csv(DATA / 'REPLICA_COMPARISON.csv', reps)
    out['replicas'] = reps
    refs = []
    for name in models:
        i = ind['REF_' + name]
        refs.append({'molecule': name, 'archived_neutral_Eh': models[name]['reference_neutral_Eh'], 'fresh_neutral_Eh': i['endpoint_neutral_E_Eh'],
                     'neutral_difference_Eh': i['neutral_minus_archived_Eh'], 'archived_cation_Eh': models[name]['reference_cation_Eh'],
                     'fresh_cation_Eh': i['endpoint_cation_E_Eh'], 'cation_difference_Eh': i['cation_minus_archived_Eh'],
                     'archived_IP_eV': models[name]['reference_IP_eV'], 'fresh_IP_eV': i['endpoint_IP_eV'], 'IP_difference_eV': i['IP_minus_archived_eV'],
                     'cation_state_gap_eV': i['cation_state_gap_eV'], 'archived_cation_state_gap_eV': models[name]['reference_cation_state_gap_eV'],
                     'neutral_guess_repeat_difference_Eh': i['neutral_repeat_energy_difference_Eh'],
                     'cation_same_root_difference_Eh': i['cation_same_root_energy_difference_Eh'],
                     'chosen_cation_start': audu['REF_' + name]['reference_chosen_cation_start'],
                     'state_search': audu['REF_' + name]['reference_state_search'],
                     'frozen_outcome': evu['REF_' + name]['outcome'],
                     'tolerances': 'neutral 1e-6 Eh; IP 2e-4 eV; gap >= 0.25 eV; repeat 1e-6 Eh'})
    write_csv(DATA / 'REFERENCE_CHECKS.csv', refs)
    out['references'] = refs

    # ------------------------------------------------ cost
    ledger = [json.loads(l) for l in (ROOT / 'stage28/phaseB/run/ledger.jsonl').open()]
    hist = {}
    for name in models:
        ent = {r['unit']: r for r in ledger if r['unit'] in (f'setup_{name}_R0opt', f'setup_{name}_R0state', f'setup_{name}_stencil')}
        hist[name] = {k.replace(f'setup_{name}_', ''): {'alloc_core_h': v['alloc_core_h'], 'cpu_core_h': v['cpu_core_h'], 'n_scf': v['n_scf'], 'threads': v['threads']} for k, v in ent.items()}
    cost = {'stage32_validation_total_alloc_core_h': audit['total_allocated_core_h'],
            'stage32_validation_total_cpu_core_h': audit['total_process_cpu_core_h'],
            'stage32_wall_h': audit['total_wall_h'], 'stage32_SCF_events': audit['total_scf_events'],
            'by_kind_alloc_core_h': {k: sum(r['allocated_core_h'] for r in rows if r['kind'] == k) for k in ('reference', 'candidate', 'replica')},
            'by_molecule_alloc_core_h': {n: sum(r['allocated_core_h'] for r in rows if r['molecule'] == n) for n in models},
            'planned_central_core_h': sum(u['central_core_h'] for u in study['units']),
            'planned_conservative_core_h': sum(u['reservation_core_h'] for u in study['units']) / 2.5 * 2.5,
            'historical_stage28_derivative_inputs': hist,
            'historical_hessian_stencil_alloc_core_h_total': sum(hist[n]['stencil']['alloc_core_h'] for n in models),
            'historical_R0_and_gradient_alloc_core_h_total': sum(hist[n]['R0opt']['alloc_core_h'] + hist[n]['R0state']['alloc_core_h'] for n in models),
            'methods': {m: {'replay_core_h': v['deployment_replay_core_h'], 'per_success': v['replay_core_h_per_success']} for m, v in methods.items()}}
    for m in ('ISR', 'GRADIENT'):
        sel_ids = ev['summary']['methods'][m]['selected_candidate_ids']
        cost['methods'][m]['selected_candidate_units_core_h'] = sum(byid[c]['allocated_core_h'] for c in sel_ids)
    # end-to-end accounting scenarios (book-keeping only; not a measured cold-start benchmark)
    deriv = cost['historical_R0_and_gradient_alloc_core_h_total']
    hess = cost['historical_hessian_stencil_alloc_core_h_total']
    cost['accounting_scenarios'] = {
        'ISR_as_run_incl_historical_R0_gradient_Hessian_refs_and_4_selected_units': deriv + hess + cost['methods']['ISR']['replay_core_h'],
        'gradient_as_run_incl_same_inputs_because_delivery_used_Hessian_calibration': deriv + hess + cost['methods']['GRADIENT']['replay_core_h'],
        'gradient_selection_information_only_excluding_Hessian_NOT_A_TESTED_PIPELINE': deriv + cost['methods']['GRADIENT']['replay_core_h'],
        'note': 'Gradient-only selection needs no Hessian, but every delivered clamp setting in this experiment used the common H/g calibration. A Hessian-free delivery pipeline was not tested, so no end-to-end cost advantage for either method is measured.'}
    cost['per_unit_alloc_core_h_candidate_range'] = [min(r['allocated_core_h'] for r in cand), max(r['allocated_core_h'] for r in cand)]
    cost['cpu_over_alloc_ratio'] = audit['total_process_cpu_core_h'] / audit['total_allocated_core_h']
    out['cost'] = cost
    write_csv(DATA / 'COST_LEDGER.csv', [{'unit_id': r['unit_id'], 'kind': r['kind'], 'molecule': r['molecule'], 'actuator': r.get('actuator', ''),
                                          'selected_by': r.get('selected_by', ''), 'wall_s': r['wall_s'], 'allocated_core_h': r['allocated_core_h'],
                                          'process_cpu_core_h': r['process_cpu_core_h'], 'n_scf_events': r['n_scf_events'],
                                          'optimizer_steps': r.get('optimizer_steps', '')} for r in rows])
    (DATA / 'ANALYSIS_SUMMARY.json').write_text(json.dumps(out, indent=2, default=float) + '\n')
    print(json.dumps({k: out[k] for k in ('frozen_rankings', 'primary', 'methods', 'target_sign')}, indent=1, default=float))
    print(json.dumps(out['candidate_set_sensitivity'], indent=1, default=float)[:4000])


if __name__ == '__main__':
    main()
