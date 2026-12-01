"""EXPLORATORY retrospective survey: do compliance-preferred actuators carry smaller
predicted second-order property response than gradient-preferred actuators?

Uses only archived Stage-13/14/15 radical data (QM finite-difference Hessian, analytic
omega gradient, two-scale finite-difference omega Hessian W in normal-mode space).
No QM is run. The property is the radical electrophilicity omega (eV), not IP, and
the second-order term is the quadratic-surrogate prediction 1/2 q^T W q along the
harmonic clamp path q_b, not an independent QM endpoint.

Outputs: data/W_SURVEY_CANDIDATES.csv, data/W_SURVEY_SELECTIONS.csv, data/W_SURVEY_SUMMARY.json
"""
import csv
import json
import re
from itertools import combinations
from pathlib import Path

import numpy as np

P4 = Path(__file__).resolve().parents[1]
ROOT = P4.parents[1]
DATA = P4 / 'data'
EV, KCAL = 27.211386245988, 627.509474
E_REF_KCAL = 0.1               # per-radical target d chosen so the full-response optimum costs 0.1 kcal/mol
MAX_DISP_A = 0.15              # frozen Stage-32 locality guard applied to the predicted displacement
TIE_REL = 1e-6                 # symmetry-equivalent candidates (equal scores) are ties, not disagreements
RADII = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'B': 0.84, 'Si': 1.11, 'Br': 1.20}
NOMINAL = {'H': 1, 'B': 11, 'C': 12, 'N': 14, 'O': 16, 'F': 19, 'Si': 28, 'P': 31, 'S': 32, 'Cl': 35, 'Br': 79}


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1]) if len(x) > 2 else None


def wilson_distance(x, i, j):
    e = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j])
    r = np.zeros(x.size); r[3 * i:3 * i + 3] = e; r[3 * j:3 * j + 3] = -e
    return r


def wilson_angle(x, i, j, k):
    u, v = x[i] - x[j], x[k] - x[j]
    lu, lv = np.linalg.norm(u), np.linalg.norm(v)
    c = u @ v / lu / lv; s = np.sqrt(max(1 - c * c, 1e-30))
    du = (c * u / lu - v / lv) / (lu * s); dv = (c * v / lv - u / lu) / (lv * s)
    r = np.zeros(x.size); r[3 * i:3 * i + 3] = du; r[3 * k:3 * k + 3] = dv; r[3 * j:3 * j + 3] = -(du + dv)
    return r, np.degrees(np.arccos(np.clip(c, -1, 1)))


def load(radical_dir):
    s = radical_dir / 'response_006' / 'stage1'
    N = np.load(s / 'normal_modes.npy'); K = np.load(s / 'K_modes.npy'); J = np.load(s / 'b_omega_modes.npy')
    W = np.load(radical_dir / 'W_omega_modes.npy')
    txt = (radical_dir / 'response_006' / 'stage0' / 'R0_clean_response.out').read_text(errors='replace')
    at = re.findall(r'^\[INPUT\]\s+\d+\s+([A-Z][a-z]?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+AA\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+Bohr', txt, flags=re.M)
    nat = N.shape[0] // 3
    at = at[:nat]
    sym = [a[0] for a in at]
    xb = np.array([[float(v) for v in a[4:7]] for a in at])
    m = np.array([NOMINAL[x] for x in sym], float)
    gram = float(np.abs(N.T @ (np.repeat(m, 3)[:, None] * N) - np.eye(N.shape[1])).max())
    return sym, xb, N, K, J, W, gram


def candidates(sym, xb):
    n = len(sym)
    ang = xb * 0.52917721092
    bonded = {(i, j) for i, j in combinations(range(n), 2) if np.linalg.norm(ang[i] - ang[j]) <= 1.25 * (RADII[sym[i]] + RADII[sym[j]])}
    out = []
    for i, j in sorted(bonded):
        heavy = sym[i] != 'H' and sym[j] != 'H'
        out.append({'name': f'bond({sym[i]}{i+1},{sym[j]}{j+1})', 'row': wilson_distance(xb, i, j), 'class': 'bond', 'heavy': heavy})
    for c in range(n):
        nb = [a for a in range(n) if tuple(sorted((a, c))) in bonded]
        for a, b in combinations(nb, 2):
            row, deg = wilson_angle(xb, a, c, b)
            if deg > 175:
                continue                 # near-linear angles are ill-defined scalar clamps
            heavy = all(sym[k] != 'H' for k in (a, c, b))
            out.append({'name': f'angle({sym[a]}{a+1},{sym[c]}{c+1},{sym[b]}{b+1})', 'row': row, 'class': 'angle', 'heavy': heavy})
    for i, j in combinations(range(n), 2):
        if (i, j) not in bonded and sym[i] != 'H' and sym[j] != 'H':
            out.append({'name': f'nonbonded({sym[i]}{i+1},{sym[j]}{j+1})', 'row': wilson_distance(xb, i, j), 'class': 'nonbonded', 'heavy': True})
    return out


UNIVERSES = {'A_all_atom_bonded': lambda c: c['class'] in ('bond', 'angle'),
             'A_heavy_bonded': lambda c: c['class'] in ('bond', 'angle') and c['heavy'],
             'B_all_atom_bonded_plus_nonbonded_heavy': lambda c: True}


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    meta13 = {r['radical']: r for r in csv.DictReader((ROOT / 'stage13/local_response_summary.csv').open())}
    dirs = sorted([p.parent for p in ROOT.glob('stage1[3-5]/radicals/*/W_omega_modes.npy')])
    cand_rows, sel_rows, excluded = [], [], []
    for d in dirs:
        name = d.name
        stage = d.parts[-3]
        flag = 'n/a'
        if stage == 'stage13':
            r = meta13.get(name, {})
            flag = f"valid={r.get('valid')};W_stability={r.get('W_stability')}"
            if r.get('valid') != 'True':
                excluded.append({'radical': name, 'reason': 'stage13 valid flag not True'}); continue
        else:
            g = json.loads((d / 'W_guard.json').read_text())
            flag = f"W_accepted={g.get('W_accepted')};W_stability={g.get('W_stability')}"
            if g.get('W_accepted') is not True:
                excluded.append({'radical': name, 'reason': 'W not accepted'}); continue
        sym, xb, N, K, J, W, gram = load(d)
        if gram > 1e-8 or np.any(K <= 0):
            excluded.append({'radical': name, 'reason': f'mode metric gram={gram} or nonpositive K'}); continue
        Minv = np.linalg.inv(N.T @ N)
        Ki = 1 / K
        KeV = K * EV
        chi = J @ (Ki * J)
        D = float(np.sqrt(2 * chi * E_REF_KCAL / KCAL))
        cands = candidates(sym, xb)
        for c in cands:
            b = N.T @ c['row']
            C, v = b @ (Ki * b), J @ (Ki * b)
            if abs(v) < 1e-14 or C <= 0:
                c['valid'] = False; continue
            q = D * Ki * b / v
            E = 0.5 * q @ (KeV * q)                       # eV
            t2 = 0.5 * q @ W @ q                          # eV, second-order surrogate term at d = 25 meV
            maxdisp = float(np.linalg.norm((N @ q).reshape(-1, 3), axis=1).max() * 0.52917721092)
            c.update({'valid': maxdisp <= MAX_DISP_A, 'max_disp_A': maxdisp, 'target_eV': D, 'retention': v * v / (C * chi), 'gradient_score': (J @ Minv @ b) ** 2 / (b @ Minv @ b),
                      'E_eV': E, 't2_eV': t2, 'rho': t2 / E, 'rel_nonlinearity': t2 / D})
            cand_rows.append({'radical': name, 'stage': stage, 'quality_flag': flag, 'n_atoms': len(sym), 'candidate': c['name'], 'class': c['class'],
                              'heavy_only': c['heavy'], 'retention': c['retention'], 'gradient_score': c['gradient_score'],
                              'harmonic_E_meV': 1000 * E, 'second_order_term_meV': 1000 * t2,
                              'rho_curvature_over_strain': t2 / E, 'target_eV': D, 'predicted_max_disp_A': maxdisp, 'passes_0.15A_guard': maxdisp <= MAX_DISP_A})
        for uname, rule in UNIVERSES.items():
            pool = [c for c in cands if c.get('valid') and rule(c)]
            if len(pool) < 2:
                continue
            a = max(pool, key=lambda c: c['retention']); g = max(pool, key=lambda c: c['gradient_score'])
            tie = abs(g['retention'] - a['retention']) <= TIE_REL * a['retention']
            if tie:
                g = a
            lowE = min(pool, key=lambda c: c['E_eV']); lowT = min(pool, key=lambda c: abs(c['t2_eV']))
            sel_rows.append({'radical': name, 'stage': stage, 'quality_flag': flag, 'universe': uname, 'n_candidates': len(pool),
                             'target_eV': D, 'ISR_choice': a['name'], 'gradient_choice': g['name'], 'disagree': a['name'] != g['name'], 'symmetry_tie': tie,
                             'ISR_E_meV': 1000 * a['E_eV'], 'gradient_E_meV': 1000 * g['E_eV'],
                             'ISR_t2_meV': 1000 * a['t2_eV'], 'gradient_t2_meV': 1000 * g['t2_eV'],
                             'ISR_rho': a['rho'], 'gradient_rho': g['rho'],
                             'ISR_abs_t2_smaller': abs(a['t2_eV']) < abs(g['t2_eV']),
                             'ISR_within_8pct_band_quadratic': abs(a['t2_eV']) <= 0.08 * D, 'gradient_within_8pct_band_quadratic': abs(g['t2_eV']) <= 0.08 * D, 'ISR_rel_nonlinearity': a['t2_eV'] / D, 'gradient_rel_nonlinearity': g['t2_eV'] / D,
                             'ISR_is_min_abs_t2_candidate': a['name'] == lowT['name'], 'ISR_is_min_E_candidate': a['name'] == lowE['name'],
                             'spearman_abs_t2_vs_E_all_candidates': spearman([c['E_eV'] for c in pool], [abs(c['t2_eV']) for c in pool]),
                             'spearman_abs_t2_vs_retention_all_candidates': spearman([c['retention'] for c in pool], [abs(c['t2_eV']) for c in pool]),
                             'spearman_abs_t2_vs_gradient_score_all_candidates': spearman([c['gradient_score'] for c in pool], [abs(c['t2_eV']) for c in pool]),
                             'variance_share_logE_in_log_abs_t2': None})
            comp = [c for c in pool if c['E_eV'] <= 2 * lowE['E_eV']]      # decision-relevant (retention >= max/2)
            lowTc = min(comp, key=lambda c: abs(c['t2_eV']))
            sel_rows[-1].update({'n_competitive': len(comp), 'ISR_is_min_abs_t2_in_competitive': a['name'] == lowTc['name'],
                                 'spearman_abs_t2_vs_E_competitive': spearman([c['E_eV'] for c in comp], [abs(c['t2_eV']) for c in comp]) if len(comp) > 2 else None,
                                 'competitive_E_range_ratio': max(c['E_eV'] for c in comp) / lowE['E_eV'],
                                 'competitive_abs_rho_range_ratio': max(abs(c['rho']) for c in comp) / max(min(abs(c['rho']) for c in comp), 1e-30),
                                 'W_stable_flag': 'STABLE' in flag and 'MARGINAL' not in flag,
                                 'spearman_abs_rho_vs_retention_all_feasible': spearman([c['retention'] for c in pool], [abs(c['rho']) for c in pool]),
                                 'n_distinct_retention': len({round(c['retention'], 9) for c in pool})})
            # decomposition log|t2| = log|rho| + log E : share of across-candidate variance carried by log E
            lt = np.log([abs(c['t2_eV']) for c in pool]); le = np.log([c['E_eV'] for c in pool])
            sel_rows[-1]['variance_share_logE_in_log_abs_t2'] = float(np.cov(lt, le)[0, 1] / np.var(lt, ddof=1)) if np.var(lt) > 0 else None
    for fname, rows in (('W_SURVEY_CANDIDATES.csv', cand_rows), ('W_SURVEY_SELECTIONS.csv', sel_rows)):
        with (DATA / fname).open('w', newline='') as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    summary = {'status': 'EXPLORATORY_RETROSPECTIVE_MODEL_LEVEL', 'property': 'omega (eV), open-shell radicals', 'target_rule': 'd = sqrt(2 chi E_ref), E_ref = 0.1 kcal/mol full-response strain; band = 8% of d; candidates must pass 0.15 A predicted max displacement',
               'radicals_included': sorted({r['radical'] for r in sel_rows}), 'excluded': excluded}
    for uname in UNIVERSES:
        rows = [r for r in sel_rows if r['universe'] == uname]
        dis = [r for r in rows if r['disagree']]
        def med(x):
            x = [v for v in x if v is not None]
            return float(np.median(x)) if x else None
        summary[uname] = {'radicals': len(rows), 'disagreements': len(dis),
                          'ISR_abs_t2_smaller_in_disagreements': sum(r['ISR_abs_t2_smaller'] for r in dis),
                          'median_ratio_abs_t2_gradient_over_ISR_in_disagreements': med([abs(r['gradient_t2_meV']) / abs(r['ISR_t2_meV']) for r in dis if r['ISR_t2_meV']]),
                          'ISR_lower_E_in_disagreements': sum(r['ISR_E_meV'] < r['gradient_E_meV'] for r in dis),
                          'ISR_in_band_gradient_out_of_band': sum(r['ISR_within_8pct_band_quadratic'] and not r['gradient_within_8pct_band_quadratic'] for r in dis),
                          'gradient_in_band_ISR_out_of_band': sum(r['gradient_within_8pct_band_quadratic'] and not r['ISR_within_8pct_band_quadratic'] for r in dis),
                          'both_in_band': sum(r['gradient_within_8pct_band_quadratic'] and r['ISR_within_8pct_band_quadratic'] for r in dis),
                          'neither_in_band': sum((not r['gradient_within_8pct_band_quadratic']) and (not r['ISR_within_8pct_band_quadratic']) for r in dis),
                          'median_spearman_abs_t2_vs_E': med([r['spearman_abs_t2_vs_E_all_candidates'] for r in rows]),
                          'median_spearman_abs_t2_vs_retention': med([r['spearman_abs_t2_vs_retention_all_candidates'] for r in rows]),
                          'median_spearman_abs_t2_vs_gradient_score': med([r['spearman_abs_t2_vs_gradient_score_all_candidates'] for r in rows]),
                          'median_variance_share_logE': med([r['variance_share_logE_in_log_abs_t2'] for r in rows]),
                          'ISR_is_min_abs_t2_candidate': sum(r['ISR_is_min_abs_t2_candidate'] for r in rows),
                          'ISR_is_min_abs_t2_in_competitive_set': sum(r['ISR_is_min_abs_t2_in_competitive'] for r in rows),
                          'radicals_with_competitive_set_size_ge2': sum(r['n_competitive'] >= 2 for r in rows),
                          'median_competitive_E_range_ratio': med([r['competitive_E_range_ratio'] for r in rows if r['n_competitive'] >= 2]),
                          'median_competitive_abs_rho_range_ratio': med([r['competitive_abs_rho_range_ratio'] for r in rows if r['n_competitive'] >= 2]),
                          'median_spearman_abs_rho_vs_retention': med([r['spearman_abs_rho_vs_retention_all_feasible'] for r in rows if r['n_distinct_retention'] >= 3]),
                          'n_radicals_with_3plus_distinct_candidates': sum(r['n_distinct_retention'] >= 3 for r in rows),
                          'n_negative_spearman_abs_rho_vs_retention': sum((r['spearman_abs_rho_vs_retention_all_feasible'] or 0) < 0 for r in rows if r['n_distinct_retention'] >= 3),
                          'W_STABLE_only': {'radicals': sum(r['W_stable_flag'] for r in rows), 'disagreements': sum(r['W_stable_flag'] and r['disagree'] for r in rows),
                                            'ISR_abs_t2_smaller_in_disagreements': sum(r['W_stable_flag'] and r['disagree'] and r['ISR_abs_t2_smaller'] for r in rows),
                                            'ISR_is_min_abs_t2_in_competitive_set': sum(r['W_stable_flag'] and r['ISR_is_min_abs_t2_in_competitive'] for r in rows)}}
    (DATA / 'W_SURVEY_SUMMARY.json').write_text(json.dumps(summary, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o)) + '\n')
    print(json.dumps(summary, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o)))


if __name__ == '__main__':
    main()
