"""Phase IV: independent reconstruction of the Stage-32 acrolein / vinylacetylene responses.

Read-only post-processing of archived arrays and completed Phase-III records.
No SCF, no gradient, no Hessian, no optimization. PySCF is imported only to build
AO overlap integrals and AO labels (one-electron integrals) for orbital-character
and Mulliken-population analysis of STORED orbitals/densities.

Outputs (phase4_mechanism_generalization/):
  ACROLEIN_RESPONSE_DATA.csv, VINYLACETYLENE_RESPONSE_DATA.csv   one row per candidate unit
  data/MODE_COMPOSITION.csv, data/INTERNAL_COORDINATE_CHANGES.csv,
  data/ORBITAL_CHARACTER.csv, data/MODEL_ONLY_CANDIDATES.csv, data/RECONSTRUCTION_CHECKS.json
"""
import csv
import json
from pathlib import Path

import numpy as np

P4 = Path(__file__).resolve().parents[1]
S32 = P4.parent
P2, P3 = S32 / 'phase2', S32 / 'phase3'
ROOT = S32.parent
DATA = P4 / 'data'
EV, KCAL, BOHR = 27.211386245988, 627.509474, 0.52917721092
EV_PER_KCAL = EV / KCAL
LAB = {('acrolein', (0, 2)): 'C1···C3', ('acrolein', (1, 2)): 'C2–C3', ('acrolein', (2, 3)): 'C3=O4', ('acrolein', (0, 3)): 'C1···O4',
       ('vinylacetylene', (0, 1)): 'C1=C2', ('vinylacetylene', (1, 2)): 'C2–C3', ('vinylacetylene', (2, 3)): 'C3≡C4', ('vinylacetylene', (0, 2)): 'C1···C3'}


def kabsch_mass(r0, x, m):
    a = r0 - np.average(r0, axis=0, weights=m)
    b = x - np.average(x, axis=0, weights=m)
    u, _, vt = np.linalg.svd(b.T @ (m[:, None] * a))
    d = np.eye(3); d[-1, -1] = np.sign(np.linalg.det(u @ vt))
    return b @ (u @ d @ vt) - a


def wilson_distance(x, i, j):
    e = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j])
    row = np.zeros(x.size); row[3 * i:3 * i + 3] = e; row[3 * j:3 * j + 3] = -e
    return row


def wilson_angle(x, i, j, k):
    """Analytic gradient of angle i-j-k (radians) w.r.t. Cartesian coordinates (per length unit of x)."""
    u, v = x[i] - x[j], x[k] - x[j]
    lu, lv = np.linalg.norm(u), np.linalg.norm(v)
    cos = u @ v / lu / lv
    sin = np.sqrt(max(1 - cos ** 2, 1e-30))
    du = (cos * u / lu - v / lv) / (lu * sin)
    dv = (cos * v / lv - u / lu) / (lv * sin)
    row = np.zeros(x.size)
    row[3 * i:3 * i + 3] = du; row[3 * k:3 * k + 3] = dv; row[3 * j:3 * j + 3] = -(du + dv)
    return row


def angle(x, i, j, k):
    u, v = x[i] - x[j], x[k] - x[j]
    return np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))


def dihedral(x, i, j, k, l):
    b0, b1, b2 = x[i] - x[j], x[k] - x[j], x[l] - x[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n; w = b2 - (b2 @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


class Model:
    def __init__(self, name, study):
        self.name = name
        self.frozen = study['models'][name]
        with np.load(ROOT / self.frozen['source']) as z:
            self.z = {k: np.array(z[k]) for k in z.files}
        with np.load(ROOT / Path(self.frozen['source']).parent / 'r0_ref.npz') as z:
            self.ref = {k: np.array(z[k]) for k in z.files}
        self.r0 = np.array(self.frozen['geometry_A'])
        self.r0b = self.r0 / BOHR
        self.N, self.K, self.J = self.z['N'], self.z['K'], self.z['J_ip']
        self.m = self.z['masses'].ravel(); self.mv = np.repeat(self.m, 3)
        self.Minv = np.linalg.inv(self.N.T @ self.N)
        self.sym = self.frozen['symbols']

    def b_row(self, cart_row_per_bohr):
        return self.N.T @ cart_row_per_bohr

    def scores(self, b, d):
        Ki = 1 / self.K
        C, v, chi = b @ (Ki * b), self.J @ (Ki * b), self.J @ (Ki * self.J)
        q = d * Ki * b / v
        return {'retention': v ** 2 / (C * chi), 'gradient_score': (self.J @ self.Minv @ b) ** 2 / (b @ self.Minv @ b),
                'clamp_change': d * C / v, 'q': q, 'E_harm_kcal': 0.5 * q @ (self.K * q) * KCAL,
                'relaxed_force_constant_Eh_per_unit2': 1 / C, 'relaxed_IP_slope_eV_per_unit': v / C}

    def project(self, geometry_A):
        dx = (kabsch_mass(self.r0, np.asarray(geometry_A), self.m) / BOHR).reshape(-1)
        q = self.N.T @ (self.mv * dx)
        return dx, q

    def harm_kcal(self, q):
        return 0.5 * q @ (self.K * q) * KCAL

    def kcos(self, a, b):
        return float(a @ (self.K * b) / np.sqrt(a @ (self.K * a) * (b @ (self.K * b))))


def orbital_analysis(model, npz_n, npz_c, geometry):
    """HOMO character and cation spin-density Mulliken populations from stored orbitals."""
    from pyscf import gto
    mol = gto.M(atom=[(s, tuple(map(float, x))) for s, x in zip(model.sym, geometry)], basis='aug-cc-pvdz',
                unit='Angstrom', charge=0, spin=0, verbose=0)
    S = mol.intor('int1e_ovlp')
    labels = mol.ao_labels(fmt=False)
    # molecular plane normal from geometry (planar molecules)
    c = geometry - geometry.mean(0); normal = np.linalg.svd(c)[2][-1]
    with np.load(npz_n) as z:
        C, occ, eps = z['C'], z['occ'], z['eps']
    homo = int(np.where(occ > 0)[0][-1])
    # pi character: weight of p functions projected on the plane normal
    pidx = [i for i, l in enumerate(labels) if l[2].endswith('p')]
    comp = {'x': 0, 'y': 1, 'z': 2}
    proj = np.zeros(len(labels))
    for i in pidx:
        proj[i] = normal[comp[labels[i][3][-1]]] ** 2 if labels[i][3] and labels[i][3][-1] in comp else 0
    def character(k):
        ck = C[:, k]
        pop = ck * (S @ ck)
        return float(np.sum(pop * proj) / np.sum(pop)), {a: float(sum(pop[i] for i, l in enumerate(labels) if l[0] == a)) for a in range(mol.natm)}
    pi_h, atom_h = character(homo)
    pi_h1, _ = character(homo - 1)
    with np.load(npz_c) as z:
        dm = z['dm']
    spin = dm[0] - dm[1]
    ps = spin @ S
    spin_pop = [float(sum(ps[i, i] for i, l in enumerate(labels) if l[0] == a)) for a in range(mol.natm)]
    return {'plane_normal_abs_z': float(abs(normal[2])), 'HOMO_eps_eV': float(eps[homo] * EV), 'HOMOm1_eps_eV': float(eps[homo - 1] * EV),
            'HOMO_minus_HOMOm1_eV': float((eps[homo] - eps[homo - 1]) * EV),
            'HOMO_pi_fraction': pi_h, 'HOMOm1_pi_fraction': pi_h1,
            'HOMO_atom_populations': atom_h, 'cation_spin_population': spin_pop}


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    study = json.loads((P2 / 'FROZEN_STUDY.json').read_text())
    preds = {r['candidate_id']: r for r in csv.DictReader((P2 / 'FROZEN_PREDICTIONS.csv').open())}
    recs = {r['unit_id']: r for r in json.loads((P3 / 'runs/records.json').read_text())}
    final = {r['unit_id']: r for r in csv.DictReader((P3 / 'finalization/COMPLETE_QM_RESULTS.csv').open())}
    checks, mode_rows, ic_rows, orb_rows, model_rows = {}, [], [], [], []
    for name in ('acrolein', 'vinylacetylene'):
        M = Model(name, study)
        z = M.z
        chk = {}
        chk['N_mass_gram_max_error'] = float(np.abs(M.N.T @ (M.mv[:, None] * M.N) - np.eye(M.N.shape[1])).max())
        chk['K_vs_NtHN_max_error'] = float(np.abs(np.diag(M.N.T @ z['hessian'] @ M.N) - M.K).max())
        chk['offdiag_NtHN_max'] = float(np.abs(M.N.T @ z['hessian'] @ M.N - np.diag(np.diag(M.N.T @ z['hessian'] @ M.N))).max())
        ga, gf = z['gcart_ip_analytic'], z['gcart_ip_fd']
        chk['J_vs_Nt_g_analytic_max_error'] = float(np.abs(M.J - M.N.T @ ga).max())
        chk['g_analytic_vs_fd_cosine'] = float(ga @ gf / np.linalg.norm(ga) / np.linalg.norm(gf))
        chk['g_analytic_vs_fd_relative_norm_difference'] = float(np.linalg.norm(ga - gf) / np.linalg.norm(ga))
        chk['lowest_K_Eh_bohr2_amu'] = float(M.K.min())
        chk['frequencies_cm1_min_max'] = [float(z['freqs'].min()), float(z['freqs'].max())]
        chi = M.J @ (M.J / M.K)
        chk['full_response_compliance_chi_eV2_per_Eh'] = float(chi)
        qstar = 0.025 * (M.J / M.K) / chi
        chk['full_response_energy_for_25meV_kcal'] = M.harm_kcal(qstar)
        rows = []
        families = {}
        for cid, p in preds.items():
            if p['molecule'] != name:
                continue
            i, j = [int(a) - 1 for a in p['atoms_1based'].split(';')]
            lab = LAB[(name, (i, j))]
            d = float(p['target_IP_eV'])
            b = M.b_row(wilson_distance(M.r0b, i, j))
            sc = M.scores(b, d)
            rec = recs[cid]
            pts = rec['points']
            dx_e, q_e = M.project(pts['endpoint']['geometry_A'])
            dx_h, q_h = M.project(pts['half']['geometry_A'])
            ip0 = M.frozen['reference_IP_eV']
            dip_e = (pts['endpoint']['cation_E_Eh'] - pts['endpoint']['neutral_E_Eh']) * EV - ip0
            dip_h = (pts['half']['cation_E_Eh'] - pts['half']['neutral_E_Eh']) * EV - ip0
            dE_e = (pts['endpoint']['neutral_E_Eh'] - M.frozen['reference_neutral_Eh']) * KCAL
            dE_h = (pts['half']['neutral_E_Eh'] - M.frozen['reference_neutral_Eh']) * KCAL
            force = M.ref['n_grad'].reshape(-1)
            row = {'unit_id': cid, 'molecule': name, 'actuator': lab, 'atoms_1based': p['atoms_1based'],
                   'coordinate_class': 'nonbonded' if lab in ('C1···C3', 'C1···O4') else 'bonded',
                   'role': p['role'], 'target_eV': d,
                   'reference_IP_eV': ip0, 'reference_distance_A': float(np.linalg.norm(M.r0[i] - M.r0[j])),
                   # reproduction of frozen predictions
                   'retention_recomputed': sc['retention'], 'retention_frozen': float(p['retention']),
                   'gradient_score_recomputed': sc['gradient_score'], 'gradient_score_frozen': float(p['gradient_score']),
                   'clamp_change_A_recomputed': sc['clamp_change'] * BOHR, 'clamp_change_A_frozen': float(p['clamp_change_A']),
                   'harmonic_E_kcal_recomputed': sc['E_harm_kcal'], 'harmonic_E_kcal_frozen': float(p['harmonic_deformation_kcal']),
                   'relaxed_force_constant_Eh_per_bohr2': sc['relaxed_force_constant_Eh_per_unit2'],
                   'relaxed_IP_slope_eV_per_A': sc['relaxed_IP_slope_eV_per_unit'] / BOHR,
                   'unrelaxed_IP_slope_eV_per_A_frozen': float(p['direct_IP_slope_eV_per_A']),
                   'predicted_dIP_first_order_eV': float(M.J @ sc['q']),
                   'predicted_max_atom_displacement_A': float(np.linalg.norm((M.N @ sc['q']).reshape(-1, 3), axis=1).max() * BOHR),
                   'predicted_mass_weighted_amplitude': float(np.linalg.norm(sc['q'])),
                   'Kcos_pred_vs_full_response_optimum': M.kcos(sc['q'], np.sign(d) * qstar),
                   # realized
                   'actual_dIP_endpoint_eV': dip_e, 'actual_dIP_half_eV': dip_h,
                   'target_error_eV': dip_e - d, 'frozen_outcome': final[cid]['frozen_evaluator_outcome'],
                   'actual_deformation_endpoint_kcal': dE_e, 'actual_deformation_half_kcal': dE_h,
                   'JTq_endpoint_eV': float(M.J @ q_e), 'JTq_half_eV': float(M.J @ q_h),
                   'harmonic_E_at_actual_endpoint_kcal': M.harm_kcal(q_e),
                   'linear_force_term_at_endpoint_kcal': float(force @ dx_e * KCAL),
                   'Kcos_actual_vs_predicted': M.kcos(q_e, sc['q']), 'amplitude_ratio_actual_over_predicted': float(np.sqrt(q_e @ (M.K * q_e) / (sc['q'] @ (M.K * sc['q'])))),
                   'half_projection_ratio_to_endpoint': float(q_h @ (M.K * q_e) / (q_e @ (M.K * q_e))),
                   'half_projection_Kcos_to_endpoint': M.kcos(q_h, q_e),
                   'actual_max_atom_displacement_A': float(np.linalg.norm(dx_e.reshape(-1, 3), axis=1).max() * BOHR),
                   'actual_mass_weighted_amplitude': float(np.linalg.norm(q_e)),
                   'electronic_residual_endpoint_eV': dip_e - float(M.J @ q_e),
                   'electronic_residual_half_eV': dip_h - float(M.J @ q_h),
                   'S2_cation_endpoint': pts['endpoint']['state']['S2_cation'],
                   'hole_from_homo_endpoint': pts['endpoint']['state']['hole_from_homo'],
                   'min_occupied_overlap': min(pts[k]['state'][s] for k in pts for s in ('neutral_occupied_overlap', 'cation_occupied_overlap')),
                   'min_hole_overlap': min(pts[k]['state']['hole_overlap'] for k in pts),
                   'stability_all_true': all(rec['stability'].values()),
                   'source_record': f'stage32_isr_comparative_benchmark/phase3/runs/{cid}/record.json',
                   'source_arrays': M.frozen['source']}
            # per-sign chord quadratic/cubic from electronic residuals: r(s)=b s^2 + c s^3 (linear part exact)
            re_, rh = row['electronic_residual_endpoint_eV'], row['electronic_residual_half_eV']
            row['chord_quadratic_b_eV'] = 8 * rh - re_
            row['chord_cubic_c_eV'] = 2 * re_ - 8 * rh
            row['chord_raw_beta_eV'] = 2 * (dip_e - 2 * dip_h)
            row['curvature_to_strain_ratio_rho'] = row['chord_quadratic_b_eV'] / (row['harmonic_E_at_actual_endpoint_kcal'] * EV_PER_KCAL)
            row['_q_e'], row['_q_h'], row['_q_pred'], row['_dx_e'] = q_e, q_h, sc['q'], dx_e
            rows.append(row)
            families.setdefault(lab, {})['p' if d > 0 else 'm'] = row
            # mode composition (prediction) and actual
            for k in range(len(M.K)):
                mode_rows.append({'molecule': name, 'actuator': lab, 'target_eV': d, 'mode': k + 1, 'frequency_cm1': float(z['freqs'][k]),
                                  'K_Eh_bohr2_amu': float(M.K[k]), 'J_eV_per_bohr_amu05': float(M.J[k]),
                                  'q_pred': float(sc['q'][k]), 'q_actual': float(q_e[k]),
                                  'energy_fraction_pred': float(0.5 * M.K[k] * sc['q'][k] ** 2 * KCAL / sc['E_harm_kcal']),
                                  'IP_fraction_pred': float(M.J[k] * sc['q'][k] / d),
                                  'energy_fraction_full_response_optimum': float(0.5 * M.K[k] * qstar[k] ** 2 / (0.5 * qstar @ (M.K * qstar))),
                                  'IP_fraction_full_response_optimum': float(M.J[k] * qstar[k] / 0.025)})
            # internal coordinates (bonded graph + selected nonbonded), predicted vs actual
            xe = np.array(pts['endpoint']['geometry_A'])
            xp = M.r0 + (M.N @ sc['q']).reshape(-1, 3) * BOHR
            bonds = [tuple(bd) for bd in M.frozen['reference_bonds_atoms0']]
            coords = [('bond', bd) for bd in bonds] + [('distance', (0, 2)), ('distance', (0, 3))]
            for c_ in range(len(M.sym)):
                nb = [a for a in range(len(M.sym)) if tuple(sorted((a, c_))) in bonds]
                coords += [('angle', (nb[x], c_, nb[y])) for x in range(len(nb)) for y in range(x + 1, len(nb))]
            for kind, at in coords:
                f = (lambda g: np.linalg.norm(g[at[0]] - g[at[1]])) if kind in ('bond', 'distance') else (lambda g: angle(g, *at))
                ic_rows.append({'molecule': name, 'actuator': lab, 'target_eV': d, 'coordinate': kind,
                                'atoms_1based': '-'.join(str(a + 1) + M.sym[a] for a in at),
                                'reference': float(f(M.r0)), 'predicted_change': float(f(xp) - f(M.r0)), 'actual_change': float(f(xe) - f(M.r0)),
                                'unit': 'A' if kind != 'angle' else 'deg'})
            # orbital character at R0 is computed once below; here endpoint
            run = P3 / 'runs' / cid
            oa = orbital_analysis(M, run / 'endpoint_N.npz', run / 'endpoint_C.npz', xe)
            orb_rows.append({'molecule': name, 'point': f'{lab} {d:+.3f} endpoint', **{k: v for k, v in oa.items() if not isinstance(v, (dict, list))},
                             'cation_spin_population': json.dumps([round(v, 5) for v in oa['cation_spin_population']]),
                             'HOMO_atom_populations': json.dumps({M.sym[a] + str(a + 1): round(v, 4) for a, v in oa['HOMO_atom_populations'].items()})})
        # reference orbital character (archived R0 orbitals)
        refdir = P3 / 'runs' / f'REF_{name}'
        oa = orbital_analysis(M, refdir / 'reference_N.npz', refdir / 'reference_C_minao.npz', M.r0)
        orb_rows.insert(0 if name == 'acrolein' else len(orb_rows) - 8, {'molecule': name, 'point': 'R0 (fresh reference)', **{k: v for k, v in oa.items() if not isinstance(v, (dict, list))},
                        'cation_spin_population': json.dumps([round(v, 5) for v in oa['cation_spin_population']]),
                        'HOMO_atom_populations': json.dumps({M.sym[a] + str(a + 1): round(v, 4) for a, v in oa['HOMO_atom_populations'].items()})})
        # sign-pair (family) quantities
        for lab, f in families.items():
            p, m_ = f['p'], f['m']
            qp, qm = p['_q_e'], m_['_q_e']
            lam = float(np.sqrt(qm @ (M.K * qm) / (qp @ (M.K * qp))))
            anti = -M.kcos(qp, qm)
            even = 0.5 * (p['actual_dIP_endpoint_eV'] + m_['actual_dIP_endpoint_eV'])
            odd = 0.5 * (p['actual_dIP_endpoint_eV'] - m_['actual_dIP_endpoint_eV'])
            r_even = 0.5 * (p['electronic_residual_endpoint_eV'] + m_['electronic_residual_endpoint_eV'])
            r_odd = 0.5 * (p['electronic_residual_endpoint_eV'] - m_['electronic_residual_endpoint_eV'])
            r_even_half = 0.5 * (p['electronic_residual_half_eV'] + m_['electronic_residual_half_eV'])
            # 4-point line fit of the electronic residual along the + chord: r(s)=a s+b s^2+c s^3+e s^4
            s = np.array([1.0, 0.5, -lam * anti, -0.5 * lam * anti])
            r = np.array([p['electronic_residual_endpoint_eV'], p['electronic_residual_half_eV'],
                          m_['electronic_residual_endpoint_eV'], m_['electronic_residual_half_eV']])
            A = np.vstack([s, s ** 2, s ** 3, s ** 4]).T
            coef = np.linalg.solve(A, r)
            for row in (p, m_):
                row.update({'pair_amplitude_ratio_minus_over_plus': lam, 'pair_antiparallel_Kcos': anti,
                            'pair_odd_dIP_eV': odd, 'pair_even_dIP_eV': even,
                            'pair_linear_model_even_eV': 0.5 * (p['JTq_endpoint_eV'] + m_['JTq_endpoint_eV']),
                            'pair_electronic_residual_even_eV': r_even, 'pair_electronic_residual_odd_eV': r_odd,
                            'pair_4x_half_residual_even_eV': 4 * r_even_half,
                            'pair_fit_a_gradient_error_eV': coef[0], 'pair_fit_b_quadratic_eV': coef[1],
                            'pair_fit_c_cubic_eV': coef[2], 'pair_fit_e_quartic_eV': coef[3],
                            'pair_fit_condition_number': float(np.linalg.cond(A)),
                            'pair_mean_rho': 0.5 * (p['curvature_to_strain_ratio_rho'] + m_['curvature_to_strain_ratio_rho'])})
        # model-only candidates: Phase-I angles (no QM validation exists)
        for kind, at in (('angle', (0, 1, 2)), ('angle', (1, 2, 3)), ('distance', (0, 1)), ('distance', (1, 3)), ('distance', (0, 3)), ('distance', (2, 3)), ('distance', (1, 2)), ('distance', (0, 2))):
            row_c = wilson_angle(M.r0b, *at) if kind == 'angle' else wilson_distance(M.r0b, *at)
            sc = M.scores(M.b_row(row_c), 0.025)
            model_rows.append({'molecule': name, 'coordinate': f"{kind}({','.join(str(a + 1) for a in at)})",
                               'retention': sc['retention'], 'gradient_score': sc['gradient_score'],
                               'harmonic_E_kcal_25meV': sc['E_harm_kcal'],
                               'clamp_change_for_25meV': sc['clamp_change'] * (np.degrees(1) if kind == 'angle' else BOHR),
                               'unit': 'deg' if kind == 'angle' else 'A',
                               'predicted_max_atom_displacement_A': float(np.linalg.norm((M.N @ sc['q']).reshape(-1, 3), axis=1).max() * BOHR),
                               'Kcos_to_C1C3_prediction': M.kcos(sc['q'], M.scores(M.b_row(wilson_distance(M.r0b, 0, 2)), 0.025)['q']),
                               'QM_validated_in_stage32': kind == 'distance' and (name, at) in LAB})
        # reproduce frozen numbers
        chk['max_rel_diff_retention_vs_frozen'] = max(abs(r['retention_recomputed'] / r['retention_frozen'] - 1) for r in rows)
        chk['max_rel_diff_gradient_score_vs_frozen'] = max(abs(r['gradient_score_recomputed'] / r['gradient_score_frozen'] - 1) for r in rows)
        chk['max_rel_diff_clamp_vs_frozen'] = max(abs(r['clamp_change_A_recomputed'] / r['clamp_change_A_frozen'] - 1) for r in rows)
        chk['max_rel_diff_energy_vs_frozen'] = max(abs(r['harmonic_E_kcal_recomputed'] / r['harmonic_E_kcal_frozen'] - 1) for r in rows)
        chk['max_abs_target_error_diff_vs_finalization'] = max(abs(r['target_error_eV'] - float(final[r['unit_id']]['signed_target_error_eV'])) for r in rows)
        checks[name] = chk
        out = [{k: v for k, v in r.items() if not k.startswith('_')} for r in sorted(rows, key=lambda r: (r['actuator'], r['target_eV']))]
        with (P4 / f"{name.upper()}_RESPONSE_DATA.csv").open('w', newline='') as h:
            w = csv.DictWriter(h, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    for fname, rws in (('MODE_COMPOSITION.csv', mode_rows), ('INTERNAL_COORDINATE_CHANGES.csv', ic_rows),
                       ('ORBITAL_CHARACTER.csv', orb_rows), ('MODEL_ONLY_CANDIDATES.csv', model_rows)):
        with (DATA / fname).open('w', newline='') as h:
            w = csv.DictWriter(h, fieldnames=list(dict.fromkeys(k for r in rws for k in r))); w.writeheader(); w.writerows(rws)
    (DATA / 'RECONSTRUCTION_CHECKS.json').write_text(json.dumps(checks, indent=1) + '\n')
    print(json.dumps(checks, indent=1))


if __name__ == '__main__':
    main()
