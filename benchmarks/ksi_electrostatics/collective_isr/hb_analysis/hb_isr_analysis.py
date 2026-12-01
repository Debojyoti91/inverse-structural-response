"""Hydrogen-bond-resolved ISR analysis (read-only linear algebra on existing arrays; no QM of any kind).

Inputs (unchanged): reference geometry, analytical mobile Hessian, analytical field gradient, boundaries, atom map,
UNVERIFIED symmetric secant Hessian (sensitivity only), and the eight DFT-evaluated tv_*.xyz structures.
Convention (numerics.compliance): chi = g^T H^-1 g, harmonic energy E = dF^2 / (2 chi).
For observables y = A dq (rows: field gradient g, O...O distance gradients b_k) the coupled compliance matrix is
C = A Hp^-1 A^T; the minimum harmonic energy realising a prescribed dy is E = dy^T C^-1 dy / 2.
"""
import json, hashlib
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; TV = HERE.parent; ORIG = TV.parent; V = ORIG.parent; RUN = V.parents[1]
BOHR, KCAL = .529177210903, 627.509474                     # numerics.BOHR, numerics.KCAL
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def readj(p): return json.loads(Path(p).read_text())

# ------------------------------------------------------------------ inputs (paths exactly as tv.Context)
src = {'reference': V / 'results/reference.npy', 'hessian': V / 'hessian_recovery_001/mobile_hessian.npy',
       'field_gradient': ORIG / 'results/field_gradient.npy', 'boundaries': V / 'inputs/boundaries.json',
       'model': RUN / 'inputs/model.json', 'secant_UNVERIFIED': TV / 'results/secant_hessian_UNVERIFIED.npy'}
x = np.load(src['reference']); model = readj(src['model']); sy = model['symbols']; mp = model['mapping']
mob = readj(src['boundaries'])['mobile_atoms_zero_based']
H0 = np.load(src['hessian']); H0 = (H0 + H0.T) / 2; g = np.load(src['field_gradient']); Hs = np.load(src['secant_UNVERIFIED']); Hs = (Hs + Hs.T) / 2
assert H0.shape == Hs.shape == (147, 147) and g.shape == (147,)
name = lambda i: f"{mp[i]['fragment']} {mp[i]['pdb_atom']['name'] if mp[i]['pdb_atom'] else 'H'}"

# O...O contacts (atom indices verified in figures_pymol/provenance; same as reference_geometry.json donors/acceptors)
HB = [('Tyr16–probe', 6, 53, 'direct'), ('Asp103–probe', 42, 53, 'direct'),
      ('Tyr57–Tyr16', 32, 6, 'indirect'), ('Tyr32–Tyr57', 19, 32, 'indirect')]
ref_geo = {h['name']: h for h in readj(V / 'results/reference_geometry.json')['hbonds']}
for (n, i, j, _), key in zip(HB, ('Tyr16_probe', 'Asp103_probe', 'Tyr57_Tyr16', 'Tyr32_Tyr57')):
    assert (ref_geo[key]['donor'], ref_geo[key]['acceptor']) == (i, j), n
    assert abs(np.linalg.norm(x[i] - x[j]) * BOHR - ref_geo[key]['OO_A']) < 1e-9, n

def distance_grad(i, j):                                   # numerics.distance_grad: analytic d|r_i - r_j| / dx, mobile block
    a = np.zeros_like(x); a[i] = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j]); a[j] = -a[i]; return a[mob].ravel()
B = np.array([distance_grad(i, j) for _, i, j, _ in HB])   # 4 x 147, dimensionless (Bohr/Bohr)
# finite-difference check of the analytic distance gradients (pure geometry)
for k, (_, i, j, _) in enumerate(HB):
    for c in range(147):
        a, comp = divmod(c, 3); e = np.zeros_like(x); e[mob[a], comp] = 1e-6
        fd = (np.linalg.norm((x + e)[i] - (x + e)[j]) - np.linalg.norm((x - e)[i] - (x - e)[j])) / 2e-6
        assert abs(fd - B[k, c]) < 1e-8

# probe-frozen subspace: drop every mobile probe coordinate (tv.constraints('probe_frozen'))
probe_cols = [3 * a + c for a, at in enumerate(mob) if mp[at]['fragment'] == 'probe' for c in range(3)]
S = np.setdiff1d(np.arange(147), probe_cols)
frag_of_col = np.array([mp[mob[c // 3]]['fragment'] for c in range(147)])

def analyse(H, tag):
    w_full = np.linalg.eigvalsh(H); Hp = H[np.ix_(S, S)]; w = np.linalg.eigvalsh(Hp)
    assert w.min() > 1e-7, f'{tag}: probe-frozen Hessian not positive definite'
    A = np.vstack([g[S], B[:, S]]); X = np.linalg.solve(Hp, A.T); C = A @ X          # 5 x 5
    chi_unres = float(g @ np.linalg.solve(H, g)); chiF = C[0, 0]
    rho = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
    def chi_preserving(idx):                                # Schur complement: field compliance with d_idx held fixed (1st order)
        idx = [1 + k for k in idx]
        return float(chiF - C[0, idx] @ np.linalg.solve(C[np.ix_(idx, idx)], C[idx, 0]))
    def shares(v):
        full = np.zeros(147); full[S] = v; n2 = (full ** 2).sum()
        return {f: float((full[frag_of_col == f] ** 2).sum() / n2) for f in ('Tyr16', 'Tyr32', 'Tyr57', 'Asp103')}
    per = []
    for k, (n, i, j, kind) in enumerate(HB):
        Ckk, CFk = C[1 + k, 1 + k], C[0, 1 + k]
        bk = B[k, S]; direct = float(g[S] @ bk / (bk @ bk))      # rigid stretch, only the O atom(s) move, no relaxation
        per.append({'contact': n, 'kind': kind, 'OO_ref_A': float(np.linalg.norm(x[i] - x[j]) * BOHR),
                    'mobile_O_atoms': int((np.abs(bk.reshape(-1, 3)).sum(1) > 0).sum()),
                    'C_dd_A2_per_kcal': float(Ckk * BOHR ** 2 / KCAL),
                    'E_for_0.10A_kcal': float((0.10 / BOHR) ** 2 / (2 * Ckk) * KCAL),
                    'rho_F_d': float(rho[0, 1 + k]),
                    'dF_per_A_relaxed_MVcm': float(CFk / Ckk / BOHR),           # min-energy path for prescribed d_k
                    'dF_per_A_direct_rigid_MVcm': direct / BOHR,                   # no relaxation (g . b_hat)
                    'chi_via_d_MVcm2_per_kcal': float(CFk ** 2 / Ckk / KCAL),      # = rho^2 chi_F
                    'dF_at_1kcal_via_d_MVcm': float(np.sqrt(2 * CFk ** 2 / Ckk / KCAL)),
                    'chi_F_preserving_d_MVcm2_per_kcal': chi_preserving([k]) / KCAL,
                    'chi_F_reduction_preserving_d': 1 - chi_preserving([k]) / chiF,
                    'dd_along_field_ISR_A_per_MVcm': float(CFk / chiF * BOHR),     # first-order d_k change per MV/cm of ISR
                    'residue_shares_for_prescribed_d': shares(X[:, 1 + k])})
    sets = {'direct (Tyr16–probe + Asp103–probe)': [0, 1], 'indirect (Tyr57–Tyr16 + Tyr32–Tyr57)': [2, 3], 'all four': [0, 1, 2, 3]}
    return {'tag': tag, 'min_eig_full': float(w_full.min()), 'min_eig_probe_frozen': float(w.min()),
            'chi_unrestricted_MVcm2_per_Eh': chi_unres, 'chi_F_probe_frozen_MVcm2_per_Eh': float(chiF),
            'chi_F_probe_frozen_MVcm2_per_kcal': float(chiF / KCAL), 'dF_at_1kcal_field_optimal_MVcm': float(np.sqrt(2 * chiF / KCAL)),
            'C_raw_units': 'row/col 0 field (MV/cm), 1-4 distances (Bohr); C in [unit^2/Eh]', 'C': C.tolist(),
            'rho': rho.tolist(), 'per_contact': per,
            'sets': {s: {'chi_F_MVcm2_per_kcal': chi_preserving(i) / KCAL, 'reduction': 1 - chi_preserving(i) / chiF} for s, i in sets.items()},
            'field_ISR_residue_shares': shares(X[:, 0])}

R = {'analytical': analyse(H0, 'analytical (eig0-2 HVP validation FAIL; not certified)'),
     'secant_UNVERIFIED': analyse(Hs, 'symmetric secant correction (UNVERIFIED; fitted to the same 16 gradients)')}
# gate: reproduce stored compliances exactly
fs = {r['label']: r for r in __import__('csv').DictReader(open(TV / 'tables/tv_final_summary.csv'))}
assert abs(R['analytical']['chi_F_probe_frozen_MVcm2_per_Eh'] - float(fs['tv_probe_frozen_+5']['chi_MVcm2_per_Eh'])) < 1e-6
assert abs(R['analytical']['chi_unrestricted_MVcm2_per_Eh'] - float(fs['tv_unrestricted_+5']['chi_MVcm2_per_Eh'])) < 1e-6
sec = readj(TV / 'results/projected_analysis.json')['secant']
assert abs(R['secant_UNVERIFIED']['chi_F_probe_frozen_MVcm2_per_Eh'] - sec['chi_probe_frozen']) < 1e-6 * sec['chi_probe_frozen']

# ------------------------------------------------------------------ actual O...O changes in the 8 DFT-evaluated structures
def read_xyz(p):
    L = Path(p).read_text().splitlines(); return np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + int(L[0])]])
xA = x * BOHR; struct = []
for lab in ['unrestricted_-5', 'unrestricted_+5', 'unrestricted_-10', 'unrestricted_+10', 'probe_frozen_-5', 'probe_frozen_+5',
            'bond_preserving_-5', 'bond_preserving_+5']:
    z = read_xyz(TV / f'structures/tv_{lab}.xyz'); dq = ((z - xA) / BOHR)[mob].ravel()
    ck = readj(TV / f'checkpoints/tv_{lab}.json')
    row = {'structure': lab, 'dF_DFT_MVcm': ck['actual_delta_field_MVcm'], 'dE_DFT_kcal': ck['actual_energy_kcal_mol']}
    for k, (n, i, j, _) in enumerate(HB):
        row[f'{n} dOO_A'] = float(np.linalg.norm(z[i] - z[j]) - np.linalg.norm(xA[i] - xA[j]))
        row[f'{n} dOO_linear_A'] = float(B[k] @ dq * BOHR)
    struct.append(row)

out = {'inputs_sha256': {k: sha(p) for k, p in src.items()}, 'probe_frozen_dof': int(len(S)), 'results': R, 'structures': struct}
json.dump(out, open(HERE / 'hb_isr_results.json', 'w'), indent=1)

# ------------------------------------------------------------------ consolidated table
cols = ['OO_ref_A', 'C_dd_A2_per_kcal', 'E_for_0.10A_kcal', 'rho_F_d', 'dF_per_A_relaxed_MVcm', 'dF_per_A_direct_rigid_MVcm',
        'chi_via_d_MVcm2_per_kcal', 'dF_at_1kcal_via_d_MVcm', 'chi_F_reduction_preserving_d', 'dd_along_field_ISR_A_per_MVcm']
lines = []
for h in ('analytical', 'secant_UNVERIFIED'):
    r = R[h]
    lines.append(f"## {h}: chi_F(probe fixed) = {r['chi_F_probe_frozen_MVcm2_per_kcal']:.2f} (MV/cm)^2 per kcal/mol; "
                 f"dF at 1 kcal/mol = {r['dF_at_1kcal_field_optimal_MVcm']:.3f} MV/cm; min eig {r['min_eig_probe_frozen']:.3e}")
    lines.append('contact | ' + ' | '.join(cols) + ' | shares T16/T32/T57/D103 (prescribed d)')
    for p in r['per_contact']:
        s = p['residue_shares_for_prescribed_d']
        lines.append(p['contact'] + ' | ' + ' | '.join(f'{p[c]:.4g}' for c in cols) + f" | {s['Tyr16']:.2f}/{s['Tyr32']:.2f}/{s['Tyr57']:.2f}/{s['Asp103']:.2f}")
    lines.append('rho matrix (F, d1..d4):\n' + '\n'.join(' '.join(f'{v:+.3f}' for v in row) for row in r['rho']))
    lines.append('preserved sets: ' + '; '.join(f"{s}: chi_F {v['chi_F_MVcm2_per_kcal']:.2f}, reduction {100 * v['reduction']:.1f}%" for s, v in r['sets'].items()))
    fsh = r['field_ISR_residue_shares']; lines.append(f"field-optimal ISR shares T16/T32/T57/D103: {fsh['Tyr16']:.2f}/{fsh['Tyr32']:.2f}/{fsh['Tyr57']:.2f}/{fsh['Asp103']:.2f}")
lines.append('\n## actual O...O changes (A) in DFT-evaluated structures [first-order b.dq in brackets]')
for s in struct:
    lines.append(f"{s['structure']:<20} dF {s['dF_DFT_MVcm']:+7.3f} dE {s['dE_DFT_kcal']:.3f} | " +
                 ' | '.join(f"{n.split('–')[0]}-{n.split('–')[1][:5]} {s[n + ' dOO_A']:+.4f} [{s[n + ' dOO_linear_A']:+.4f}]" for n, *_ in HB))
(HERE / 'hb_isr_table.txt').write_text('\n'.join(lines) + '\n'); print('\n'.join(lines))

# ------------------------------------------------------------------ diagnostics: field attribution and soft-mode shares
# First-order dF = sum_i g_i . dq_i grouped by atom class. Not a unique physical partition (rigidly translating a
# group gives cancelling per-atom terms); used only to show which motions carry the field change.
OFF = model['offsets']
def atom_class(at):
    f = mp[at]['fragment']; a = mp[at]['pdb_atom']
    if a: return f + (' O' if a['name'].startswith('O') else ' C')
    par = mp[mp[at]['parent_heavy_index'] + OFF[f]]['pdb_atom']['name']
    return f + (' O-H hydrogen' if par in ('OH', 'OD2') else ' C-H hydrogen')
def attribute(v):
    full = np.zeros(147); full[S] = v; out = {}
    for c in range(0, 147, 3): k = atom_class(mob[c // 3]); out[k] = out.get(k, 0.0) + float(g[c:c + 3] @ full[c:c + 3])
    return {k: v for k, v in sorted(out.items(), key=lambda t: -abs(t[1])) if abs(v) > 1e-3}
diag = {}
for h, H in (('analytical', H0), ('secant_UNVERIFIED', Hs)):
    Hp = H[np.ix_(S, S)]; uF = np.linalg.solve(Hp, g[S]); chi = g[S] @ uF
    d = {'field_ISR_+5MVcm': attribute(uF * 5 / chi)}
    for k, (n, *_ ) in enumerate(HB[:2]):
        u = np.linalg.solve(Hp, B[k, S]); s = (0.10 / BOHR) / (B[k, S] @ u); bk = B[k, S]
        d[f'{n} +0.10A min-energy'] = attribute(u * s); d[f'{n} +0.10A rigid O stretch'] = attribute(bk / (bk @ bk) * 0.10 / BOHR)
    w, Uv = np.linalg.eigh(Hp); A = np.vstack([g[S], B[:, S]]); P = (A @ Uv) ** 2 / w; tot = P.sum(1)
    d['soft_mode_share'] = {n: {'softest1': float(r[0] / t), 'softest3': float(r[:3].sum() / t), 'softest10': float(r[:10].sum() / t)}
                            for n, r, t in zip(['field'] + [hb[0] for hb in HB], P, tot)}
    diag[h] = d
out['diagnostics'] = diag; json.dump(out, open(HERE / 'hb_isr_results.json', 'w'), indent=1)
with open(HERE / 'hb_isr_table.txt', 'a') as fh:
    fh.write('\n## field attribution (analytical; MV/cm, first order)\n')
    for k, v in diag['analytical'].items():
        if k != 'soft_mode_share': fh.write(f'{k}: ' + ', '.join(f'{a} {b:+.2f}' for a, b in v.items()) + '\n')
    fh.write('soft-mode share of diagonal compliance (softest 1/3/10 modes, analytical): ' +
             '; '.join(f"{n} {s['softest1']:.2f}/{s['softest3']:.2f}/{s['softest10']:.2f}" for n, s in diag['analytical']['soft_mode_share'].items()) + '\n')
