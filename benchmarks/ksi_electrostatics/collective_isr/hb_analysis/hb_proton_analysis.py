"""Proton-geometry (H...O, D-H...A angle, O-H length, O-H torsion, proton-locked) ISR analysis, probe fixed.
Read-only linear algebra on the same inputs as hb_isr_analysis.py (loaded from it); no QM of any kind.
For a set of preserved coordinates K: chi_F|K = chi_F - C_FK C_KK^-1 C_KF (first order), C = A Hp^-1 A^T."""
import io, json, contextlib, runpy
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    base = runpy.run_path(str(HERE / 'hb_isr_analysis.py'))
x, g, H0, Hs, S, mob, model, BOHR, KCAL, TV = (base[k] for k in ('x', 'g', 'H0', 'Hs', 'S', 'mob', 'model', 'BOHR', 'KCAL', 'TV'))
B_OO, HB, read_xyz, struct_labels = base['B'], base['HB'], base['read_xyz'], [s['structure'] for s in base['struct']]
mp = model['mapping']; DEG = 180 / np.pi
mobpos = {at: k for k, at in enumerate(mob)}

# donors, protons, acceptors, torsion reference atoms (indices verified against reference_geometry.json below)
#            name           Od  H   Oa  (torsion a, b)  -> torsion a-b-Od-H
DON = [('Tyr16–probe',   6, 12, 53, 2, 3),       # CE1-CZ-OH-HH
       ('Asp103–probe', 42, 46, 53, 41, 40),     # OD1-CG-OD2-HD2
       ('Tyr57–Tyr16',  32, 38, 6, 28, 29),      # CE1-CZ-OH-HH
       ('Tyr32–Tyr57',  19, 25, 32, 15, 16)]     # CE1-CZ-OH-HH
rg = {h['name']: h for h in json.load(open(base['V'] / 'results/reference_geometry.json'))['hbonds']}
for (n, od, h, oa, *_), key in zip(DON, ('Tyr16_probe', 'Asp103_probe', 'Tyr57_Tyr16', 'Tyr32_Tyr57')):
    assert (rg[key]['donor'], rg[key]['hydrogen'], rg[key]['acceptor']) == (od, h, oa)
for n, _, h, _, a, b in DON:
    assert mp[a]['pdb_atom']['name'] in ('CE1', 'OD1') and mp[b]['pdb_atom']['name'] in ('CZ', 'CG')

# ---------------- internal coordinates and analytic Cartesian gradients (Wilson B rows), on the mobile block
def row(grad_atoms):
    r = np.zeros(147)
    for at, v in grad_atoms.items():
        if at in mobpos: r[3 * mobpos[at]:3 * mobpos[at] + 3] += v
    return r
def dist(X, i, j):
    u = X[i] - X[j]; d = np.linalg.norm(u); return d, {i: u / d, j: -u / d}
def angle(X, i, j, k):                                   # angle i-j-k at j
    u, v = X[i] - X[j], X[k] - X[j]; lu, lv = np.linalg.norm(u), np.linalg.norm(v); eu, ev = u / lu, v / lv
    c = np.clip(eu @ ev, -1, 1); th = np.arccos(c); s = np.sqrt(1 - c * c)
    gi = (c * eu - ev) / (lu * s); gk = (c * ev - eu) / (lv * s); return th, {i: gi, k: gk, j: -gi - gk}
def dihedral(X, i, j, k, l):                              # Blondel-Karplus analytic gradient
    F, G, Hh = X[i] - X[j], X[j] - X[k], X[l] - X[k]; A, Bv = np.cross(F, G), np.cross(Hh, G)
    nG = np.linalg.norm(G); phi = np.arctan2((np.cross(Bv, A) @ G) / nG, A @ Bv)
    gi = -nG / (A @ A) * A; gl = nG / (Bv @ Bv) * Bv
    gj = nG / (A @ A) * A + (F @ G) / (A @ A * nG) * A - (Hh @ G) / (Bv @ Bv * nG) * Bv
    gk = -nG / (Bv @ Bv) * Bv - (F @ G) / (A @ A * nG) * A + (Hh @ G) / (Bv @ Bv * nG) * Bv
    return phi, {i: gi, j: gj, k: gk, l: gl}

def coords(X):
    """name -> (value, gradient row, family, contact, unit)"""
    out = {}
    for n, od, h, oa, a, b in DON:
        v, gr = dist(X, od, oa); out[f'{n} O···O'] = (v, row(gr), 'O···O', n, 'A')
        v, gr = dist(X, h, oa); out[f'{n} H···O'] = (v, row(gr), 'H···O', n, 'A')
        v, gr = angle(X, od, h, oa); out[f'{n} ∠O–H···O'] = (v, row(gr), 'angle', n, 'deg')
        v, gr = dist(X, od, h); out[f'{n} r(O–H)'] = (v, row(gr), 'r(O–H)', n, 'A')
        v, gr = dihedral(X, a, b, od, h); out[f'{n} τ(O–H)'] = (v, row(gr), 'torsion', n, 'deg')
        for c, ax in enumerate('xyz'):
            e = np.zeros(3); e[c] = 1; out[f'{n} (H−O){ax}'] = (X[h, c] - X[od, c], row({h: e, od: -e}), 'proton-locked', n, 'A')
    return out
C0 = coords(x)
for (n, *_), key in zip(DON, ('Tyr16_probe', 'Asp103_probe', 'Tyr57_Tyr16', 'Tyr32_Tyr57')):
    assert abs(C0[f'{n} H···O'][0] * BOHR - rg[key]['HO_A']) < 1e-9 and abs(C0[f'{n} ∠O–H···O'][0] * DEG - rg[key]['angle_deg']) < 1e-6
    assert abs(C0[f'{n} r(O–H)'][0] * BOHR - rg[key]['OH_A']) < 1e-9
# finite-difference check of every analytic gradient row (pure geometry)
names = list(C0); A_all = np.array([C0[k][1] for k in names]); fd = np.zeros_like(A_all); h_ = 1e-6
for c in range(147):
    e = np.zeros_like(x); e[mob[c // 3], c % 3] = h_
    p, m = coords(x + e), coords(x - e)
    fd[:, c] = [((p[k][0] - m[k][0] + np.pi) % (2 * np.pi) - np.pi if C0[k][2] == 'torsion' else p[k][0] - m[k][0]) / (2 * h_) for k in names]
assert np.abs(fd - A_all).max() < 1e-7, np.abs(fd - A_all).max()
assert np.allclose(A_all[[names.index(f'{n} O···O') for n, *_ in DON]], B_OO)

# ---------------- compliance analysis
def unit_scale(u): return BOHR if u == 'A' else DEG               # Bohr -> A, rad -> deg
def analyse(H):
    Hp = H[np.ix_(S, S)]; assert np.linalg.eigvalsh(Hp).min() > 1e-7
    A = np.vstack([g[S], A_all[:, S]]); X = np.linalg.solve(Hp, A.T); C = A @ X; chiF = C[0, 0]
    def loss(keys):
        idx = [1 + names.index(k) for k in keys]; Ckk = C[np.ix_(idx, idx)]
        sv = np.linalg.svd(Ckk, compute_uv=False); rank = int((sv > sv[0] * 1e-10).sum())
        return float(C[0, idx] @ np.linalg.pinv(Ckk, rcond=1e-10) @ C[idx, 0] / chiF), rank
    single = {}
    for k in names:
        i = 1 + names.index(k); s = unit_scale(C0[k][4])
        single[k] = {'value_ref': float(C0[k][0] * s), 'rho_F': float(C[0, i] / np.sqrt(chiF * C[i, i])),
                     'chi_loss': float(C[0, i] ** 2 / (C[i, i] * chiF)),
                     'dF_per_unit_relaxed': float(C[0, i] / C[i, i] / s),
                     'E_kcal_per_unit2': float(KCAL / (2 * C[i, i]) / s ** 2),
                     'dd_per_MVcm_along_ISR': float(C[0, i] / chiF * s)}
    fam = lambda f, contacts=None: [k for k in names if C0[k][2] == f and (contacts is None or C0[k][3] in contacts)]
    direct, indirect = ('Tyr16–probe', 'Asp103–probe'), ('Tyr57–Tyr16', 'Tyr32–Tyr57')
    sets = {'O···O (4)': fam('O···O'), 'H···O (4)': fam('H···O'), '∠O–H···O (4)': fam('angle'), 'r(O–H) (4)': fam('r(O–H)'),
            'τ(O–H) (4)': fam('torsion'), 'O···O + H···O (8)': fam('O···O') + fam('H···O'),
            'O···O + H···O + ∠ (12; full D–H···A triangle)': fam('O···O') + fam('H···O') + fam('angle'),
            'proton-locked, all 4 donors (12)': fam('proton-locked'),
            'proton-locked, direct donors only (6)': fam('proton-locked', direct),
            'proton-locked, indirect donors only (6)': fam('proton-locked', indirect),
            'proton-locked Tyr16 only (3)': fam('proton-locked', ('Tyr16–probe',)),
            'proton-locked Asp103 only (3)': fam('proton-locked', ('Asp103–probe',)),
            'proton-locked + O···O, all (16)': fam('proton-locked') + fam('O···O'),
            'proton-locked + O···O, direct only (8)': fam('proton-locked', direct) + fam('O···O', direct),
            'all coordinates above (24)': fam('O···O') + fam('H···O') + fam('angle') + fam('torsion') + fam('proton-locked')}
    res = {}
    for s, keys in sets.items(): l, r = loss(keys); res[s] = {'chi_loss': l, 'rank': r, 'n': len(keys)}
    # field-optimal ISR displacement with the proton-locked (all donors) constraint: residue shares + attribution
    return {'chi_F': float(chiF / KCAL), 'single': single, 'sets': res}
R = {'analytical': analyse(H0), 'secant_UNVERIFIED': analyse(Hs)}
assert abs(R['analytical']['chi_F'] * KCAL - 6973.987096) < 1e-3

# ---------------- actual changes in the eight DFT-evaluated structures
xA = x * BOHR; actual = {}
for lab in struct_labels:
    z = read_xyz(TV / f'structures/tv_{lab}.xyz') / BOHR; Cz = coords(z); dq = (z - x)[mob].ravel(); row_ = {}
    for k in names:
        if C0[k][2] == 'proton-locked': continue
        s = unit_scale(C0[k][4]); dv = Cz[k][0] - C0[k][0]
        if C0[k][2] == 'torsion': dv = (dv + np.pi) % (2 * np.pi) - np.pi
        row_[k] = {'actual': float(dv * s), 'linear': float(C0[k][1] @ dq * s)}
    actual[lab] = row_

json.dump({'coordinates': {k: {'family': C0[k][2], 'contact': C0[k][3], 'unit': C0[k][4]} for k in names},
           'results': R, 'actual_changes': actual}, open(HERE / 'hb_proton_results.json', 'w'), indent=1)

# ---------------- table
L = [f"chi_F (probe fixed) analytical {R['analytical']['chi_F']:.3f} | secant {R['secant_UNVERIFIED']['chi_F']:.3f} (MV/cm)^2 per kcal/mol", '',
     'coordinate | ref | rho_F [secant] | chi_F loss if preserved [secant] | dF per unit, relaxed (MV/cm) | E per unit^2 (kcal/mol) | '
     'change per MV/cm along ISR | DFT change PF -5 / +5 [linear +5] | DFT change UR -5 / +5']
for k in names:
    if C0[k][2] == 'proton-locked': continue
    a, s = R['analytical']['single'][k], R['secant_UNVERIFIED']['single'][k]; u = C0[k][4]
    pm, pp, um, up = (actual[l][k] for l in ('probe_frozen_-5', 'probe_frozen_+5', 'unrestricted_-5', 'unrestricted_+5'))
    L.append(f"{k} [{u}] | {a['value_ref']:.3f} | {a['rho_F']:+.3f} [{s['rho_F']:+.3f}] | {100 * a['chi_loss']:.1f}% [{100 * s['chi_loss']:.1f}%] | "
             f"{a['dF_per_unit_relaxed']:+.3g} | {a['E_kcal_per_unit2']:.3g} | {a['dd_per_MVcm_along_ISR']:+.3g} | "
             f"{pm['actual']:+.4f} / {pp['actual']:+.4f} [{pp['linear']:+.4f}] | {um['actual']:+.4f} / {up['actual']:+.4f}")
L += ['', 'preserved set | chi_F loss analytical | secant | rank']
for sname in R['analytical']['sets']:
    a, s = R['analytical']['sets'][sname], R['secant_UNVERIFIED']['sets'][sname]
    L.append(f"{sname} | {100 * a['chi_loss']:.1f}% | {100 * s['chi_loss']:.1f}% | {a['rank']}/{a['n']}")
(HERE / 'hb_proton_table.txt').write_text('\n'.join(L) + '\n'); print('\n'.join(L))
