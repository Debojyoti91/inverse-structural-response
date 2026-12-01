"""Select the reference (lower H-only-optimized energy; no field used) and verify its
composition, heavy-atom preservation and hydrogen-bond geometry."""
import json, shutil
import numpy as np
import wb

idx = wb.load_index()
res = {v: json.loads((wb.RAW / f'hopt_{v}.json').read_text()) for v in ('A', 'B')}
E = {v: r['final_scf']['energy_Eh'] for v, r in res.items()}
best = min(E, key=E.get)
shutil.copy(wb.GEO / f'cluster_Hopt_{best}.xyz', wb.GEO / 'cluster_reference.xyz')
out = {'energies_Eh': E, 'dE_B_minus_A_kcal_mol': (E['B'] - E['A']) * 627.509474, 'selected': best,
       'hopt': res}
for v in ('A', 'B'):
    sym, x = wb.read_xyz(wb.GEO / f'cluster_Hopt_{v}.xyz')
    s0, x0 = wb.read_xyz(wb.GEO / f'cluster_aligned_start_{v}.xyz')
    hb = {}
    donors = {'Tyr16': (idx['tyr16_O'], idx['tyr16_H']), 'Asp103': (idx['asp103_O'], idx['asp103_H']),
              'Tyr57': (idx['tyr57_O'], idx['tyr57_H']), 'Tyr32': (idx['tyr32_O'], idx['tyr32_H'])}
    acc = {'probe_O': idx['probe_O'], 'Tyr16_O': idx['tyr16_O'], 'Tyr57_O': idx['tyr57_O'], 'Tyr32_O': idx['tyr32_O'],
           'Asp103_O(H)': idx['asp103_O']}
    for dn, (o, h) in donors.items():
        cand = {an: a for an, a in acc.items() if a != o}
        an = min(cand, key=lambda k: np.linalg.norm(x[h] - x[cand[k]]))
        a = cand[an]
        v1, v2 = x[o] - x[h], x[a] - x[h]
        ang = np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))
        hb[dn] = dict(acceptor=an, O_H_A=float(np.linalg.norm(x[h] - x[o])), H_A_A=float(np.linalg.norm(x[h] - x[a])),
                      O_A_A=float(np.linalg.norm(x[o] - x[a])), O_H_A_angle_deg=float(ang))
    C, O = idx['probe_C'], idx['probe_O']
    out[f'hbonds_{v}'] = hb
    out[f'heavy_atom_max_shift_from_aligned_A_{v}'] = float(np.abs(x[idx['heavy']] - x0[idx['heavy']]).max())
    out[f'probe_CO_A_{v}'] = float(np.linalg.norm(x[C] - x[O]))
    out[f'composition_{v}'] = {s: sym.count(s) for s in sorted(set(sym))}
(wb.GEO / 'reference_selection.json').write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k != 'hopt'}, indent=1))
