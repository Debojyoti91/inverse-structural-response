"""Stationary-reference checks: composition/mapping, displacement from the reconstructed Wu-Boxer
reference, H-bond network, electronic state, projected gradient."""
import json
import numpy as np
import me_core as mc
import wb

sym0, x0 = wb.read_xyz(wb.GEO / 'cluster_reference.xyz')
sym1, x1 = wb.read_xyz(mc.GEO / 'stationary_reference.xyz')
opt = json.loads((mc.RAW / 'opt_result.json').read_text())
hist = [json.loads(l) for l in (mc.RAW / 'opt_history.jsonl').read_text().splitlines()]
probe = mc.frag_atoms('PMINI')
d = np.linalg.norm(x1 - x0, axis=1)
res = {r: dict(max_shift_A=float(d[mc.frag_atoms(r)].max()), rms_shift_A=float(np.sqrt(np.mean(d[mc.frag_atoms(r)] ** 2))))
       for r in ['TYR16', 'TYR32', 'TYR57', 'ASP103', 'PMINI']}
# internal geometry preserved (rigid fragments): max change of intra-fragment distances excluding donor H
intra = {}
for r in ['TYR16', 'TYR32', 'TYR57', 'ASP103']:
    at = [i for i in mc.frag_atoms(r) if i != mc.donor_H(r)]
    D0 = np.linalg.norm(x0[at][:, None] - x0[at][None], axis=2); D1 = np.linalg.norm(x1[at][:, None] - x1[at][None], axis=2)
    intra[r] = float(np.abs(D1 - D0).max())
idx = mc.IDX
out = dict(composition_unchanged=sym0 == sym1, n_atoms=len(sym1), formula={s: sym1.count(s) for s in sorted(set(sym1))},
           probe_max_shift_A=res['PMINI']['max_shift_A'], residue_shifts=res, rigid_fragment_max_distance_change_A=intra,
           hbonds_reconstructed_WB=mc.hbond_geometry(x0), hbonds_stationary=mc.hbond_geometry(x1),
           O16_OL_WB=float(np.linalg.norm(x0[idx['tyr16_O']] - x0[idx['probe_O']])),
           O16_OL_stationary=float(np.linalg.norm(x1[idx['tyr16_O']] - x1[idx['probe_O']])),
           energy_WB_Eh=hist[0]['E'], energy_stationary_Eh=opt['energy_Eh'],
           relaxation_kcal_mol=(opt['energy_Eh'] - hist[0]['E']) * 627.509474,
           iterations=opt['iterations'], gS_max=opt['gmax'], gS_rms=opt['grms'], converged=opt['converged'],
           gap_eV_first=hist[0]['homo_lumo_gap_eV'], gap_eV_last=hist[-1]['homo_lumo_gap_eV'])
(mc.RAW / 'reference_check.json').write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
