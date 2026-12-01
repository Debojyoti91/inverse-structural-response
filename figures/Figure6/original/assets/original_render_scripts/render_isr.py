"""Probe-frozen ISR response, simplified: reference 62-atom model (polar H only), probe fixed (gold), and the actual
displacement vectors (verified tv_probe_frozen_+-5 minus reference), magnified MAG x, drawn from reference positions for
the prioritised residues only. One render per direction, identical framing; sessions/isr.pse (scenes minus5, plus5)."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pymol import cmd
from style2 import *
W, H, EM = 1800, 1900, float(os.environ.get('EM', 62))
MAG, THRESH = 15.0, 0.04
PRIORITY = ('Tyr16', 'Asp103', 'Tyr57')
POLAR_H = {'Tyr16': 'HH', 'Tyr32': 'HH', 'Tyr57': 'HH', 'Asp103': 'HD2'}   # Tyr O-H and Asp103 carboxyl H (Tyr HD2 is a ring H)

amap = json.load(open(VER / 'atom_map.json')); fr, nm, sy = amap['fragments'], amap['atom_names'], amap['symbols']
R = np.load(VER / 'reference_angstrom.npy')
D = {s: np.load(VER / f'tv_probe_frozen_{s:+d}_angstrom.npy') - R for s in (-5, 5)}
assert max(np.abs(D[s][amap['probe']]).max() for s in D) < 1e-9          # probe unchanged
assert np.abs(D[5] + D[-5]).max() < 1e-9                                   # mirror-image displacements
sel = [i for i in range(62) if fr[i] in PRIORITY and (sy[i] != 'H' or nm[i] == POLAR_H.get(fr[i])) and np.linalg.norm(D[5][i]) >= THRESH]

cmd.reinitialize(); base_style()
cmd.load(str(VER / 'reference_62atom.pdb'), 'ref62')
X = np.load(VER / 'reference_angstrom.npy')                                # full precision, keyed on serial
cmd.alter_state(1, 'ref62', '(x, y, z) = [float(c) for c in X[ID - 1]]', space={'X': X})
got = {}; cmd.iterate_state(1, 'ref62', 'got[ID] = (x, y, z)', space={'got': got})
assert max(np.abs(np.array(got[i + 1]) - X[i]).max() for i in range(62)) < 1e-5
enone_double_bonds('ref62'); cmd.hide('everything')
shown = 'ref62 and (not elem H or (resn TYR and name HH) or (resn ASP and name HD2))'
cmd.show('sticks', shown); cmd.set('stick_radius', 0.15, 'ref62'); cmd.set_bond('valence_size', 0.10, 'ref62')
color_elements('ref62 and not resn 6VW', 'k_resC'); color_elements('ref62 and resn 6VW', 'k_gold')

active_site_rotation()
tips = np.vstack([R[sel] + MAG * D[s][sel] for s in D])
apix = fit(np.vstack([cmd.get_coords(shown), tips]), W, H, 1.10)
for s, key in ((-5, 'minus'), (5, 'plus')):
    cmd.load_cgo(arrows_cgo(R, D[s], sel, MAG, PAL[key], r=0.05, head_r=0.14, head_len=0.32), f'vec_{key}5_x{int(MAG)}')

items = [(t, np.array(cmd.get_coords(f'ref62 and resi {r} and name {RING[r]}')).mean(0)) for r, t in LAB.items()]
items.append(('Probe (fixed)', np.array(cmd.get_coords('ref62 and resn 6VW and not elem H')).mean(0)))
labs = place_labels(items, np.vstack([cmd.get_coords(shown), tips]), W, H, apix, EM, prefix='lab_res', radii=(2.0, 2.6, 3.2, 3.8, 4.4))
for show, hide in (('minus', 'plus'), ('plus', 'minus')):
    cmd.enable(f'vec_{show}5_x{int(MAG)}'); cmd.disable(f'vec_{hide}5_x{int(MAG)}'); cmd.scene(f'{show}5', 'store')
    render(f'isr_{show}5', W, H)
dump('isr', {'W': W, 'H': H, 'apix': apix, 'MAG': MAG, 'THRESH_A': THRESH, 'priority': PRIORITY, 'polar_H': POLAR_H,
             'arrow_atoms': [f'{fr[i]} {nm[i]} {np.linalg.norm(D[5][i]):.3f}' for i in sel], 'labels': labs,
             'max_disp_A': float(np.linalg.norm(D[5], axis=1).max())})
cmd.scene('plus5', 'recall'); cmd.save(str(SES / 'isr.pse'))
print(len(sel), 'arrows per direction')
