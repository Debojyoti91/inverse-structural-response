"""Full KSI dimer (5KP4) and an active-site close-up with the SAME rotation, so the close-up frame maps exactly onto
a rectangle in the full view (used for the outline + connectors). Session: sessions/protein.pse (scenes full, closeup)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pymol import cmd
from style2 import *
WF, HF = 3600, 3000            # full view
WC, HC = 2400, 2400            # close-up
EMF, EMC = float(os.environ.get('EMF', 40)), float(os.environ.get('EMC', 62))   # label em (px) in each render

cmd.reinitialize(); base_style()
cmd.load(str(PDB_5KP4), 'ksi_5KP4'); cmd.remove('ksi_5KP4 and not alt +A'); cmd.alter('ksi_5KP4', 'alt=""')
cmd.remove('ksi_5KP4 and solvent'); cmd.hide('everything')
cmd.select('lig', 'ksi_5KP4 and chain B and resn 6VW and resi 201')
cmd.select('site', 'ksi_5KP4 and chain B and resi 16+32+57+103 and not name N+C+O')
enone_double_bonds('ksi_5KP4')
cmd.show('cartoon', 'ksi_5KP4 and polymer')
cmd.set('cartoon_color', 'k_chainA', 'ksi_5KP4 and chain A'); cmd.set('cartoon_color', 'k_chainB', 'ksi_5KP4 and chain B')
cmd.show('sticks', 'lig or site'); color_elements('site', 'k_resC'); color_elements('lig', 'k_gold')
cmd.set('stick_radius', 0.30, 'ksi_5KP4'); cmd.set_bond('valence_size', 0.16, 'lig')

# rotation identical to v1 panel a (pocket-opening direction, chains side by side)
CA = np.array(cmd.get_coords('ksi_5KP4 and polymer and name CA'))
A = np.array(cmd.get_coords('ksi_5KP4 and chain A and polymer')); B = np.array(cmd.get_coords('ksi_5KP4 and chain B and polymer'))
u = np.array([0.426, -0.882, -0.202]); u /= np.linalg.norm(u); up = np.cross(u, B.mean(0) - A.mean(0))
site_c = np.array(cmd.get_coords('site or lig')).mean(0)
front = []
cmd.iterate_state(1, 'ksi_5KP4 and chain B and polymer and name CA', 'front.append((resi, x, y, z))', space={'front': front})
occ = [r for r, *p in front if (np.array(p) - site_c) @ u > 3.0 and np.linalg.norm((np.array(p) - site_c) - ((np.array(p) - site_c) @ u) * u) < 9.0]

# ---- close-up: same rotation, centred on residues + ligand
camera(u, up, site_c, 120, slab=60)
X = np.array(cmd.get_coords('site or lig')); apc = fit(X, WC, HC, 1.18, slab=60)
cmd.set('cartoon_transparency', 0.72, 'ksi_5KP4 and chain B'); cmd.hide('cartoon', 'ksi_5KP4 and chain A')
cmd.set('stick_radius', 0.20, 'ksi_5KP4'); cmd.set_bond('valence_size', 0.11, 'lig')
for k, (r1, a1, r2, a2) in enumerate([('16', 'OH', '201', 'O1'), ('103', 'OD2', '201', 'O1'), ('57', 'OH', '16', 'OH'), ('32', 'OH', '57', 'OH')]):
    cmd.distance(f'oo_{k + 1}', f'ksi_5KP4 and chain B and resi {r1} and name {a1}', f'ksi_5KP4 and chain B and resi {r2} and name {a2}')
    cmd.hide('labels', f'oo_{k + 1}')
v = cmd.get_view(); M = np.array(v[:9]).reshape(3, 3); o = np.array(v[12:15]); half = -v[11] * np.tan(np.radians(10))
corners = [o + M @ (np.array([sx * half * WC / HC, sy * half, 0.0]) - np.array([v[9], v[10], 0.0])) for sx, sy in ((-1, 1), (1, 1), (1, -1), (-1, -1))]
items = [(t, np.array(cmd.get_coords(f'site and resi {r} and name {RING[r]}')).mean(0)) for r, t in LAB.items()]
labc = place_labels(items, np.array(cmd.get_coords('site or lig')), WC, HC, apc, EMC, prefix='lab_close')
# the elongated steroid needs a wider search radius than ring-centred residue labels
labc += place_labels([('19-Nortestosterone', np.array(cmd.get_coords('lig')).mean(0))], np.array(cmd.get_coords('site or lig')),
                     WC, HC, apc, EMC, prefix='lab_close_lig', radii=(4.5, 5.5, 6.5, 7.5),
                     taken=[(L['px'], L['py'], 0.30 * len(L['text']) * EMC, 0.45 * EMC) for L in labc])
cmd.scene('closeup', 'store', view=1)
render('protein_closeup', WC, HC)
view_close = cmd.get_view()

# ---- full view
for k in range(1, 5): cmd.disable(f'oo_{k}')
cmd.disable('lab_close_*')
cmd.set('cartoon_transparency', 0.0, 'ksi_5KP4 and polymer'); cmd.show('cartoon', 'ksi_5KP4 and polymer')   # atom-level reset
if occ: cmd.set('cartoon_transparency', 0.55, 'ksi_5KP4 and chain B and resi ' + '+'.join(occ))
cmd.set('stick_radius', 0.30, 'ksi_5KP4'); cmd.set_bond('valence_size', 0.16, 'lig')
camera(u, up, CA.mean(0), 220, slab=80); apf = fit(CA, WF, HF, 1.10, slab=80)
rect = project(np.array(corners), WF, HF).tolist()
cmd.scene('full', 'store')
render('protein_full', WF, HF)
P = lambda s: project(np.array(cmd.get_coords(s)), WF, HF)
dump('protein', {'full': {'W': WF, 'H': HF, 'apix': apf, 'closeup_rect_px': rect,
                          'chainA_px': P('ksi_5KP4 and chain A and name CA').tolist(), 'chainB_px': P('ksi_5KP4 and chain B and name CA').tolist(),
                          'transparent_chainB_residues': occ},
                 'closeup': {'W': WC, 'H': HC, 'apix': apc, 'labels': labc}})
cmd.enable('lab_close_*'); cmd.save(str(SES / 'protein.pse'))
print('closeup rect in full view (px):', np.round(rect, 0).tolist())
