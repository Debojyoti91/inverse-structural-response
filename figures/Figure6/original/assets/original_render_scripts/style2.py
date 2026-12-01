"""v2 PyMOL style/camera helpers (v1 ksi_style.py and output/ are left untouched). Run inside PyMOL's Python."""
from pathlib import Path
import json
import numpy as np
from pymol import cmd, cgo

V2 = Path(__file__).resolve().parent
ROOT = V2.parent                                   # figures_pymol
PDB_5KP4 = ROOT.parents[5] / 'sources/5KP4.pdb'
VER = ROOT / 'verified'
OUT = ROOT / 'output_v2' / 'renders'; OUT.mkdir(parents=True, exist_ok=True)
SES = ROOT / 'output_v2' / 'sessions'; SES.mkdir(parents=True, exist_ok=True)

PAL = {
    'chainA': (0.835, 0.847, 0.863),   # silver
    'chainB': (0.576, 0.651, 0.722),   # muted blue-gray
    'gold':   (0.851, 0.647, 0.169),   # ligand / probe
    'resC':   (0.243, 0.471, 0.502),   # active-site residue carbons (teal)
    'O':      (0.800, 0.243, 0.200), 'N': (0.247, 0.400, 0.710), 'H': (0.900, 0.900, 0.900),
    'hbond':  (0.30, 0.30, 0.30),
    'minus':  (0.231, 0.431, 0.647),   # -5 MV/cm
    'plus':   (0.769, 0.333, 0.227),   # +5 MV/cm
    'label':  (0.15, 0.15, 0.15),
}
RING = {'16': 'CG+CD1+CD2+CE1+CE2+CZ', '32': 'CG+CD1+CD2+CE1+CE2+CZ', '57': 'CG+CD1+CD2+CE1+CE2+CZ', '103': 'CG+OD1+OD2'}
LAB = {'16': 'Tyr16', '32': 'Tyr32', '57': 'Tyr57', '103': 'Asp103'}
ENONE = [('C1', 'O1'), ('C2', 'C3')]               # 6VW/probe double bonds (C=O 1.19/1.24 A, C=C 1.33/1.35 A)

def base_style():
    for k, v in PAL.items(): cmd.set_color(f'k_{k}', list(v))
    cmd.bg_color('white'); s = cmd.set
    s('auto_zoom', 0); s('orthoscopic', 1); s('field_of_view', 20)
    s('ray_opaque_background', 1); s('antialias', 3); s('hash_max', 400)
    s('ray_trace_mode', 1); s('ray_trace_gain', 0.0); s('ray_trace_color', 'gray50')
    # ambient-occlusion look: several weak lights, short-range decaying shadows
    s('light_count', 4); s('spec_count', 1); s('ambient', 0.42); s('direct', 0.0); s('reflect', 0.85)
    s('shininess', 12); s('specular', 0.15); s('ray_shadows', 1)
    s('ray_shadow_decay_factor', 0.1); s('ray_shadow_decay_range', 1.8)
    s('ambient_occlusion_mode', 1); s('ambient_occlusion_scale', 15); s('ambient_occlusion_smooth', 10)
    s('depth_cue', 0); s('fog', 0)
    # higher-quality, smoother cartoon (v1: sampling 14, refine 10)
    s('cartoon_fancy_helices', 0); s('cartoon_smooth_loops', 1); s('cartoon_flat_sheets', 1)
    s('cartoon_sampling', 24); s('cartoon_refine', 12); s('cartoon_refine_normals', 1); s('cartoon_smooth_cycles', 4)
    s('cartoon_loop_quality', 24); s('cartoon_oval_quality', 24); s('cartoon_power', 2); s('cartoon_power_b', 0.52)
    s('cartoon_loop_radius', 0.24); s('cartoon_oval_length', 1.35); s('cartoon_oval_width', 0.24)
    s('cartoon_rect_length', 1.4); s('cartoon_rect_width', 0.36); s('cartoon_dumbbell_length', 1.6)
    s('cartoon_highlight_color', -1); s('cartoon_discrete_colors', 0); s('cartoon_side_chain_helper', 1)
    s('stick_radius', 0.17); s('stick_quality', 24); s('sphere_quality', 4); s('stick_h_scale', 0.8)
    s('valence', 0); s('valence_mode', 1); s('valence_size', 0.11)   # bond orders shown only for 6VW/probe (enone_double_bonds)
    s('dash_gap', 0.20); s('dash_length', 0.16); s('dash_radius', 0.04); s('dash_color', 'k_hbond'); s('dash_round_ends', 1)
    s('label_font_id', 5); s('label_color', 'k_label'); s('float_labels', 0)

def color_elements(sel, carbon):
    cmd.color(carbon, f'({sel}) and elem C'); cmd.color('k_O', f'({sel}) and elem O')
    cmd.color('k_N', f'({sel}) and elem N'); cmd.color('k_H', f'({sel}) and elem H')

def enone_double_bonds(obj):
    """Bond-order annotation only (no coordinate change): C1=O1 and C2=C3 of 6VW / the truncated probe."""
    for a, b in ENONE:
        cmd.unbond(f'{obj} and resn 6VW and name {a}', f'{obj} and resn 6VW and name {b}')
        cmd.bond(f'{obj} and resn 6VW and name {a}', f'{obj} and resn 6VW and name {b}', 2)
    cmd.set_bond('valence', 1, f'{obj} and resn 6VW')

def camera(z_axis, up, origin, distance, slab=60.0):
    z = np.asarray(z_axis, float); z /= np.linalg.norm(z)
    y = np.asarray(up, float); y = y - (y @ z) * z; y /= np.linalg.norm(y); x = np.cross(y, z)
    M = np.array([x, y, z])
    cmd.set_view(list(M.flatten(order='F')) + [0.0, 0.0, -float(distance)] + list(map(float, origin)) +
                 [float(distance) - slab, float(distance) + slab, float(cmd.get_setting_float('field_of_view'))])

def fit(points, W, H, margin, slab=40):
    """Zoom/centre the current rotation so 'points' fill the W x H frame; returns Angstrom per pixel."""
    v = list(cmd.get_view()); M = np.array(v[:9]).reshape(3, 3); o = np.array(v[12:15])
    C = (np.asarray(points) - o) @ M
    span = max((C[:, 0].max() - C[:, 0].min()) / (W / H), C[:, 1].max() - C[:, 1].min()) * margin
    v[11] = -span / 2 / np.tan(np.radians(10)); v[15] = -v[11] - slab; v[16] = -v[11] + slab
    v[9] = -(C[:, 0].max() + C[:, 0].min()) / 2; v[10] = -(C[:, 1].max() + C[:, 1].min()) / 2
    cmd.set_view(v); return span / H

def active_site_rotation():
    """v1 panel b/c rotation (searched axis, carbonyl up) about the 62-atom heavy-atom centroid."""
    cmd.load(str(VER / 'reference_62atom.pdb'), '_cam'); X = np.array(cmd.get_coords('_cam and not elem H'))
    c1 = np.array(cmd.get_coords('_cam and resn 6VW and name C1'))[0]; o1 = np.array(cmd.get_coords('_cam and resn 6VW and name O1'))[0]
    cen = X.mean(0); w, Vv = np.linalg.eigh(np.cov((X - cen).T))
    z = np.array([0.798, -0.413, 0.438]); z = z if z @ Vv[:, 0] > 0 else -z
    camera(z, o1 - c1, cen, 120, slab=40); cmd.delete('_cam')

def project(xyz, W, H):
    v = cmd.get_view(); M = np.array(v[:9]).reshape(3, 3)
    c = (np.atleast_2d(xyz) - np.array(v[12:15])) @ M + np.array(v[9:12]); half = -v[11] * np.tan(np.radians(10))
    return np.c_[W / 2 + c[:, 0] / half * H / 2, H / 2 - c[:, 1] / half * H / 2]

def place_labels(items, avoid_xyz, W, H, apix, em_px, prefix='lab', radii=(1.6, 2.2, 2.8, 3.4), forward=12.0, taken=()):
    """Free-space label placement; labels become pseudoatoms (editable in the session). Returns pixel positions."""
    v = cmd.get_view(); M = np.array(v[:9]).reshape(3, 3); ex, ey, ez = M[:, 0], M[:, 1], M[:, 2]
    A = project(np.asarray(avoid_xyz), W, H); boxes = list(taken); out = []
    for k, (text, anchor) in enumerate(items):
        hw, hh = 0.30 * len(text) * em_px, 0.45 * em_px; best = None
        for r in radii:
            for t in np.linspace(0, 2 * np.pi, 36, endpoint=False):
                p = np.asarray(anchor) + r * (np.cos(t) * ex + np.sin(t) * ey); (px, py), = project(p, W, H)
                if not (hw + .03 * W < px < W - hw - .03 * W and hh + .03 * H < py < H - hh - .03 * H): continue
                dx = np.maximum(np.abs(A[:, 0] - px) - hw, 0); dy = np.maximum(np.abs(A[:, 1] - py) - hh, 0)
                clear = np.sqrt(dx ** 2 + dy ** 2).min()
                for bx, by, bw, bh in boxes: clear = min(clear, max(abs(bx - px) - hw - bw, abs(by - py) - hh - bh, 0))
                score = min(clear, 1.2 * em_px) - 0.025 * r / apix
                if best is None or score > best[0]: best = (score, p, px, py)
        _, p, px, py = best; boxes.append((px, py, hw, hh))
        nm = f'{prefix}_{k}'; cmd.pseudoatom(nm, pos=list(map(float, p + forward * ez)), label=text)
        cmd.hide('everything', nm); cmd.show('labels', nm); cmd.set('label_color', 'k_label', nm)
        out.append({'object': nm, 'text': text, 'px': float(px), 'py': float(py)})
    return out

def arrows_cgo(R, D, idx, mag, rgb, r=0.040, head_r=0.11, head_len=0.28):
    g = []
    for i in idx:
        p = R[i]; q = R[i] + mag * D[i]; v = q - p; L = np.linalg.norm(v); hl = min(head_len, 0.45 * L); m = q - v / L * hl
        g += [cgo.CYLINDER, *p, *m, r, *rgb, *rgb, cgo.CONE, *m, *q, head_r, 0.0, *rgb, *rgb, 1.0, 0.0]
    return g

def render(name, W, H):
    """White + transparent ray traces without PyMOL labels (labels are typeset in matplotlib; kept in sessions)."""
    cmd.hide('labels', 'lab_*')
    for bg, op in (('white', 1), ('transparent', 0)):
        cmd.set('ray_opaque_background', op); cmd.png(str(OUT / f'{name}_{bg}.png'), width=W, height=H, dpi=600, ray=1)
    cmd.set('ray_opaque_background', 1); cmd.show('labels', 'lab_*'); cmd.set('label_size', 14)

def dump(name, meta): json.dump(meta, open(OUT / f'{name}_meta.json', 'w'), indent=1)
