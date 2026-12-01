"""Align optimized fragments onto 5KP4 chain B and assemble the 62-atom WT cluster.

Hydroxyl H starting rotamers are set by H-bond geometry only (donor H placed toward
the designated acceptor); variant 'A' = Tyr32->Tyr57->Tyr16->ligand chain,
variant 'B' = Tyr57->Tyr32 with Tyr32 OH free. The H-only optimizations of both are
compared by electronic energy (03_hopt.py); no field value enters the choice."""
import json, sys
import numpy as np
import wb

cryst = json.loads((wb.GEO / 'crystal_5KP4_chainB_active_site.json').read_text())
H = {k: {n: np.array(v) for n, v in d.items()} for k, d in cryst['heavy_atoms'].items()}


def kabsch(P, Q):
    """Rotation R, translation t minimizing |R P + t - Q|."""
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def place(frag, target_names, target):
    sym, xyz = wb.read_xyz(wb.GEO / f'fragment_{frag}_B3LYP_6-311++Gdp.xyz')
    labels = open(wb.GEO / f'fragment_{frag}_B3LYP_6-311++Gdp.xyz').read().splitlines()[1].split()[-len(sym):]
    heavy = [i for i, s in enumerate(sym) if s != 'H']
    best = None
    for perm in target_names:
        Q = np.array([target[n] for n in perm])
        R, t = kabsch(xyz[heavy], Q)
        new = xyz @ R.T + t
        rmsd = float(np.sqrt(np.mean(np.sum((new[heavy] - Q) ** 2, 1))))
        if best is None or rmsd < best[1]:
            best = (new, rmsd, perm)
    return sym, best[0], labels, best[1], best[2]


def orient_hydroxyl(xyz, o, c, h, acceptor):
    """Choose the in-plane hydroxyl rotamer (reflection of H about the C-O axis within
    the C-O-H plane's ring plane) that minimizes H...acceptor distance."""
    a = (xyz[o] - xyz[c]); a /= np.linalg.norm(a)
    v = xyz[h] - xyz[o]
    refl = xyz[o] + 2 * (v @ a) * a - v  # mirror image of H across the C-O axis
    d0 = np.linalg.norm(xyz[h] - acceptor); d1 = np.linalg.norm(refl - acceptor)
    if d1 < d0:
        xyz[h] = refl
    return float(min(d0, d1))


def build(variant):
    tyr_order = ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ', 'OH']
    tyr_swap = ['CG', 'CD2', 'CD1', 'CE2', 'CE1', 'CZ', 'OH']
    asp_oh = cryst['asp103_protonated_oxygen']; asp_o = 'OD1' if asp_oh == 'OD2' else 'OD2'
    syms, xyzs, labs, rec = [], [], [], {}
    for name, frag, perms, key in (
            ('TYR16', 'phenol', [tyr_order, tyr_swap], 'TYR16'),
            ('TYR32', 'phenol', [tyr_order, tyr_swap], 'TYR32'),
            ('TYR57', 'phenol', [tyr_order, tyr_swap], 'TYR57'),
            ('ASP103', 'acetic_acid', [['CB', 'CG', asp_o, asp_oh]], 'ASP103'),
            ('PMINI', 'pmini', [['C1', 'O1', 'C2', 'C3', 'C4', 'C5', 'C6']], '6VW')):
        sym, xyz, labels, rmsd, perm = place(frag, perms, H[key])
        rec[name] = dict(fragment=frag, heavy_atom_rmsd_A=rmsd, mapping=perm, n_atoms=len(sym))
        syms.append(sym); xyzs.append(xyz); labs.append([f'{name}:{l}' for l in labels])
    off = np.cumsum([0] + [len(s) for s in syms])
    sym = sum(syms, []); xyz = np.vstack(xyzs); lab = sum(labs, [])
    ix = {l: i for i, l in enumerate(lab)}
    O16, H16 = ix['TYR16:OH'], ix['TYR16:HH']
    O32, H32 = ix['TYR32:OH'], ix['TYR32:HH']
    O57, H57 = ix['TYR57:OH'], ix['TYR57:HH']
    OL, CL = ix['PMINI:O1'], ix['PMINI:C1']
    O103 = [i for l, i in ix.items() if l.startswith('ASP103:') and l.endswith('_hydroxyl')][0]
    H103 = ix['ASP103:HD_syn']
    C103 = ix['ASP103:CG']
    rec['start_H_to_acceptor_A'] = {
        'TYR16->PMINI_O': orient_hydroxyl(xyz, O16, ix['TYR16:CZ'], H16, xyz[OL]),
        'ASP103->PMINI_O': orient_hydroxyl(xyz, O103, C103, H103, xyz[OL])}
    if variant == 'A':
        rec['start_H_to_acceptor_A']['TYR57->TYR16_O'] = orient_hydroxyl(xyz, O57, ix['TYR57:CZ'], H57, xyz[O16])
        rec['start_H_to_acceptor_A']['TYR32->TYR57_O'] = orient_hydroxyl(xyz, O32, ix['TYR32:CZ'], H32, xyz[O57])
    else:
        rec['start_H_to_acceptor_A']['TYR57->TYR32_O'] = orient_hydroxyl(xyz, O57, ix['TYR57:CZ'], H57, xyz[O32])
        far = 2 * xyz[O32] - xyz[O57]  # Tyr32 OH pointed away from Tyr57
        rec['start_H_to_acceptor_A']['TYR32 free (away from Tyr57)'] = orient_hydroxyl(xyz, O32, ix['TYR32:CZ'], H32, far)
    heavy = [i for i, s in enumerate(sym) if s != 'H']
    index = dict(labels=lab, heavy=heavy, fragment_offsets={n: [int(off[k]), int(off[k + 1])] for k, n in enumerate(wb.FRAGMENTS)},
                 tyr16_atoms=list(range(int(off[0]), int(off[1]))), probe_C=CL, probe_O=OL, tyr16_O=O16, tyr16_H=H16,
                 asp103_O=O103, asp103_H=H103, tyr57_O=O57, tyr57_H=H57, tyr32_O=O32, tyr32_H=H32)
    dist = lambda i, j: float(np.linalg.norm(xyz[i] - xyz[j]))
    rec['aligned_OO_A'] = {'O16-OL': dist(O16, OL), 'O103-OL': dist(O103, OL), 'O57-O16': dist(O57, O16), 'O57-O32': dist(O57, O32)}
    rec['crystal_OO_A'] = {'O16-OL': cryst['O16_OL_crystal_A'], 'O103-OL': cryst['O103_OL_crystal_A'],
                           'O57-O16': cryst['O57_O16_crystal_A'], 'O57-O32': cryst['O57_O32_crystal_A']}
    rec['composition'] = {s: sym.count(s) for s in sorted(set(sym))}
    rec['n_atoms'] = len(sym); rec['n_electrons'] = int(sum({'H': 1, 'C': 6, 'O': 8}[s] for s in sym))
    rec['charge'] = 0; rec['multiplicity'] = 1
    return sym, xyz, index, rec


if __name__ == '__main__':
    out = {}
    for v in sys.argv[1:] or ['A', 'B']:
        sym, xyz, index, rec = build(v)
        wb.write_xyz(wb.GEO / f'cluster_aligned_start_{v}.xyz', sym, xyz, f'5KP4 chain B aligned fragments, start variant {v}')
        (wb.GEO / 'cluster_index.json').write_text(json.dumps(index, indent=1))
        out[v] = rec
    (wb.GEO / 'cluster_build_record.json').write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
