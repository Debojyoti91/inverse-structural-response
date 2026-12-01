"""Extract 5KP4 chain B active-site heavy atoms, build capped fragments, and optimize
phenol, acetic acid and Pmini (2-cyclohexen-1-one) in isolation at
B3LYP/6-311++G(d,p) (SI p. S5: '6-311G++(d,p)', read as 6-311++G(d,p))."""
import json, sys
import numpy as np
from pyscf.geomopt.geometric_solver import optimize
import wb

PDB = wb.SRC / '5KP4.pdb'
CHAIN = 'B'  # Table S3 footnote: chain b is WT bound to 19NT


def read_pdb():
    A = {}
    for l in open(PDB):
        if l[:6] in ('ATOM  ', 'HETATM') and l[21] == CHAIN and l[16] in ' A':
            A[(l[17:20], int(l[22:26]), l[12:16].strip())] = np.array(
                [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return A


def unit(v):
    return v / np.linalg.norm(v)


def h_sp2(x, n1, n2, d=1.08):
    return x + d * unit(2 * x - n1 - n2)


def h_tet2(x, n1, n2, d=1.09):
    b = unit(2 * x - n1 - n2); p = unit(np.cross(n1 - x, n2 - x))
    t = np.radians(109.5) / 2
    return [x + d * (np.cos(t) * b + s * np.sin(t) * p) for s in (1, -1)]


def h_tet3(x, n1, ref, d=1.09, phase=0.0):
    a = unit(x - n1); p = unit(np.cross(a, ref - n1)); q = np.cross(a, p)
    th = np.radians(180 - 109.5)
    out = []
    for k in range(3):
        ph = 2 * np.pi * k / 3 + phase
        out.append(x + d * (np.cos(th) * a + np.sin(th) * (np.cos(ph) * q + np.sin(ph) * p)))
    return out


def h_oh(o, c, plane_atom, d=0.97, ang=109.0):
    """In-plane hydroxyl H on O bonded to C, cis to plane_atom about the C-O bond."""
    a = unit(o - c); w = plane_atom - c; w = unit(w - (w @ a) * a)
    th = np.radians(180 - ang)
    return o + d * (np.cos(th) * a + np.sin(th) * w)


def phenol(A, r):
    g = lambda n: A[('TYR', r, n)]
    heavy = ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ', 'OH']
    sym = ['C'] * 6 + ['O']; xyz = [g(n) for n in heavy]
    sym += ['H']; xyz += [g('CG') + 1.08 * unit(g('CB') - g('CG'))]  # cap replaces CB
    for c, a, b in (('CD1', 'CG', 'CE1'), ('CD2', 'CG', 'CE2'), ('CE1', 'CD1', 'CZ'), ('CE2', 'CD2', 'CZ')):
        sym += ['H']; xyz += [h_sp2(g(c), g(a), g(b))]
    sym += ['H']; xyz += [h_oh(g('OH'), g('CZ'), g('CE1'))]
    labels = heavy + ['HG_cap', 'HD1', 'HD2', 'HE1', 'HE2', 'HH']
    return sym, np.array(xyz), labels


def acetic(A, oh_name, o_name):
    g = lambda n: A[('ASP', 103, n)]
    sym = ['C', 'C', 'O', 'O']; xyz = [g('CB'), g('CG'), g(o_name), g(oh_name)]
    labels = ['CB_methyl', 'CG', o_name + '_carbonyl', oh_name + '_hydroxyl']
    # 60 deg methyl phase: the 0 deg start converged to the methyl-rotor saddle (1 imaginary mode)
    for k, h in enumerate(h_tet3(g('CB'), g('CG'), g(o_name), phase=np.pi / 3)):
        sym.append('H'); xyz.append(h); labels.append(f'HB{k+1}')
    sym.append('H'); xyz.append(h_oh(g(oh_name), g('CG'), g(o_name))); labels.append('HD_syn')
    return sym, np.array(xyz), labels


def pmini(A):
    g = lambda n: A[('6VW', 201, n)]
    # 6VW ring C1(=O1)-C2-C3=..: verified ring C1-C2-C3-C4-C5-C6 below; C3 bonded to
    # C10 (B ring) and C4 bonded to C13 (B ring): those bonds are capped with H.
    heavy = ['C1', 'O1', 'C2', 'C3', 'C4', 'C5', 'C6']
    sym = ['C', 'O', 'C', 'C', 'C', 'C', 'C']; xyz = [g(n) for n in heavy]; labels = list(heavy)
    sym.append('H'); xyz.append(h_sp2(g('C2'), g('C1'), g('C3'))); labels.append('H2')
    sym.append('H'); xyz.append(g('C3') + 1.08 * unit(g('C10') - g('C3'))); labels.append('H3_cap')
    for c, a, b in (('C4', 'C3', 'C5'), ('C5', 'C4', 'C6'), ('C6', 'C5', 'C1')):
        for k, h in enumerate(h_tet2(g(c), g(a), g(b))):
            sym.append('H'); xyz.append(h); labels.append(f'H{c[1:]}{"ab"[k]}')
    return sym, np.array(xyz), labels


def ring_check(A):
    g = lambda n: A[('6VW', 201, n)]
    ring = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6']
    bonds = {f'{a}-{b}': float(np.linalg.norm(g(a) - g(b))) for a, b in zip(ring, ring[1:] + ring[:1])}
    bonds.update({'C1-O1': float(np.linalg.norm(g('C1') - g('O1'))),
                  'C3-C10': float(np.linalg.norm(g('C3') - g('C10'))),
                  'C4-C13': float(np.linalg.norm(g('C4') - g('C13')))})
    return bonds


if __name__ == '__main__':
    A = read_pdb()
    oL = A[('6VW', 201, 'O1')]
    dOD = {n: float(np.linalg.norm(A[('ASP', 103, n)] - oL)) for n in ('OD1', 'OD2')}
    oh_name = min(dOD, key=dOD.get); o_name = 'OD1' if oh_name == 'OD2' else 'OD2'
    crystal = {'pdb': '5KP4', 'chain': CHAIN, 'pdb_sha256': wb.sha(PDB),
               'pmini_ring_bonds_A': ring_check(A), 'asp103_O_to_ligand_O_A': dOD,
               'asp103_protonated_oxygen': oh_name,
               'O16_OL_crystal_A': float(np.linalg.norm(A[('TYR', 16, 'OH')] - oL)),
               'O57_O16_crystal_A': float(np.linalg.norm(A[('TYR', 57, 'OH')] - A[('TYR', 16, 'OH')])),
               'O57_O32_crystal_A': float(np.linalg.norm(A[('TYR', 57, 'OH')] - A[('TYR', 32, 'OH')])),
               'O103_OL_crystal_A': dOD[oh_name]}
    frags = {'phenol': phenol(A, 16), 'acetic_acid': acetic(A, oh_name, o_name), 'pmini': pmini(A)}
    crystal['heavy_atoms'] = {}
    for r in (16, 32, 57):
        crystal['heavy_atoms'][f'TYR{r}'] = {n: A[('TYR', r, n)].tolist() for n in ['CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ', 'OH']}
    crystal['heavy_atoms']['ASP103'] = {n: A[('ASP', 103, n)].tolist() for n in ['CB', 'CG', 'OD1', 'OD2']}
    crystal['heavy_atoms']['6VW'] = {n: A[('6VW', 201, n)].tolist() for n in ['C1', 'O1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C10', 'C13']}
    (wb.GEO / 'crystal_5KP4_chainB_active_site.json').write_text(json.dumps(crystal, indent=1))
    print(json.dumps({k: v for k, v in crystal.items() if k != 'heavy_atoms'}, indent=1))
    which = sys.argv[1:] or list(frags)
    for name in which:
        sym, xyz, labels = frags[name]
        wb.write_xyz(wb.GEO / f'fragment_{name}_initial.xyz', sym, xyz, 'capped from 5KP4 chain B ' + ' '.join(labels))
        mol = wb.make_mol(sym, xyz, '6-311++g(d,p)', cart=False)
        mf = wb.make_rks(mol, conv_tol=1e-10)
        mf.verbose = 4; mf.stdout = open(wb.RAW / f'fragment_{name}_opt_scf.log', 'w')
        conv = {'convergence_energy': 1e-6, 'convergence_grms': 3e-4, 'convergence_gmax': 4.5e-4,
                'convergence_drms': 1.2e-3, 'convergence_dmax': 1.8e-3}  # Gaussian-like defaults
        mol_eq = optimize(mf, maxsteps=200, prefix=str(wb.RAW / f'fragment_{name}_geomeTRIC'), **conv)
        mf2 = wb.make_rks(mol_eq); mf2.kernel()
        from pyscf import hessian as _h  # noqa: F401  (frequency check below)
        g = mf2.nuc_grad_method().kernel()
        xyz_eq = mol_eq.atom_coords(unit='Angstrom')
        wb.write_xyz(wb.GEO / f'fragment_{name}_B3LYP_6-311++Gdp.xyz', sym, xyz_eq,
                     f'B3LYPG/6-311++G(d,p) 5D optimized; E={mf2.e_tot:.10f} Eh ' + ' '.join(labels))
        h = mf2.Hessian().kernel()
        from pyscf.hessian import thermo
        fr = thermo.harmonic_analysis(mol_eq, h)['freq_wavenumber']
        rec = dict(fragment=name, energy_Eh=float(mf2.e_tot), max_grad_Eh_bohr=float(np.abs(g).max()),
                   lowest_freqs_cm1=[float(np.real(x)) if np.isreal(x) else -float(np.abs(x)) for x in fr[:6]],
                   n_imag=int(np.sum(np.iscomplex(fr) | (np.real(fr) < 0))), labels=labels)
        (wb.GEO / f'fragment_{name}_opt.json').write_text(json.dumps(rec, indent=1))
        print(json.dumps(rec))
