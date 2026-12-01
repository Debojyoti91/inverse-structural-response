"""Core definitions for the minimum-energy ISR validation.

Reuses (read-only) the Wu-Boxer benchmark conventions in ../../KSI_ISR_Wu_Boxer_Table_S5_Benchmark:
B3LYPG/6-31G(d,p) (Cartesian d), no density fitting, DFT grid level 4, MK Coulomb field of the
Tyr16 and Asp103 hydroxyl O,H averaged over the probe C and O nuclei, projected on C->O.

Allowed structural subspace S (probe fixed; defined before any optimization):
  Tyr16 : 3 rigid translations, 3 rigid rotations about its crystal C-beta anchor, 3 Cartesian H16
  Asp103: translation along O_L->O103, 3 rotations about its C-beta (methyl C), 3 Cartesian H103
  Tyr57 : translation along O16->O57, 3 rotations about crystal C-beta, 3 Cartesian H57
  Tyr32 : translation along O57->O32, 3 rotations about crystal C-beta, 3 Cartesian H32
  -> 30 coordinates. Rings, C-O bonds and all other internal coordinates are rigid.
"""
import json, os, sys, time
from pathlib import Path
import numpy as np

ME = Path(__file__).resolve().parents[1]
WB = ME.parent / 'KSI_ISR_Wu_Boxer_Table_S5_Benchmark'
sys.path.insert(0, str(WB / 'scripts'))
import wb  # noqa: E402  (read-only conventions)
from pyscf import gto, df, lib  # noqa: E402
from pyscf.lib import pack_tril  # noqa: E402

RAW, GEO, CHG, TAB = ME / 'raw', ME / 'geometries', ME / 'charges', ME / 'tables'
for d in (RAW, GEO, CHG, TAB):
    d.mkdir(exist_ok=True)
ANG = wb.ANG_PER_BOHR
IDX = wb.load_index()
CRYST = json.loads((wb.GEO / 'crystal_5KP4_chainB_active_site.json').read_text())
RES = ['TYR16', 'ASP103', 'TYR57', 'TYR32']


def frag_atoms(name):
    a, b = IDX['fragment_offsets'][name]
    return list(range(a, b))


def unit(v):
    return v / np.linalg.norm(v)


def pivots():
    H = CRYST['heavy_atoms']
    return {'TYR16': np.array(H['TYR16']['CB']), 'TYR57': np.array(H['TYR57']['CB']),
            'TYR32': np.array(H['TYR32']['CB']), 'ASP103': None}


def hb_axes(x):
    O = lambda k: x[IDX[k]]
    return {'TYR16': unit(O('tyr16_O') - O('probe_O')), 'ASP103': unit(O('asp103_O') - O('probe_O')),
            'TYR57': unit(O('tyr57_O') - O('tyr16_O')), 'TYR32': unit(O('tyr32_O') - O('tyr57_O'))}


def donor_H(name):
    return {'TYR16': IDX['tyr16_H'], 'ASP103': IDX['asp103_H'], 'TYR57': IDX['tyr57_H'], 'TYR32': IDX['tyr32_H']}[name]


def asp_pivot(x):
    return x[[i for i, l in enumerate(IDX['labels']) if l == 'ASP103:CB_methyl'][0]]


class Subspace:
    """Nonlinear map q -> x(q) about a base geometry x0 (used for optimization) and its
    tangent basis B = dx/dq at q = 0 (used for Hessians/ISR). Coordinate units: translations
    and H moves in A per atom; rotations scaled so one unit = 1 A RMS displacement of the
    fragment's atoms about the pivot (A-equivalent)."""

    def __init__(self, x0, axes=None):
        self.x0 = np.array(x0, float); self.n = len(x0)
        self.axes = axes if axes is not None else hb_axes(self.x0)
        piv = pivots(); piv['ASP103'] = asp_pivot(self.x0)
        self.piv = piv
        self.labels, self.spec = [], []
        for r in RES:
            if r == 'TYR16':
                for k, e in enumerate(np.eye(3)):
                    self.labels.append(f'{r}:T{"xyz"[k]}'); self.spec.append(('T', r, e))
            else:
                self.labels.append(f'{r}:T_hbond'); self.spec.append(('T', r, self.axes[r]))
            at = frag_atoms(r)
            rr = np.sqrt(np.mean(np.sum((self.x0[at] - piv[r]) ** 2, 1)))
            for k, e in enumerate(np.eye(3)):
                self.labels.append(f'{r}:R{"xyz"[k]}'); self.spec.append(('R', r, e, rr))
            for k, e in enumerate(np.eye(3)):
                self.labels.append(f'{r}:H{"xyz"[k]}'); self.spec.append(('H', r, e))
        self.m = len(self.spec)

    def x(self, q):
        """Nonlinear: rigid rotation (Rodrigues) about pivot + translation per residue, then H offsets."""
        x = self.x0.copy()
        for r in RES:
            at = frag_atoms(r)
            w = np.zeros(3); t = np.zeros(3)
            for qi, sp in zip(q, self.spec):
                if sp[1] != r:
                    continue
                if sp[0] == 'T':
                    t += qi * sp[2]
                elif sp[0] == 'R':
                    w += qi / sp[3] * sp[2]
            th = np.linalg.norm(w)
            if th > 0:
                k = w / th; K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
                Rm = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
                x[at] = (x[at] - self.piv[r]) @ Rm.T + self.piv[r]
            x[at] += t
        for qi, sp in zip(q, self.spec):
            if sp[0] == 'H':
                x[donor_H(sp[1])] += qi * sp[2]
        return x

    def jacobian(self, q, h=1e-5):
        J = np.zeros((3 * self.n, self.m))
        for i in range(self.m):
            e = np.zeros(self.m); e[i] = h
            J[:, i] = ((self.x(q + e) - self.x(q - e)) / (2 * h)).ravel()
        return J

    def tangent(self):
        return self.jacobian(np.zeros(self.m))


# ------------------------------------------------------------------ electronic structure
def mol_at(x):
    return wb.cluster_mol(*symx(x))


SYM = wb.read_xyz(wb.GEO / 'cluster_reference.xyz')[0]


def symx(x):
    return SYM, x


def scf_grad(x, dm0=None, log=None, conv_tol=1e-11, grad=True):
    """SCF (Gaussian-equivalent B3LYP/6-31G(d,p), grid level 4) and analytic gradient
    including DFT grid response (Eh/A)."""
    mol = wb.cluster_mol(SYM, x)
    mf = wb.make_rks(mol, conv_tol=conv_tol)
    if log:
        mf.verbose = 4; mf.stdout = open(log, 'w')
    t = time.perf_counter()
    mf.kernel(dm0=dm0)
    if not mf.converged:
        raise RuntimeError('SCF not converged')
    t_scf = time.perf_counter() - t
    out = dict(energy_Eh=float(mf.e_tot), cycles=int(mf.cycles), scf_seconds=t_scf,
               orbital_gradient_norm=float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ))),
               homo_lumo_gap_eV=float((mf.mo_energy[mf.mo_occ == 0].min() - mf.mo_energy[mf.mo_occ > 0].max()) * 27.211386))
    G = None
    if grad:
        t = time.perf_counter()
        gm = mf.nuc_grad_method(); gm.grid_response = True
        gm.verbose = 0
        G = gm.kernel() / ANG  # Eh/bohr -> Eh/A
        out['grad_seconds'] = time.perf_counter() - t
    if log:
        mf.stdout.close(); mf.stdout = sys.stdout; mf.verbose = 0; mol.stdout = sys.stdout
    return mf, out, G


def esp(mol, dm, pts, chunk=1000):
    P = np.asarray(pts) / ANG
    dmp = pack_tril(dm + dm.T - np.diag(np.diag(dm)))
    vel = np.empty(len(P))
    for i0 in range(0, len(P), chunk):
        fm = gto.fakemol_for_charges(P[i0:i0 + chunk]); fm.cart = True
        vel[i0:i0 + chunk] = dmp @ df.incore.aux_e2(mol, fm, intor='int3c2e', aosym='s2ij')
    Z = mol.atom_charges(); R = mol.atom_coords()
    return (Z[None] / np.linalg.norm(P[:, None] - R[None], axis=2)).sum(1) - vel


def field_row(x, mol, dm, dens, seed):
    """One MK fit + Coulomb field (validated Wu-Boxer observable)."""
    t = time.perf_counter()
    pts = wb.mk_grid(SYM, x, dens, seed=seed)
    q, fit = wb.mk_fit(SYM, x, pts, esp(mol, dm, pts))
    r = dict(density=dens, seed=-1 if seed is None else seed, **fit)
    C, O = IDX['probe_C'], IDX['probe_O']
    r['F16'] = wb.field_from_charges(q, x, [IDX['tyr16_O'], IDX['tyr16_H']], C, O, 'CO_average')
    r['F103'] = wb.field_from_charges(q, x, [IDX['asp103_O'], IDX['asp103_H']], C, O, 'CO_average')
    r['Ftot'] = r['F16'] + r['F103']
    r.update(q_O16=float(q[IDX['tyr16_O']]), q_H16=float(q[IDX['tyr16_H']]),
             q_O103=float(q[IDX['asp103_O']]), q_H103=float(q[IDX['asp103_H']]), seconds=time.perf_counter() - t)
    return r, q


def seeds(n):
    return [None] + list(range(1, n))


def hbond_geometry(x):
    out = {}
    pairs = {'Tyr16->probe': ('tyr16_O', 'tyr16_H', 'probe_O'), 'Asp103->probe': ('asp103_O', 'asp103_H', 'probe_O'),
             'Tyr57->Tyr16': ('tyr57_O', 'tyr57_H', 'tyr16_O'), 'Tyr32->Tyr57': ('tyr32_O', 'tyr32_H', 'tyr57_O')}
    for k, (o, h, a) in pairs.items():
        O, Hh, A = x[IDX[o]], x[IDX[h]], x[IDX[a]]
        v1, v2 = O - Hh, A - Hh
        out[k] = dict(O_H=float(np.linalg.norm(Hh - O)), H_A=float(np.linalg.norm(A - Hh)), O_A=float(np.linalg.norm(A - O)),
                      angle=float(np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))))
    return out
