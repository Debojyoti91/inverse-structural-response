"""Shared definitions for the Wu-Boxer Table S5 benchmark.

Conventions follow Gaussian09 defaults where the SI names a Gaussian09 method:
B3LYP -> PySCF 'B3LYPG' (VWN3/RPA correlation, as in Gaussian), 6-31G(d,p) with
Cartesian (6D) d shells (Gaussian default for 6-31G*), 6-311++G(d,p) with
spherical (5D) d shells (Gaussian default for 6-311G*). No density fitting.
"""
import hashlib, json, os, time
from pathlib import Path
import numpy as np
from pyscf import gto, dft, lib

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'sources'
GEO = ROOT / 'geometries'
RAW = ROOT / 'raw'
ESP = ROOT / 'esp_charges'
for d in (GEO, RAW, ESP):
    d.mkdir(exist_ok=True)
NTHREADS = int(os.environ.get('WB_THREADS', '16'))
lib.num_threads(NTHREADS)

ANG_PER_BOHR = lib.param.BOHR  # 0.52917721...
KE_MVCM = 14.3996454784 * 100.0  # e/A^2 -> V/A (14.39965) -> MV/cm (x100)

# Cluster layout (fixed order, 62 atoms): Tyr16, Tyr32, Tyr57, Asp103, Pmini
FRAGMENTS = ['TYR16', 'TYR32', 'TYR57', 'ASP103', 'PMINI']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_xyz(path, sym, xyz, comment=''):
    with open(path, 'w') as f:
        f.write(f'{len(sym)}\n{comment}\n')
        for s, r in zip(sym, xyz):
            f.write(f'{s:2s} {r[0]:16.10f} {r[1]:16.10f} {r[2]:16.10f}\n')


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    sym, xyz = [], []
    for l in lines[2:2 + n]:
        p = l.split()
        sym.append(p[0]); xyz.append([float(v) for v in p[1:4]])
    return sym, np.array(xyz)


def make_mol(sym, xyz, basis, cart, charge=0, spin=0):
    return gto.M(atom=list(zip(sym, xyz)), unit='Angstrom', basis=basis, cart=cart,
                 charge=charge, spin=spin, verbose=0, max_memory=60000)


def make_rks(mol, conv_tol=1e-10):
    mf = dft.RKS(mol)
    mf.xc = 'b3lypg'
    mf.grids.level = 4
    mf.conv_tol = conv_tol
    mf.conv_tol_grad = np.sqrt(conv_tol) * 0.1
    mf.max_cycle = 200
    return mf


def cluster_mol(sym, xyz):
    return make_mol(sym, xyz, '6-31g(d,p)', cart=True)


def run_scf(sym, xyz, dm0=None, log=None):
    mol = cluster_mol(sym, xyz)
    mf = make_rks(mol)
    if log:
        mf.verbose = 4; mf.stdout = open(log, 'w')
    t = time.perf_counter()
    mf.kernel(dm0=dm0)
    if not mf.converged:
        raise RuntimeError('SCF not converged')
    g = np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ))
    info = dict(energy_Eh=float(mf.e_tot), converged=bool(mf.converged), cycles=int(mf.cycles),
                orbital_gradient_norm=float(g), seconds=time.perf_counter() - t,
                nao=int(mol.nao), cart=bool(mol.cart), xc=mf.xc, grid_level=mf.grids.level,
                conv_tol=mf.conv_tol)
    if log:
        mf.stdout.close()
        import sys as _sys
        mf.stdout = _sys.stdout; mf.verbose = 0; mf.mol.stdout = _sys.stdout
    return mf, info


# ---------------------------------------------------------------- MK ESP fit
# Merz-Kollman radii (Singh & Kollman, J. Comput. Chem. 5, 129 (1984)), Angstrom,
# as used by Gaussian Pop=MK; layers at 1.4, 1.6, 1.8, 2.0 x radius.
MK_RADII = {'H': 1.20, 'C': 1.50, 'N': 1.50, 'O': 1.40}
MK_LAYERS = (1.4, 1.6, 1.8, 2.0)


def unit_sphere(n):
    """Deterministic quasi-uniform Fibonacci points on the unit sphere."""
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    r = np.sqrt(1 - z * z)
    phi = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[r * np.cos(phi), r * np.sin(phi), z]


def rotation(seed):
    if seed is None:
        return np.eye(3)
    q, rr = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    return q * np.sign(np.diag(rr))


def mk_grid(sym, xyz, density=1.0, layers=MK_LAYERS, seed=None):
    """MK surface points (Angstrom): each atom's sphere at scale*R_MK, density
    points per A^2, keeping points outside every atom's sphere of the same layer."""
    R = np.array([MK_RADII[s] for s in sym])
    rot = rotation(seed)
    pts = []
    for sc in layers:
        rad = sc * R
        for a in range(len(sym)):
            n = max(int(round(4 * np.pi * rad[a] ** 2 * density)), 1)
            p = xyz[a] + rad[a] * unit_sphere(n) @ rot.T
            d = np.linalg.norm(p[:, None, :] - xyz[None], axis=2)
            keep = np.all(d >= rad[None, :] - 1e-10, axis=1)
            pts.append(p[keep])
    return np.vstack(pts)


def esp_at(mol, dm, pts_ang, chunk=300):
    """Molecular electrostatic potential (a.u.) at points given in Angstrom."""
    pts = np.asarray(pts_ang) / ANG_PER_BOHR
    Z = mol.atom_charges(); Rn = mol.atom_coords()
    vnuc = (Z[None] / np.linalg.norm(pts[:, None] - Rn[None], axis=2)).sum(1)
    vel = np.empty(len(pts))
    for i0 in range(0, len(pts), chunk):
        ints = mol.intor('int1e_grids', grids=pts[i0:i0 + chunk])
        vel[i0:i0 + chunk] = np.einsum('gij,ij->g', ints, dm)
    return vnuc - vel


def mk_fit(sym, xyz, pts_ang, vesp, total_charge=0.0):
    """Least-squares point charges reproducing vesp (a.u.) under a total-charge
    constraint only (Gaussian Pop=MK default; no dipole constraint)."""
    pts = pts_ang / ANG_PER_BOHR; R = xyz / ANG_PER_BOHR
    A = 1.0 / np.linalg.norm(pts[:, None] - R[None], axis=2)
    n = len(sym)
    M = np.zeros((n + 1, n + 1)); b = np.zeros(n + 1)
    M[:n, :n] = A.T @ A; M[:n, n] = M[n, :n] = 1.0
    b[:n] = A.T @ vesp; b[n] = total_charge
    q = np.linalg.solve(M, b)[:n]
    resid = A @ q - vesp
    return q, dict(rms_au=float(np.sqrt(np.mean(resid ** 2))),
                   rrms=float(np.sqrt(np.sum(resid ** 2) / np.sum(vesp ** 2))),
                   npts=int(len(pts)))


# ---------------------------------------------------------------- observable
def field_from_charges(q, xyz, src_idx, C_idx, O_idx, position='CO_average'):
    """Coulomb field (MV/cm) from point charges src_idx projected on the C->O unit
    vector of the probe carbonyl. position: 'CO_average' (mean of fields at the C and
    O nuclei, as Gaussian prop=efg reports fields at nuclei), 'midpoint', 'O', 'C'."""
    u = xyz[O_idx] - xyz[C_idx]; u /= np.linalg.norm(u)

    def E(at):
        e = np.zeros(3)
        for i in src_idx:
            d = at - xyz[i]
            e += q[i] * d / np.linalg.norm(d) ** 3
        return KE_MVCM * e

    if position == 'CO_average':
        e = 0.5 * (E(xyz[C_idx]) + E(xyz[O_idx]))
    elif position == 'midpoint':
        e = E(0.5 * (xyz[C_idx] + xyz[O_idx]))
    elif position == 'O':
        e = E(xyz[O_idx])
    elif position == 'C':
        e = E(xyz[C_idx])
    return float(e @ u)


def load_index():
    return json.loads((GEO / 'cluster_index.json').read_text())


def observable(sym, xyz, mf, density, seed=None, positions=('CO_average',), tag=None):
    """Full published observable: SCF density -> MK grid ESP -> constrained fit ->
    Coulomb field from O,H of Tyr16 hydroxyl and Asp103 hydroxyl on probe C=O."""
    idx = load_index()
    dm = mf.make_rdm1()
    pts = mk_grid(sym, xyz, density, seed=seed)
    v = esp_at(mf.mol, dm, pts)
    q, fit = mk_fit(sym, xyz, pts, v)
    C, O = idx['probe_C'], idx['probe_O']
    out = dict(density_pts_per_A2=density, seed=seed, **fit,
               q_O16=float(q[idx['tyr16_O']]), q_H16=float(q[idx['tyr16_H']]),
               q_O103=float(q[idx['asp103_O']]), q_H103=float(q[idx['asp103_H']]),
               total_charge=float(q.sum()))
    for p in positions:
        f16 = field_from_charges(q, xyz, [idx['tyr16_O'], idx['tyr16_H']], C, O, p)
        f103 = field_from_charges(q, xyz, [idx['asp103_O'], idx['asp103_H']], C, O, p)
        out[f'F16_{p}'] = f16; out[f'F103_{p}'] = f103; out[f'Ftot_{p}'] = f16 + f103
    if tag:
        np.savez(ESP / f'{tag}_d{density:g}_s{seed}.npz', q=q, sym=np.array(sym), xyz=xyz,
                 npts=len(pts))
    return out
