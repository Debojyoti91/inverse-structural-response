"""Selected Stage-23 helpers, vendored read-only; see ADAPTATION_LOG.md.
No import of this module launches an SCF; worker authorization is checked first.
"""
import contextlib
import os
import time
from pathlib import Path
import numpy as np
BASIS, XC, DISP, GRID, CONV, CONV_GRAD, MAXCYC, MAXMEM = "aug-cc-pvdz", "b3lyp", "d3bj", 5, 1e-10, 1e-7, 200, 12000
EV = 27.211386245988
def clock():
    return time.perf_counter(), time.process_time()


class QMPoint:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def build_mol(symbols, coords, charge, spin, log=None):
    from pyscf import gto
    mol = gto.Mole()
    mol.atom = [(s, tuple(map(float, x))) for s, x in zip(symbols, coords)]
    mol.unit, mol.basis, mol.charge, mol.spin, mol.max_memory = "Angstrom", BASIS, charge, spin, MAXMEM
    mol.verbose = 4 if log else 0
    if log:
        Path(log).parent.mkdir(parents=True, exist_ok=True)
        mol.output = str(log)
    mol.build()
    return mol


def make_mf(mol, restricted: bool):
    from pyscf import dft
    mf = (dft.RKS if restricted else dft.UKS)(mol)
    mf.xc, mf.disp = XC, DISP
    mf.grids.level = GRID
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.max_memory = CONV, CONV_GRAD, MAXCYC, MAXMEM
    mf.verbose = mol.verbose
    if mol.output:
        mf.chkfile = str(Path(mol.output).with_suffix(".chk"))
    return mf


def run_scf(symbols, coords, charge, spin, restricted, dm0=None, log=None, grad=False, mom_occ=None) -> QMPoint:
    from pyscf import scf as pscf
    mol = build_mol(symbols, coords, charge, spin, log)
    mf = make_mf(mol, restricted)
    if mom_occ is not None:
        mf = pscf.addons.mom_occ(mf, mom_occ[0], mom_occ[1])
    w0, c0 = clock()
    with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
        e = float(mf.kernel(dm0=dm0))
    w1, c1 = clock()
    g = None
    if grad:
        with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
            g = np.asarray(mf.nuc_grad_method().kernel(), float).reshape(-1)
    w2, c2 = clock()
    return QMPoint(mol=mol, mf=mf, e=e, grad=g, converged=bool(mf.converged), restricted=restricted, charge=charge, spin=spin, coords=np.asarray(coords, float),
                   t_scf=w1 - w0, t_grad=w2 - w1, cpu_scf=c1 - c0, cpu_grad=c2 - c1, dm=np.asarray(mf.make_rdm1()))


def spin_C(p: QMPoint):
    """(coefficient, occupation) lists per spin channel; RKS is reported as one closed-shell channel."""
    if p.restricted:
        return [(np.asarray(p.mf.mo_coeff), np.asarray(p.mf.mo_occ))]
    return [(np.asarray(p.mf.mo_coeff[s]), np.asarray(p.mf.mo_occ[s])) for s in (0, 1)]


def s2_of(p: QMPoint) -> float:
    return 0.0 if p.restricted else float(p.mf.spin_square()[0])


def occupied_overlap(a: QMPoint, b: QMPoint) -> list[float]:
    from pyscf import gto
    cross = gto.intor_cross("int1e_ovlp", a.mol, b.mol)
    out = []
    for (ca, oa), (cb, ob) in zip(spin_C(a), spin_C(b)):
        sv = np.linalg.svd(ca[:, oa > 0].T @ cross @ cb[:, ob > 0], compute_uv=False)
        out.append(float(sv.min()))
    return out


def hole(neutral: QMPoint, cation: QMPoint) -> dict:
    """Ionised orbital: the neutral occupied MO (same geometry) most depleted in the cation beta density; index counted from the HOMO."""
    S = neutral.mol.intor("int1e_ovlp")
    cn, on = spin_C(neutral)[0]
    occ = np.where(on > 0)[0]
    cb, obeta = np.asarray(cation.mf.mo_coeff[1]), np.asarray(cation.mf.mo_occ[1])
    Pb = cb[:, obeta > 0] @ cb[:, obeta > 0].T
    n = np.array([float(cn[:, i] @ S @ Pb @ S @ cn[:, i]) for i in occ])
    order = np.argsort(n)
    k = int(occ[order[0]])
    return {"hole_mo": k, "hole_from_homo": int(occ[-1] - k), "hole_beta_population": float(n[order[0]]), "next_lowest_population": float(n[order[1]]),
            "coeff": cn[:, k]}


def hole_overlap(a_neutral: QMPoint, ha: dict, b_neutral: QMPoint, hb: dict) -> float:
    from pyscf import gto
    cross = gto.intor_cross("int1e_ovlp", a_neutral.mol, b_neutral.mol)
    return float(abs(ha["coeff"] @ cross @ hb["coeff"]))


def stability(p: QMPoint) -> dict:
    """RKS: real internal + RKS->UKS external stability; UKS: real internal stability."""
    from pyscf.scf import stability as st
    with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
        if p.restricted:
            r = st.rhf_stability(p.mf, internal=True, external=True, verbose=0, return_status=True)
            return {"internal_stable": bool(r[2]), "external_stable": bool(r[3])}
        r = st.uhf_internal(p.mf, verbose=0, return_status=True)
        return {"internal_stable": bool(r[1])}


def koopmans_cation_guess(neutral: QMPoint, k_from_homo: int = 0):
    """UKS cation guess and MOM occupation from neutral RKS orbitals with one beta electron removed from HOMO-k."""
    c, o = spin_C(neutral)[0]
    occ = np.where(o > 0)[0]
    oa = (o > 0).astype(float)
    ob = oa.copy()
    ob[occ[-1 - k_from_homo]] = 0.0
    mo = (c, c)
    dm = np.array([c[:, oa > 0] @ c[:, oa > 0].T, c[:, ob > 0] @ c[:, ob > 0].T])
    return dm, (mo, (oa, ob))
