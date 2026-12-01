"""QM backends.

FrozenBackend calls the frozen Stage-30 G0 functions (verbatim Stage-27 copies: mol_rks, single_point, stability_lgeo) and the verbatim
Stage-28 hessian_thermo / qrrho_dG from stage30/p4/code/p4.py. The only generalisation is the geomeTRIC constraint line, so that a
second family can clamp its own actuator (any angle or distance). For the triazine actuator (atoms 0,1,2, angle) the constraint text is
byte-identical to stage30/g0/code/g0.py (tested).

MockBackend returns deterministic synthetic results with the same record layout, for dry runs and tests only. It never touches PySCF."""
from __future__ import annotations

import contextlib
import os
import sys
import time
from pathlib import Path

import numpy as np

from . import config as K
from .io import actuator_value, ring_planarity


def constraint_text(atoms, kind, value):
    one = " ".join(str(a + 1) for a in atoms)
    return f"$set\n{'angle' if kind == 'angle' else 'distance'} {one} {value:.8f}\n"


class FrozenBackend:
    name = "frozen-stage30"

    def __init__(self):
        for p in (K.ROOT / "stage30/g0/code", K.ROOT / "stage30/p2/code", K.ROOT / "stage30/p4/code"):
            if str(p) not in sys.path:
                sys.path.insert(0, str(p))
        import g0 as G
        import p4 as P4
        self.G, self.P4 = G, P4
        # Release-1 amendment: optional PySCF memory allowance (operational only; default = the frozen 20000 MB). It changes only whether the
        # aug-cc-pVDZ ERIs are held in core or recomputed (direct SCF); functional, basis, grid and convergence are untouched.
        mm = os.environ.get("ISR31_MAXMEM_MB")
        if mm:
            G.MAXMEM = int(mm)
        self.maxmem = G.MAXMEM

    def optimise(self, sym, x, charge, wd, clamp=None):
        """g0.optimise with a general constraint (clamp = (atoms, kind, value) or None)."""
        from pyscf.geomopt import geometric_solver
        G = self.G
        wd = Path(wd).resolve()
        wd.mkdir(parents=True, exist_ok=True)
        mol, mf = G.mol_rks(sym, x, charge, "def2-svp", "b3lyp", 4, log=wd / "opt.out")
        kw = dict(G.OPT)
        if clamp is not None:
            (wd / "constraints.txt").write_text(constraint_text(*clamp))
            kw["constraints"] = str(wd / "constraints.txt")
        steps, cwd = [], os.getcwd()
        t0 = time.time()
        try:
            os.chdir(wd)
            with (wd / "driver.log").open("w") as fh, contextlib.redirect_stdout(fh), contextlib.redirect_stderr(fh):
                m2 = geometric_solver.optimize(mf, maxsteps=100, assert_convergence=True, callback=lambda env: steps.append(1), **kw)
        finally:
            os.chdir(cwd)
        xo = np.asarray(m2.atom_coords(), float) * 0.52917721092
        _, mf2 = G.mol_rks(sym, xo, charge, "def2-svp", "b3lyp", 4)
        e = float(mf2.kernel())
        return xo, e, len(steps), time.time() - t0, mf2

    def stability(self, mf):
        return self.G.stability_lgeo(mf)

    def single_point(self, sym, x, charge, xc, wd, tag):
        return self.G.single_point(sym, x, charge, xc, Path(wd), tag, stability=False)

    def hessian(self, sym, x, charge):
        _, mf = self.G.mol_rks(sym, x, charge, "def2-svp", "b3lyp", 4)
        mf.kernel()
        return self.P4.hessian_thermo(mf)

    def graph(self, sym, x):
        return self.G.graph(sym, x)

    def qrrho(self, freqs, T=298.15):
        return self.P4.qrrho_dG(freqs, T=T)


class MockBackend:
    """Synthetic energies: each species has a preferred actuator value; E = E0 + k (c - c_pref)^2 per site, plus a composition offset.
    Deterministic in the inputs. Used only by dry runs and tests (results are tagged backend=mock)."""
    name = "mock"

    def __init__(self, fail_on=(), crash_on=(), actuator=(0, 1, 2), kind="angle", site_dependent=True):
        self.fail_on, self.crash_on, self.act, self.kind = set(fail_on), set(crash_on), list(actuator), kind
        self.site_dependent = site_dependent
        self.calls = []

    def _pref(self, sym, x, charge):
        """Cation protonated at the actuator's central atom prefers a wider actuator angle (124 vs 115 deg), as in the Stage-27 mechanism."""
        pref = 118.4 + 0.3 * (len(sym) - 9)
        if charge:
            heavy = [i for i, s in enumerate(sym) if s != "H"]
            j = min(heavy, key=lambda i: np.linalg.norm(x[-1] - x[i]))
            pref = (124.0 if j == self.act[1] else 115.0) if self.site_dependent else 121.0
        return pref

    def _e(self, sym, x, charge):
        c = actuator_value(x, self.act, self.kind)
        h = sum(1 for s in sym if s == "H")
        return -280.0 - 0.5 * len(sym) - 0.37 * charge + 1e-4 * (c - self._pref(sym, x, charge)) ** 2 - 1e-5 * h

    def optimise(self, sym, x, charge, wd, clamp=None):
        tag = Path(wd).parent.name
        self.calls.append(("opt", tag))
        if tag in self.crash_on:
            raise KeyboardInterrupt(f"simulated interruption in {tag}")
        if tag in self.fail_on:
            raise RuntimeError(f"simulated SCF failure in {tag}")
        Path(wd).mkdir(parents=True, exist_ok=True)
        xo = np.array(x, float)
        if clamp is None:                                       # unclamped: relax the actuator to its preferred value
            clamp = (self.act, "angle", self._pref(sym, xo, charge))
            relaxed = True
        else:
            relaxed = False
        if clamp is not None:                                   # move the actuator angle onto the target by rotating the third atom
            a, b, c = clamp[0]
            v1, v2 = xo[a] - xo[b], xo[c] - xo[b]
            n = np.cross(v1, v2); n /= np.linalg.norm(n)
            cur = actuator_value(xo, clamp[0], "angle")
            th = np.radians(clamp[2] - cur)
            R = np.cos(th) * np.eye(3) + np.sin(th) * np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]]) + (1 - np.cos(th)) * np.outer(n, n)
            xo[c] = xo[b] + R @ v2
        return xo, self._e(sym, xo, charge), 9, 0.01, ("mf", sym, xo, charge)

    def stability(self, mf):
        return {"level": "L_geo", "converged": True, "internal_stable": True, "external_stable": True, "wall_s": 0.0}

    def single_point(self, sym, x, charge, xc, wd, tag):
        self.calls.append(("sp", xc))
        off = 0.0 if xc == "b3lyp" else 1e-3
        return {"E_Eh": self._e(sym, x, charge) * 1.0005 + off, "converged": True, "nbf": 165, "incore": True, "homo_lumo_gap_eV": 4.5, "wall_s": 0.0}

    def hessian(self, sym, x, charge):
        self.calls.append(("hess", charge))
        f = [300.0 + 50 * i for i in range(3 * len(sym) - 6)]
        byT = {f"{T:.2f}": {"Gcorr_Eh": 0.05 + 1e-4 * charge - 1e-6 * T} for T in K.TEMPS}
        return {"wall_s": 0.0, "imag_cm1": [], "lowest_real_cm1": f[:3], "real_freqs_cm1": f, "Gcorr_Eh": byT["298.15"]["Gcorr_Eh"], "by_T": byT}

    def graph(self, sym, x):
        from itertools import combinations
        r = {"H": 0.32, "C": 0.75, "N": 0.71, "O": 0.63, "F": 0.64, "Si": 1.11, "S": 1.03, "Cl": 0.99}
        return sorted((i, j) for i, j in combinations(range(len(sym)), 2) if np.linalg.norm(x[i] - x[j]) < 1.25 * (r[sym[i]] + r[sym[j]]))

    def qrrho(self, freqs, T=298.15):
        return 0.0


def planarity(x):
    return ring_planarity(x)
