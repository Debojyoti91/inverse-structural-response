"""Shared helpers for the Phase-2 read-only analysis (zero QM).

Every reader registers the SHA-256 of the file it opens. Every writer writes only under
stage31/consolidation/isr_three_demonstrations/. Constants are the project's
(scripts/run_stages_0b_to_3.py: EV_PER_HARTREE; pyscf lib.param.BOHR).
"""
import csv
import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEMO = HERE.parent
ROOT = DEMO.parents[2]
RESULTS = DEMO / "results"
FIGS = DEMO / "figures"
SRC = DEMO / "source_data"

EV = 27.211386245988          # eV per Eh (project EV_PER_HARTREE)
BOHR = 0.52917721092          # Angstrom per bohr (pyscf lib.param.BOHR, project BOHR_TO_ANG)
KCAL = 627.509474             # kcal/mol per Eh
KJ = 2625.499639              # kJ/mol per Eh
KT298_KCAL = 0.5924837        # k_B * 298.15 K in kcal/mol

_READ = {}


def _guard_write(path: Path):
    path = Path(path).resolve()
    if DEMO not in path.parents and path != DEMO:
        raise RuntimeError(f"refusing to write outside the output directory: {path}")
    return path


def rel(path) -> str:
    return str(Path(path).resolve().relative_to(ROOT))


def sha(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def src(relpath) -> Path:
    p = ROOT / relpath
    _READ[rel(p)] = sha(p)
    return p


def jload(relpath):
    with open(src(relpath)) as fh:
        return json.load(fh)


def npload(relpath):
    return np.load(src(relpath))


def text(relpath) -> str:
    return src(relpath).read_text()


def csv_rows(relpath):
    with open(src(relpath)) as fh:
        return list(csv.DictReader(fh))


def inputs_read() -> dict:
    return dict(sorted(_READ.items()))


def wjson(path, obj):
    path = _guard_write(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, default=_np_default)
    return path


def wcsv(path, header, rows):
    path = _guard_write(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            assert len(r) == len(header), (r, header)
            w.writerow([_fmt(x) for x in r])
    return path


def _fmt(x):
    if isinstance(x, (float, np.floating)):
        return repr(float(x))
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


def _np_default(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    raise TypeError(type(o))


# ---------------------------------------------------------------- raw-output parsers

def last_scf_energy(relpath) -> float:
    vals = re.findall(r"converged SCF energy = (-?\d+\.\d+)", text(relpath))
    return float(vals[-1])


def input_geometry_angstrom(relpath) -> np.ndarray:
    """Cartesian coordinates (Angstrom) from the PySCF '[INPUT]  i Sym  x y z AA ...' header lines."""
    rows = re.findall(r"\[INPUT\]\s+\d+\s+[A-Z][a-z]?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+AA", text(relpath))
    return np.array(rows, float)


def hirshfeld_raw(relpath) -> np.ndarray:
    """Raw 8-decimal Hirshfeld charges from a Multiwfn stdout log ('Hirshfeld charge of atom ... is x')."""
    vals = re.findall(r"Hirshfeld charge of atom\s+\d+\([A-Za-z ]+\)\s+is\s+(-?\d+\.\d+)", text(relpath))
    return np.array(vals, float)


# ---------------------------------------------------------------- geometry helpers

def angle_deg(R, i, j, k) -> float:
    u, v = R[i] - R[j], R[k] - R[j]
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def dihedral_deg(R, i, j, k, l) -> float:
    b0, b1, b2 = R[i] - R[j], R[k] - R[j], R[l] - R[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


def best_plane_normal(R) -> np.ndarray:
    c = R - R.mean(axis=0)
    return np.linalg.svd(c)[2][-1]


def generalized_spectrum(Kd, W):
    """W v = Lambda K v with K diagonal; returns Lambda ascending and V with v^T K v = 1."""
    s = 1.0 / np.sqrt(Kd)
    M = (s[:, None] * W) * s[None, :]
    lam, U = np.linalg.eigh((M + M.T) / 2)
    V = s[:, None] * U
    return lam, V
