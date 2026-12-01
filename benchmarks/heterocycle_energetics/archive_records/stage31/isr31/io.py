"""Small I/O helpers. Every result file is written atomically (temporary file + os.replace) so an interrupted process can never leave
a half-written result.json; append-only logs are flushed and fsynced per line."""
from __future__ import annotations

import hashlib, json, os, tempfile, time
from pathlib import Path

import numpy as np


def _default(x):
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, Path):
        return str(x)
    raise TypeError(type(x))


def rj(p):
    return json.loads(Path(p).read_text())


def wj(p, obj):
    """Atomic JSON write."""
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=p.parent, prefix=f".{p.name}.", suffix=".tmp")
    with os.fdopen(fd, "w") as h:
        json.dump(obj, h, indent=1, default=_default)
        h.flush()
        os.fsync(h.fileno())
    os.replace(tmp, p)


def append_jsonl(p, row):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("a") as h:
        h.write(json.dumps(row, default=_default) + "\n")
        h.flush()
        os.fsync(h.fileno())


def read_jsonl(p):
    p = Path(p)
    return [json.loads(l) for l in p.read_text().splitlines() if l.strip()] if p.exists() else []


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read_xyz(p):
    rows = [l.split() for l in Path(p).read_text().splitlines()]
    n = int(rows[0][0])
    body = rows[2:2 + n]
    return [r[0] for r in body], np.array([[float(v) for v in r[1:4]] for r in body])


def write_xyz(p, sym, x, comment):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    txt = f"{len(sym)}\n{comment}\n" + "".join(f"{s:2s} {a:16.10f} {b:16.10f} {c:16.10f}\n" for s, (a, b, c) in zip(sym, x))
    fd, tmp = tempfile.mkstemp(dir=p.parent, prefix=f".{p.name}.", suffix=".tmp")
    with os.fdopen(fd, "w") as h:
        h.write(txt)
    os.replace(tmp, p)


def now():
    return time.strftime("%Y-%m-%dT%H:%M:%S")


# ---------------------------------------------------------------------- geometry helpers
def angle(x, i, j, k):
    a, b = x[i] - x[j], x[k] - x[j]
    return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))


def dist(x, i, j):
    return float(np.linalg.norm(x[i] - x[j]))


def actuator_value(x, atoms, kind):
    return angle(x, *atoms) if kind == "angle" else dist(x, *atoms)


def dihedral(x, a, b, c, d):
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def ring_planarity(x, ring=range(6)):
    r = x[list(ring)]
    c = r - r.mean(0)
    n = np.linalg.svd(c)[2][-1]
    return float(np.max(np.abs(c @ n)))


def distance_spectrum(sym, x):
    """Permutation-invariant fingerprint: sorted interatomic distances per element pair."""
    out = {}
    n = len(sym)
    for i in range(n):
        for j in range(i + 1, n):
            key = "-".join(sorted((sym[i], sym[j])))
            out.setdefault(key, []).append(float(np.linalg.norm(x[i] - x[j])))
    return {k: np.sort(v) for k, v in out.items()}


def same_structure(sym1, x1, sym2, x2, tol=2e-3):
    """True if two structures are identical up to atom permutation (rotamers that relaxed into the same minimum, e.g. a rotated tBu)."""
    if sorted(sym1) != sorted(sym2):
        return False
    a, b = distance_spectrum(sym1, x1), distance_spectrum(sym2, x2)
    return a.keys() == b.keys() and all(len(a[k]) == len(b[k]) and float(np.max(np.abs(a[k] - b[k]))) <= tol for k in a)
