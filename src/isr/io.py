"""Small, dependency-free readers and integrity helpers for the released data."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_xyz(path):
    """Return ``(symbols, coordinates_angstrom)`` from a single-frame XYZ file."""
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    sym, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        sym.append(p[0])
        xyz.append([float(v) for v in p[1:4]])
    return sym, np.array(xyz)


def write_xyz(path, symbols, coords_angstrom, comment: str = "") -> None:
    with open(path, "w") as fh:
        fh.write(f"{len(symbols)}\n{comment}\n")
        for s, (x, y, z) in zip(symbols, coords_angstrom):
            fh.write(f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}\n")


def load_json(path):
    return json.loads(Path(path).read_text())


def verify_sha256_manifest(manifest_path, root=None) -> dict:
    """Verify a ``sha256  path`` manifest (``shasum -a 256`` format). Returns counts and failures."""
    manifest_path = Path(manifest_path)
    root = Path(root) if root is not None else manifest_path.parent
    ok, bad, missing = 0, [], []
    for line in manifest_path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        digest, rel = line.split(None, 1)
        rel = rel.strip().lstrip("*")
        p = root / rel
        if not p.is_file():
            missing.append(rel)
        elif sha256_file(p) != digest:
            bad.append(rel)
        else:
            ok += 1
    return {"ok": ok, "mismatched": bad, "missing": missing}
