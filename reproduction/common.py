"""Shared infrastructure for the Level-2 Science reproduction (no quantum chemistry, no network).

All inputs are read through :func:`read` from ``reproduction/inputs`` (or, for v1 data reused by
the Science analysis, from the repository ``benchmarks`` tree). Any attempt to read outside the
repository raises. Each numerical result is recorded in a :class:`Ledger` with

* ``published``     the value printed in the manuscript (provisional revision; see README),
* ``reproduced``    the value computed here,
* ``archived``      the value stored in the original campaign record, when one exists,
* ``status_class``  1 independently reproduced, 2 re-derived from primary outputs,
                    3 verified against an archived value, 4 literature/experimental reference,
                    5 schematic, 6 requires an expensive calculation (Level 3), 7 unresolved.

A check passes when the reproduced value rounds to the published value at the printed precision
(``tol`` defaults to half a unit in the last printed digit) and, if an archived value is given,
agrees with it within ``archived_rtol``. Reading an archived number and printing it again is
recorded as class 3, never as class 1 or 2.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from decimal import Decimal
from pathlib import Path

import numpy as np

PKG = Path(__file__).resolve().parent
REPO = PKG.parent
INPUTS = PKG / "inputs"

CLASS_NAMES = {1: "INDEPENDENTLY_REPRODUCED", 2: "RE_DERIVED_FROM_PRIMARY_OUTPUTS", 3: "VERIFIED_AGAINST_ARCHIVED_VALUE",
               4: "LITERATURE_OR_EXPERIMENTAL_REFERENCE", 5: "SCHEMATIC", 6: "REQUIRES_EXPENSIVE_CALCULATION", 7: "UNRESOLVED",
               8: "DISCLOSED_LIMITATION"}   # 8: the manuscript itself states that an effect is unquantified; no numerical claim to verify

# constants used by the archived analyses (identical values; see src/isr/units.py)
BOHR_A = 0.529177210903
KCAL = 627.509474
KJ = 2625.49964
EV = 27.211386245988


class InputAccessError(RuntimeError):
    pass


_READS: dict[str, str] = {}
_BY_MODULE: dict[str, set] = {}
_CURRENT = [None]


def set_current_module(name):
    """Attribute subsequent reads to ``name`` (used by run_all for the per-module input list)."""
    _CURRENT[0] = name
    if name is not None:
        _BY_MODULE.setdefault(name, set())


def _resolve(rel: str) -> Path:
    p = (INPUTS / rel).resolve() if not rel.startswith("repo:") else (REPO / rel[5:]).resolve()
    if REPO not in p.parents:
        raise InputAccessError(f"refusing to read outside the repository: {rel}")
    if not p.is_file():
        raise InputAccessError(f"missing released input: {rel}")
    return p


def read(rel: str):
    """Read a released input by its archive-relative path (prefix ``repo:`` for repository files)."""
    p = _resolve(rel)
    b = p.read_bytes()
    _READS[rel] = hashlib.sha256(b).hexdigest()
    if _CURRENT[0] is not None:
        _BY_MODULE[_CURRENT[0]].add(rel)
    s = p.suffix.lower()
    if s == ".npz":
        with np.load(p, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    if s == ".npy":
        return np.load(p, allow_pickle=False)
    if s == ".json":
        return json.loads(b.decode())
    if s == ".csv":
        return list(csv.DictReader(b.decode().splitlines()))
    return b.decode(errors="replace")


def reads() -> dict:
    return dict(sorted(_READS.items()))


def reads_by_module() -> dict:
    return {m: sorted(v) for m, v in sorted(_BY_MODULE.items())}


def half_ulp(published: str) -> float:
    d = Decimal(published.replace("−", "-"))
    return 0.5 * 10.0 ** d.as_tuple().exponent


def unit(a):
    a = np.asarray(a, float)
    return a / np.linalg.norm(a)


class Ledger:
    def __init__(self):
        self.rows = []

    def add(self, cid, module, location, quantity, reproduced, published=None, units="", status_class=1, method="",
            archived=None, archived_rtol=1e-9, tol=None, scale=1.0, note="", sources=(), known_discrepancy=None):
        """Record one quantity. ``published`` is the printed string; ``scale`` converts reproduced to printed units.

        ``known_discrepancy``: documented reason why the printed value is expected NOT to match. If the
        comparison then fails, the result is DISCREPANCY (never PASS); if it unexpectedly passes, the
        result is FAIL so that stale documentation is caught.
        """
        rv = None if reproduced is None else float(reproduced) * scale
        ok_pub = None
        t = None
        if published is not None and rv is not None and published[:1] in "<>":
            bound = float(published[1:].replace("−", "-"))
            ok_pub = rv < bound if published[0] == "<" else rv > bound
            t = bound
        elif published is not None and rv is not None:
            pv = float(Decimal(published.replace("−", "-")))
            t = half_ulp(published) * (1 + 1e-9) + 1e-12 if tol is None else tol
            ok_pub = abs(rv - pv) <= t
        ok_arch = None
        if archived is not None and reproduced is not None:
            a = float(archived)
            ok_arch = abs(float(reproduced) - a) <= archived_rtol * max(abs(a), 1e-300)
        status = "PASS" if (ok_pub in (True, None) and ok_arch in (True, None) and (ok_pub is not None or ok_arch is not None)) else (
            "NOT_COMPARED" if ok_pub is None and ok_arch is None else "FAIL")
        if known_discrepancy is not None:
            status = "DISCREPANCY" if (ok_pub is False and ok_arch in (True, None)) else "FAIL"
            note = (note + " " if note else "") + "KNOWN DISCREPANCY: " + known_discrepancy
        self.rows.append({"check_id": cid, "module": module, "manuscript_location": location, "scientific_quantity": quantity,
                          "published_value": published or "", "units": units,
                          "reproduced_value": "" if rv is None else repr(rv), "archived_value": "" if archived is None else repr(float(archived)),
                          "tolerance_vs_published": "" if t is None else f"{t:.3g}", "archived_rtol": "" if archived is None else f"{archived_rtol:.1e}",
                          "status_class": status_class, "status_class_name": CLASS_NAMES[status_class], "verification_method": method,
                          "result": status, "note": note, "sources": ";".join(sources)})
        return rv

    def reference(self, cid, module, location, quantity, published, units, status_class, note, sources=()):
        """A quantity that is not computed at Level 2 (literature value, Level-3 calculation, schematic, unresolved)."""
        self.rows.append({"check_id": cid, "module": module, "manuscript_location": location, "scientific_quantity": quantity,
                          "published_value": published, "units": units, "reproduced_value": "", "archived_value": "",
                          "tolerance_vs_published": "", "archived_rtol": "", "status_class": status_class,
                          "status_class_name": CLASS_NAMES[status_class], "verification_method": "not computed at Level 2",
                          "result": "NOT_COMPUTED", "note": note, "sources": ";".join(sources)})


def fmt(x, nd=6):
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{nd}g}"
