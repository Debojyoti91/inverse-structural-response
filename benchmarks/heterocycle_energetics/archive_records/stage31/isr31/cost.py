"""Measured cost model, budget guard and sleep accounting.

Model (fitted on completed Stage-30 G0/P2/P4 units at 4 threads, CPU/wall >= 3.0 only; zero QM):
  L_geo optimisation step   t = a * nbf_svp^b
  L_geo stability           t = a * nbf_svp^b
  aug-cc-pVDZ single point  in-core (nbf_aug^4 bytes <= MAXMEM): t = a * nbf_aug^b ; direct SCF: separate fit (never extrapolated across
                            the boundary, Stage-30 P4 lesson)
  L_geo Hessian             t = a * nbf_svp^b
  steps                     relaxed / clamped / replica: measured median (central) and p90 (high)
Allocated core-h = wall x threads (binding); CPU core-h is reported separately; sleep-inflated wall is identified from `pmset -g log`."""
from __future__ import annotations

import glob
import json
import re
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np

from . import config as K
from .io import read_xyz, rj

SVP = {"H": 5, "C": 14, "N": 14, "O": 14, "F": 14, "Si": 18, "S": 18, "Cl": 18}
AUG = {"H": 9, "C": 23, "N": 23, "O": 23, "F": 23, "Si": 27, "S": 27, "Cl": 27}
OVERHEAD_S = 10.0


def nbf(symbols, basis):
    t = SVP if basis == "svp" else AUG
    return int(sum(t[s] for s in symbols))


def incore(nbf_aug, maxmem_mb=K.MAXMEM):
    return nbf_aug ** 4 / 1e6 <= maxmem_mb          # PySCF: eri (nao^4/8 doubles = nao^4 bytes) must fit in max_memory


def _units():
    rows = []
    for f in sorted(glob.glob(str(K.ROOT / "stage30/g0/run/units/*/result.json")) + glob.glob(str(K.ROOT / "stage30/p2/run/units/*/result.json"))
                    + glob.glob(str(K.ROOT / "stage30/p4/run/units/*/result.json"))):
        r = rj(f)
        if r.get("status") != "DONE":
            continue
        d = Path(f).parent
        sym = None
        if (d / "opt.xyz").exists():
            sym = read_xyz(d / "opt.xyz")[0]
        elif r.get("species_uid"):
            for base in (d.parent,):
                if (base / r["species_uid"] / "opt.xyz").exists():
                    sym = read_xyz(base / r["species_uid"] / "opt.xyz")[0]
        rows.append((r, sym))
    return rows


def _fit(x, y):
    b, a = np.polyfit(np.log(x), np.log(y), 1)
    return float(np.exp(a)), float(b)


def fit_model() -> dict:
    step, stab, sp_in, sp_dir, hess, steps = [], [], [], [], [], {"relaxed": [], "clamped": [], "replica": []}
    for r, sym in _units():
        if sym is None or r.get("cpu_over_wall", 4.0) < K.LOW_CPU_OVER_WALL:
            continue
        ns, na = nbf(sym, "svp"), nbf(sym, "aug")
        t = r.get("timing_s") or {}
        if r.get("opt_steps") and t.get("opt"):
            step.append((ns, t["opt"] / r["opt_steps"]))
            kind = "replica" if r["uid"].startswith("RP_") else ("clamped" if r.get("clamp_deg") else "relaxed")
            if not (r["uid"].startswith("CV_") or r["uid"].endswith("_s2") and r["opt_steps"] > 30):
                steps[kind].append(r["opt_steps"])
        if t.get("stab"):
            stab.append((ns, t["stab"]))
        for k in ("sp_b3lyp", "sp_pbe0"):
            if t.get(k):
                (sp_in if incore(na) else sp_dir).append((na, t[k]))
        if r.get("thermo") and r["thermo"].get("wall_s") and r["uid"].startswith(("HS_", "HP_")):
            hess.append((ns, r["wall_s"]))                              # whole Hessian unit (SCF + Hessian + thermo)
    # Stage-30 P2 Hessians (separate record layout) that were not sleep-inflated
    for f in sorted(glob.glob(str(K.ROOT / "stage30/p2/run/units/HS_*/result.json"))):
        r = rj(f)
        if r.get("status") == "DONE" and r.get("species_dir") and r.get("wall_s") and r["cpu_s"] / r["wall_s"] >= K.LOW_CPU_OVER_WALL:
            sym = read_xyz(K.ROOT / r["species_dir"] / "opt.xyz")[0]
            hess.append((nbf(sym, "svp"), r["wall_s"]))
    # Stage-27/28 ledgers (4 threads): Hessian component times (+ one SCF, about one step) and clamped / replica step counts
    for led, base in ((K.ROOT / "stage27/run/ledger.jsonl", K.ROOT / "stage27/run/sp"), (K.ROOT / "stage28/phaseA/run/ledger.jsonl", K.ROOT / "stage28/phaseA/run/sp")):
        for line in led.read_text().splitlines():
            x = json.loads(line)
            t, nb = x.get("timing_s") or {}, x.get("nbf") or {}
            if x.get("threads") == 4 and t.get("hess") and nb.get("svp") and x["cpu_s"] / x["wall_s"] >= K.LOW_CPU_OVER_WALL:
                hess.append((nb["svp"], t["hess"] + t["opt"] / max(x.get("opt_steps") or 10, 1)))
            sp = base / x["unit"].replace("sp_", "", 1) / "result.json"
            if x.get("opt_steps") and sp.exists() and not x.get("conf"):
                rr = rj(sp)
                if rr.get("conformers") is None:
                    kind = "replica" if x["unit"].endswith("_rep") else ("clamped" if rr.get("clamp_deg") else "relaxed")
                    steps[kind].append(x["opt_steps"])
    m = {}
    for name, data in (("step", step), ("stab", stab), ("sp_incore", sp_in), ("hess", hess)):
        x, y = np.array(data).T
        a, b = _fit(x, y)
        m[name] = {"a": a, "b": b, "n": len(data), "nbf_range": [int(x.min()), int(x.max())],
                   "median_ratio_measured_over_fit": float(np.median(y / (a * x ** b)))}
    x, y = np.array(sp_dir).T
    b_dir = m["sp_incore"]["b"]
    a_dir = float(np.median(y / x ** b_dir))
    m["sp_direct"] = {"a": a_dir, "b": b_dir, "n": len(sp_dir), "nbf_range": [int(x.min()), int(x.max())],
                      "note": "exponent taken from the in-core fit, prefactor from direct-SCF points only (L21/L23/P4 units)"}
    m["steps"] = {k: {"central": float(np.median(v)), "high": float(np.percentile(v, 90)) if len(v) >= 10 else max(float(np.percentile(v, 90)), 1.5 * float(np.median(v))),
                      "n": len(v)} for k, v in steps.items() if v}
    m["steps"].setdefault("replica", {"central": 20.0, "high": 30.0, "n": 0})
    m["threads"] = K.THREADS
    return m


def t_sp(m, na):
    p = m["sp_incore"] if incore(na) else m["sp_direct"]
    return p["a"] * na ** p["b"]


def unit_cost(m, kind: str, sym, case="central", n_sp=1, stab=True, steps=None) -> float:
    """Projected allocated core-h of one unit. kind: opt_lgeo (Tier-1 start, no SP/stability) | sp | opt_full (opt + stab + n_sp SPs) |
    opt_clamped | opt_replica | hess."""
    ns, na = nbf(sym, "svp"), nbf(sym, "aug")
    st = lambda k: steps if steps is not None else m["steps"][k][case]
    tstep = m["step"]["a"] * ns ** m["step"]["b"]
    tstab = m["stab"]["a"] * ns ** m["stab"]["b"]
    if kind == "opt_lgeo":
        s = st("relaxed") * tstep
    elif kind == "sp":
        s = n_sp * t_sp(m, na)
    elif kind in ("opt_full", "opt_clamped", "opt_replica"):
        key = {"opt_full": "relaxed", "opt_clamped": "clamped", "opt_replica": "replica"}[kind]
        s = st(key) * tstep + (tstab if stab else 0.0) + n_sp * t_sp(m, na)
    elif kind == "hess":
        s = m["hess"]["a"] * ns ** m["hess"]["b"]
    else:
        raise ValueError(kind)
    if case == "high":
        s *= 1.10                                   # 10 % on component rates in the high case (steps already at p90)
    return (s + OVERHEAD_S) * K.THREADS / 3600


# ---------------------------------------------------------------------- sleep accounting
SLEEP_RE = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) [+-]\d{4} (Sleep|Wake|DarkWake)\s+(.*)$")


def pmset_events(text: str | None = None) -> list:
    if text is None:
        text = subprocess.run(["pmset", "-g", "log"], capture_output=True, text=True, timeout=60).stdout
    ev = []
    for line in text.splitlines():
        mt = SLEEP_RE.match(line)
        if mt:
            t = datetime.strptime(mt.group(1), "%Y-%m-%d %H:%M:%S")
            msg = mt.group(3)
            kind = "sleep" if (mt.group(2) == "Sleep" and "Entering Sleep" in msg) else ("wake" if mt.group(2) in ("Wake", "DarkWake") else None)
            if kind:
                ev.append((t, kind, msg.strip()[:80]))
    return ev


def sleep_intervals(events: list) -> list:
    out, start = [], None
    for t, k, _ in events:
        if k == "sleep" and start is None:
            start = t
        elif k == "wake" and start is not None:
            out.append((start, t))
            start = None
    return out


def sleep_overlap_s(t0: datetime, t1: datetime, intervals: list) -> float:
    return sum(max(0.0, (min(t1, b) - max(t0, a)).total_seconds()) for a, b in intervals)


# ---------------------------------------------------------------------- budget
class Budget:
    """Strict reservation: a unit launches only if spent + reserved(running) + projection <= stop."""

    def __init__(self, ceiling: float, stop: float, ledgers):
        self.ceiling, self.stop = ceiling, stop
        self.ledgers = [Path(l) for l in (ledgers if isinstance(ledgers, (list, tuple)) else [ledgers])]

    def spent(self) -> float:
        """Allocated core-h over every ledger of the campaign (pipeline units and the Stage-23-format ISR setup ledger)."""
        tot = 0.0
        for led in self.ledgers:
            if led.exists():
                tot += sum(json.loads(l)["alloc_core_h"] for l in led.read_text().splitlines() if l.strip())
        return tot

    def allows(self, projection: float, reserved: float) -> bool:
        return self.spent() + reserved + projection <= self.stop
