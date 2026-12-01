"""Read-only Release-1 accounting: allocated vs CPU vs wall by phase, sleep overlap per unit, guard UB vs actual. Writes only to scratchpad."""
import json
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

S31 = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31")
sys.path.insert(0, str(S31))
from isr31 import config as K, cost as C  # noqa: E402
from isr31.io import read_jsonl, rj  # noqa: E402
from isr31.release1 import RUN  # noqa: E402

OUT = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/release2/preflight/r1_repro/r1_account.json")
led = read_jsonl(RUN / "ledger.jsonl")
ref = read_jsonl(K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl")
plan = rj(RUN / "PLAN.json")
phase = {}
guard = {}
for d in plan["decisions"]:
    if d.get("uid") and d.get("launch", True) and "phase" in d:
        phase.setdefault(d["uid"], d["phase"])
    if d.get("phase") == "T2:G1:guard" and d.get("uid") and "projection" in d:
        guard[d["uid"]] = d
iv = C.sleep_intervals(C.pmset_events())
day = [(a, b) for a, b in iv if a.date().isoformat() == "2026-10-22" or b.date().isoformat() == "2026-10-22"]
F = "%Y-%m-%dT%H:%M:%S"


def ph(uid):
    if uid.startswith("BENCH"):
        return "BENCH"
    if uid.startswith("ADJUST"):
        return "REF"
    p = phase.get(uid)
    if p:
        return p.replace(":guard", "")
    if uid.startswith("REF"):
        return "REF"
    for pre, g in (("T1SP_", "T1SP"), ("T1_", "T1"), ("T2N_", "T2"), ("T2_", "T2")):
        if uid.startswith(pre):
            return f"{g}:{'G1' if uid[len(pre)] == 'T' else 'G2'}"
    return "?"


rows, agg = [], defaultdict(lambda: {"n": 0, "alloc": 0.0, "cpu": 0.0, "wall_h": 0.0})
for x in led:
    r = {"uid": x["uid"], "phase": ph(x["uid"]), "alloc": x["alloc_core_h"], "cpu": x["cpu_core_h"], "wall_s": x["wall_s"], "cpu_over_wall": x.get("cpu_over_wall"),
         "start": x["start_time"], "end": x["end_time"], "power_start": x.get("power_start"), "power_end": x.get("power_end")}
    r["sleep_overlap_s"] = C.sleep_overlap_s(datetime.strptime(x["start_time"], F), datetime.strptime(x["end_time"], F), day) if x["wall_s"] > 0 else 0.0
    if x["uid"] in guard:
        r["guard_ub"] = guard[x["uid"]]["projection"]
    rows.append(r)
    a = agg[r["phase"]]
    a["n"] += 1; a["alloc"] += r["alloc"]; a["cpu"] += r["cpu"]; a["wall_h"] += r["wall_s"] / 3600
for x in ref:
    a = agg["REF_isr_setup"]
    a["n"] += 1; a["alloc"] += x["alloc_core_h"]; a["cpu"] += x["cpu_core_h"]; a["wall_h"] += x["wall_s"] / 3600
tot = {k: sum(v[k] for v in agg.values()) for k in ("n", "alloc", "cpu", "wall_h")}
starts = [x["start_time"] for x in led if x["wall_s"] > 0] + [x["time"] for x in ref]
ends = [x["end_time"] for x in led if x["wall_s"] > 0]
gu = [r for r in rows if "guard_ub" in r]
out = {"by_phase": agg, "total": tot, "first_start": min(starts), "last_end": max(ends), "sleep_intervals_today": [(a.isoformat(), b.isoformat()) for a, b in day],
       "units_with_sleep_overlap": [(r["uid"], r["sleep_overlap_s"], r["cpu_over_wall"]) for r in rows if r["sleep_overlap_s"] > 0],
       "low_cpu_over_wall": [(r["uid"], r["cpu_over_wall"]) for r in rows if r["cpu_over_wall"] is not None and r["cpu_over_wall"] < K.LOW_CPU_OVER_WALL],
       "battery_units": [r["uid"] for r in rows if (r["power_start"] and not r["power_start"].get("ac")) or (r["power_end"] and not r["power_end"].get("ac"))],
       "guard": {"n": len(gu), "ub_sum": sum(r["guard_ub"] for r in gu), "actual_sum": sum(r["alloc"] for r in gu),
                 "max_actual_over_ub": max((r["alloc"] / r["guard_ub"], r["uid"]) for r in gu) if gu else None,
                 "rows": [(r["uid"], round(r["guard_ub"], 3), round(r["alloc"], 3)) for r in gu]},
       "spent_all_ledgers": C.Budget(77.0, 76.5, [RUN / "ledger.jsonl", K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl"]).spent(),
       "rows": rows}
json.dump(out, open(OUT, "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1, default=str))
