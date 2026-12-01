"""Release-2 report data (zero QM; reads run/release2 and run/pilot; writes run/release2/RELEASE2_REPORT.json and archives the run's pmset lines).
Runs release2.evaluate (decomposition, gate, H_A) and adds accounting: per-unit allocated / CPU / wall, CPU/wall, steps, guard UB vs actual,
power at start/end, sleep overlap (corrected parser), journal events (admissions, power waits, sleep, stops) and the memory monitor peaks."""
import json
import re
import sys
from datetime import datetime
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(S31))
from isr31 import ops2 as O, release2 as R2  # noqa: E402
from isr31.io import now, read_jsonl, rj, wj  # noqa: E402

D = S31 / "run/release2"
F = "%Y-%m-%dT%H:%M:%S"
ev = R2.evaluate()
g = rj(D / "GUARD_R2.json")
led = read_jsonl(D / "ledger.jsonl")
jr = read_jsonl(D / "JOURNAL.jsonl")
days = sorted({x["start_time"][:10] for x in led} | {x["end_time"][:10] for x in led})
txt = O.pmset_text()
arch = D / "pmset_run.log"
arch.write_text("\n".join(l for l in txt.splitlines() if l[:10] in days) + "\n")
iv = O.sleep_intervals(O.parse_pmset(arch.read_text()))
units = []
for x in led:
    uid = x.get("unit", x["uid"])
    r = rj(D / "units" / uid / "result.json") if (D / "units" / uid / "result.json").exists() else {}
    t0, t1 = datetime.strptime(x["start_time"], F), datetime.strptime(x["end_time"], F)
    units.append({"uid": x["uid"], "unit": uid, "status": x["status"], "alloc": x["alloc_core_h"], "cpu": x["cpu_core_h"], "wall_s": x["wall_s"],
                  "cpu_over_wall": x.get("cpu_over_wall"), "start": x["start_time"], "end": x["end_time"], "steps": r.get("opt_steps"),
                  "timing_s": r.get("timing_s"), "ub": g["units"].get(uid, {}).get("ub_core_h"), "steps_bound": g["units"].get(uid, {}).get("steps_bound"),
                  "central": g["units"].get(uid, {}).get("central_core_h"), "high": g["units"].get(uid, {}).get("high_core_h"),
                  "power_start": x.get("power_start"), "power_end": x.get("power_end"), "sleep_overlap_s": O.overlap_s(t0, t1, iv),
                  "conformer": r.get("conformer"), "actuator": r.get("actuator"), "clamp": r.get("clamp"),
                  "gap_eV": (r.get("L_E") or {}).get("homo_lumo_gap_eV"), "stable": (r.get("L_geo_stability") or {}).get("internal_stable"),
                  "graph_preserved": r.get("graph_preserved"), "incore": (r.get("L_E") or {}).get("incore"), "maxmem_mb": r.get("maxmem_mb")})
blocks = {}
for c, uids in g["blocks"]:
    rows = [u for u in units if u["unit"] in uids]
    blocks[c] = {"alloc": sum(u["alloc"] for u in rows), "cpu": sum(u["cpu"] for u in rows), "ub": g["block_ub"][c],
                 "central": sum(g["units"][u]["central_core_h"] for u in uids), "high": sum(g["units"][u]["high_core_h"] for u in uids),
                 "status": {u: (rj(D / "units" / u / "result.json")["status"] if (D / "units" / u / "result.json").exists() else "NO_RESULT") for u in uids}}
mem = []
if (D / "MEMORY_MONITOR.log").exists():
    for l in (D / "MEMORY_MONITOR.log").read_text().splitlines():
        m = re.search(r"swap_used=([\d.]+)M .*py_rss_GB=\[([\d. ]*)\]", l)
        if m:
            mem.append((float(m.group(1)), [float(v) for v in m.group(2).split()]))
out = {"written": now(), "evaluation": ev, "blocks": blocks, "units": units,
       "totals": {"alloc": sum(u["alloc"] for u in units), "cpu": sum(u["cpu"] for u in units), "rows": len(units),
                  "first_start": min(u["start"] for u in units) if units else None, "last_end": max(u["end"] for u in units) if units else None,
                  "sleep_alloc_core_h": sum(u["sleep_overlap_s"] * 4 / 3600 for u in units),
                  "ub_sum_done": sum(u["ub"] or 0 for u in units if u["status"] == "DONE"),
                  "actual_over_ub_max": max(((u["alloc"] / u["ub"]), u["unit"]) for u in units if u["ub"]) if units else None},
       "journal": {"admissions": [(r["time"], r["block"], round(r["commitments"], 3), round(r["block_ub"], 3)) for r in jr if r["event"] == "admit"],
                   "power_waits": [r for r in jr if r["event"] == "power_wait"], "sleep_events": [r for r in jr if r["event"] == "sleep"],
                   "adoptions": [r for r in jr if r["event"] == "adopt"], "charges": [r for r in jr if r["event"] == "charged"],
                   "stops": [r for r in jr if r["event"] in ("stop", "terminal")]},
       "sleep_intervals_during_run": [(a.strftime(F), b.strftime(F), r) for a, b, r in iv
                                      if units and a.strftime(F) <= max(u["end"] for u in units) and b.strftime(F) >= min(u["start"] for u in units)],
       "memory": {"samples": len(mem), "max_swap_MB": max((m[0] for m in mem), default=None), "max_py_rss_GB": max((max(m[1] or [0]) for m in mem), default=None),
                  "max_sum_py_rss_GB": max((sum(m[1]) for m in mem), default=None)}}
wj(D / "RELEASE2_REPORT.json", out)
print(json.dumps({"totals": out["totals"], "blocks": {c: {k: (round(v, 3) if isinstance(v, float) else v) for k, v in b.items() if k != "status"}
                                                      for c, b in blocks.items()}, "memory": out["memory"],
                  "n_power_waits": len(out["journal"]["power_waits"]), "n_sleep": len(out["journal"]["sleep_events"])}, indent=1, default=str))
