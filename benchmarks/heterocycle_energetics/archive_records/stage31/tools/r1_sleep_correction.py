"""Release-1 sleep-accounting correction (zero QM; reads run/pilot, writes only run/release2/R1_SLEEP_CORRECTION.json and the archived pmset
lines run/release2/pmset_2026-10-22.log). The Release-1 ledger is not modified: allocated core-h (wall x threads) stays binding."""
import json
import sys
from datetime import datetime
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(S31))
from isr31 import cost as C, ops2 as O  # noqa: E402
from isr31.io import read_jsonl, sha256, wj  # noqa: E402

R2 = S31 / "run/release2"
DAY = "2026-10-22"
F = "%Y-%m-%dT%H:%M:%S"

txt = O.pmset_text()
day_lines = [l for l in txt.splitlines() if l.startswith(DAY)]
arch = R2 / f"pmset_{DAY}.log"
if not arch.exists():
    arch.write_text("\n".join(day_lines) + "\n")
atext = arch.read_text()
fixed = [x for x in O.sleep_intervals(O.parse_pmset(atext)) if x[0].date().isoformat() == DAY]
frozen = [x for x in C.sleep_intervals(C.pmset_events(atext)) if x[0].date().isoformat() == DAY]
led = read_jsonl(S31 / "run/pilot/ledger.jsonl")
units, tot_fixed, tot_frozen = [], 0.0, 0.0
for x in led:
    if x["wall_s"] <= 0:
        continue
    t0, t1 = datetime.strptime(x["start_time"], F), datetime.strptime(x["end_time"], F)
    ov, ov0 = O.overlap_s(t0, t1, fixed), C.sleep_overlap_s(t0, t1, frozen)
    tot_fixed += ov * x["threads"] / 3600
    tot_frozen += ov0 * x["threads"] / 3600
    if ov > 0 or ov0 > 0:
        units.append({"uid": x["uid"], "start": x["start_time"], "end": x["end_time"], "wall_s": x["wall_s"], "cpu_over_wall": x["cpu_over_wall"],
                      "alloc_core_h": x["alloc_core_h"], "cpu_core_h": x["cpu_core_h"], "sleep_overlap_s_corrected": ov, "sleep_overlap_s_frozen_parser": ov0,
                      "alloc_during_sleep_core_h": ov * x["threads"] / 3600})
alloc = sum(x["alloc_core_h"] for x in led) + sum(x["alloc_core_h"] for x in read_jsonl(S31 / "reference/pyrimidine/isr_run/ledger.jsonl"))
out = {"written": datetime.now().strftime(F), "ledger": "stage31/run/pilot/ledger.jsonl (unchanged; sha256 below)", "ledger_sha256": sha256(S31 / "run/pilot/ledger.jsonl"),
       "ledger_rows": len(led), "pmset_archive": str(arch.relative_to(S31.parent)), "pmset_archive_sha256": sha256(arch),
       "defect": "isr31/cost.py SLEEP_RE '(Sleep|Wake|DarkWake)\\s+' also matches the 'Wake Requests' lines that pmset writes 1-2 s after every Sleep line",
       "intervals_corrected": [(a.strftime(F), b.strftime(F), (b - a).total_seconds(), r) for a, b, r in fixed],
       "intervals_frozen_parser": [(a.strftime(F), b.strftime(F), (b - a).total_seconds()) for a, b in frozen],
       "units": units, "alloc_during_sleep_core_h_corrected": tot_fixed, "alloc_during_sleep_core_h_frozen_parser": tot_frozen,
       "release1_alloc_core_h_binding": alloc, "release1_alloc_excluding_sleep_informational": alloc - tot_fixed,
       "note": "Informational only: the binding Release-1 total stays the ledger value; the sleep-free figure is never substituted for it."}
wj(R2 / "R1_SLEEP_CORRECTION.json", out)
print(json.dumps({k: out[k] for k in ("ledger_rows", "alloc_during_sleep_core_h_corrected", "alloc_during_sleep_core_h_frozen_parser",
                                      "release1_alloc_core_h_binding", "release1_alloc_excluding_sleep_informational")}, indent=1))
print([(u["uid"], round(u["sleep_overlap_s_corrected"]), round(u["sleep_overlap_s_frozen_parser"]), round(u["cpu_over_wall"], 2)) for u in units])
print(out["intervals_corrected"])
