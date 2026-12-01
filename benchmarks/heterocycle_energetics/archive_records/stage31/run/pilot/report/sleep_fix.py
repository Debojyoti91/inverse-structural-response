"""Read-only corrected pmset sleep parse: the event-type field must be followed by >=2 spaces/tab (excludes 'Wake Requests', 'WakeDetails')."""
import json, re, subprocess
from datetime import datetime
SP = "/private/tmp/claude-502/-Users-ddas-Downloads-SI-GEOMETRIES-Pyscf-calc-run/79e60b01-ef86-4a2a-a00b-0ead87ec1c55/scratchpad/"
RE = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) [+-]\d{4} (Sleep|Wake|DarkWake)(?:\s{2,}|\t)(.*)$")
txt = subprocess.run(["pmset", "-g", "log"], capture_output=True, text=True).stdout
ev = []
for l in txt.splitlines():
    m = RE.match(l)
    if m and m.group(1).startswith("2026-10-22"):
        t = datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S")
        k = "sleep" if (m.group(2) == "Sleep" and "Entering Sleep" in m.group(3)) else ("wake" if m.group(2) in ("Wake", "DarkWake") else None)
        if k: ev.append((t, k, m.group(3)[:70]))
iv, s0 = [], None
for t, k, msg in ev:
    if k == "sleep" and s0 is None: s0 = (t, msg)
    elif k == "wake" and s0 is not None: iv.append((s0[0], t, s0[1])); s0 = None
iv = [x for x in iv if x[0] >= datetime(2026, 10, 22, 11, 0)]
print("intervals since 11:00:", [(a.strftime("%H:%M:%S"), b.strftime("%H:%M:%S"), (b - a).seconds, m.split("'")[1] if "'" in m else m) for a, b, m in iv])
acc = json.load(open(SP + "r1_account.json"))
F = "%Y-%m-%dT%H:%M:%S"
tot = 0
res = []
for r in acc["rows"]:
    if r["wall_s"] <= 0: continue
    t0, t1 = datetime.strptime(r["start"], F), datetime.strptime(r["end"], F)
    ov = sum(max(0, (min(t1, b) - max(t0, a)).total_seconds()) for a, b, _ in iv)
    if ov > 0:
        res.append((r["uid"], int(ov), int(r["wall_s"]), round(r["cpu_over_wall"], 2), round(r["alloc"], 3), round(r["cpu"], 3)))
        tot += ov / 3600 * 4
print("units with sleep overlap:", res)
print("allocated core-h charged during sleep:", round(tot, 3))
json.dump({"intervals": [(a.isoformat(), b.isoformat(), m) for a, b, m in iv], "units": res, "alloc_during_sleep": tot}, open(SP + "r1_sleep.json", "w"), indent=1)
