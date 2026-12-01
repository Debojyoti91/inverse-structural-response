"""Stage-31 Release-2 operational layer (RELEASE2_EXECUTION.md sections 4-6). Operational only: no chemistry, no QM setting, no criterion.

1. Corrected pmset sleep-log parser. pmset writes '<date> <time> <tz> <Type padded with spaces>\t<message>'. The frozen cost.SLEEP_RE
   ('(Sleep|Wake|DarkWake)\\s+') also matches 'Wake Requests', which pmset writes 1-2 s after every 'Sleep' line, so every sleep interval
   collapsed to 1-2 s (Release-1 report section 7, finding 3). Here the type field is the whole text before the tab and must equal
   'Sleep', 'Wake' or 'DarkWake' exactly. 'Entering DarkWake state' (Software Sleep on AC under caffeinate) is recorded but is not a sleep:
   Release-1 units in that window ran at CPU/wall 3.78-3.81. cost.py itself stays frozen and unchanged.
2. Lid (clamshell) state and the Release-2 launch policy: the frozen Release-1 battery policy (units.launch_permitted) first; then, on
   battery, a launch also needs the lid to be open (a closed or unreadable lid on battery means clamshell sleep). Running units are never
   signalled for a power or lid change.
3. Live sleep detector: wall clock against CLOCK_UPTIME_RAW (which stops during sleep); a gap > SLEEP_GAP_S is a sleep event.
4. Launch journal: one row per launch / end / charge, so the budget survives a driver restart (interrupted attempts are charged once)."""
from __future__ import annotations

import os
import re
import subprocess
import time
from datetime import datetime
from pathlib import Path

from . import units as U
from .io import append_jsonl, now, read_jsonl

# ---------------------------------------------------------------------- 1. corrected pmset parser
PMSET_LINE = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) ([+-]\d{4}) ([^\t]*?)\s*\t(.*)$")
WAKE_TYPES = ("Wake", "DarkWake")


def parse_pmset(text: str) -> list:
    """[(datetime local naive, kind, type, message)], kind in sleep | wake | darkwake_entry. Every other line type is ignored."""
    ev = []
    for line in text.splitlines():
        m = PMSET_LINE.match(line)
        if not m:
            continue
        typ, msg = m.group(3).strip(), m.group(4).strip()
        if typ == "Sleep":
            kind = "sleep" if msg.startswith("Entering Sleep state") else ("darkwake_entry" if msg.startswith("Entering DarkWake state") else None)
        elif typ in WAKE_TYPES:
            kind = "wake"
        else:
            kind = None
        if kind:
            ev.append((datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S"), kind, typ, msg[:120]))
    return ev


def sleep_intervals(events: list) -> list:
    """[(start, end, reason)]: from each 'Entering Sleep state' to the next Wake/DarkWake line. A dark wake ends a sleep interval
    (the CPU runs for about 45 s), and the next 'Maintenance Sleep' opens a new one."""
    out, start = [], None
    for t, k, _typ, msg in events:
        if k == "sleep" and start is None:
            start = (t, msg)
        elif k == "wake" and start is not None:
            reason = start[1].split("'")[1] if "'" in start[1] else start[1][:40]
            out.append((start[0], t, reason))
            start = None
    return out


def overlap_s(t0: datetime, t1: datetime, intervals: list) -> float:
    return sum(max(0.0, (min(t1, b) - max(t0, a)).total_seconds()) for a, b, *_ in intervals)


def pmset_text() -> str:
    return subprocess.run(["pmset", "-g", "log"], capture_output=True, text=True, timeout=120).stdout


# ---------------------------------------------------------------------- 2. lid state and the launch policy
def lid_closed():
    """True / False from ioreg AppleClamshellState; None if it cannot be read."""
    try:
        out = subprocess.run(["ioreg", "-r", "-k", "AppleClamshellState", "-d", "4"], capture_output=True, text=True, timeout=20).stdout
    except Exception:                                                   # noqa: BLE001
        return None
    m = re.search(r'"AppleClamshellState"\s*=\s*(Yes|No)', out)
    return None if not m else m.group(1) == "Yes"


def power_state2() -> dict:
    st = dict(U.power_state())
    st["lid_closed"] = lid_closed()
    return st


def launch_permitted2(state: dict, projection: float) -> tuple:
    """(allowed, reason). Frozen Release-1 policy first; on battery the lid must also be reported open."""
    ok, why = U.launch_permitted(state, projection)
    if not ok:
        return ok, why
    if not state.get("ac"):
        lid = state.get("lid_closed")
        if lid is None:
            return False, "battery and lid state unreadable: launch paused (clamshell sleep cannot be excluded)"
        if lid:
            return False, "battery and lid closed: launch paused (clamshell sleep would suspend the unit)"
    elif state.get("lid_closed"):
        return True, why + "; lid closed on AC (caffeinate -s holds)"
    return True, why


# ---------------------------------------------------------------------- 3. live sleep detector
SLEEP_GAP_S = 30.0


def uptime_s() -> float:
    return time.clock_gettime(time.CLOCK_UPTIME_RAW)


class SleepDetector:
    """tick() returns None, or (wall_start, wall_end, gap_s) when wall time advanced more than the awake clock by > SLEEP_GAP_S."""

    def __init__(self, wall=time.time, awake=uptime_s, gap_s=SLEEP_GAP_S):
        self.wall, self.awake, self.gap_s = wall, awake, gap_s
        self.w0, self.a0 = wall(), awake()

    def tick(self):
        w, a = self.wall(), self.awake()
        gap = (w - self.w0) - (a - self.a0)
        prev = self.w0
        self.w0, self.a0 = w, a
        return (prev, w, gap) if gap > self.gap_s else None


# ---------------------------------------------------------------------- 4. launch journal and interrupted-attempt accounting
class Journal:
    """Append-only JSONL: launch {uid, attempt, t, pid} | end {uid, attempt, status} | charged {uid, attempt, alloc} | admit {block} |
    sleep {...} | power_wait {...} | stop {...}."""

    def __init__(self, path):
        self.path = Path(path)

    def add(self, event, **kw):
        append_jsonl(self.path, {"event": event, "time": now(), "t": time.time(), **kw})

    def rows(self):
        return read_jsonl(self.path)

    def open_attempts(self) -> dict:
        """uid -> last launch row that has no end/charged row after it."""
        open_ = {}
        for r in self.rows():
            if r["event"] == "launch":
                open_[r["uid"]] = r
            elif r["event"] in ("end", "charged") and r.get("uid") in open_ and r.get("attempt") == open_[r["uid"]]["attempt"]:
                open_.pop(r["uid"])
        return open_

    def attempts(self, uid) -> int:
        return sum(1 for r in self.rows() if r["event"] == "launch" and r["uid"] == uid)

    def admitted(self) -> list:
        return [r["block"] for r in self.rows() if r["event"] == "admit"]


def last_activity(run_dir, uid, t_launch) -> float:
    """Latest mtime of anything the attempt wrote (unit directory, unit log), never earlier than the launch."""
    ts = [t_launch]
    wd = Path(run_dir) / "units" / uid
    if wd.exists():
        for dp, _dn, fn in os.walk(wd):
            ts += [os.path.getmtime(os.path.join(dp, f)) for f in fn]
    lg = Path(run_dir) / "logs" / f"{uid}.log"
    if lg.exists():
        ts.append(lg.stat().st_mtime)
    return max(ts)


def charge_row(uid, attempt, status, t0, t1, threads, **kw) -> dict:
    """A ledger row for wall time that run_unit did not book (interrupted attempt, ceiling termination, exit without result).
    Allocated core-h = wall x threads, as for every unit; CPU is unknown and booked as 0 with cpu_unknown = True."""
    wall = max(0.0, t1 - t0)
    return {"uid": f"{uid}#attempt{attempt}", "unit": uid, "kind": "charge", "status": status, "wall_s": wall, "cpu_s": 0.0, "threads": threads,
            "alloc_core_h": wall * threads / 3600, "cpu_core_h": 0.0, "cpu_over_wall": None, "cpu_unknown": True,
            "start_time": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(t0)), "end_time": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(t1)),
            "power_start": None, "power_end": None, "backend": "charge", **kw}
