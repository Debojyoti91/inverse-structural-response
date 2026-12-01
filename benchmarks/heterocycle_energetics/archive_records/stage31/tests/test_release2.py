"""Release-2 operational tests (zero QM; scratch directories; the real run/pilot is only read).
  rl_cdftrsp python -B stage31/tests/test_release2.py [out.json]     (default output: stage31/run/release2/tests/RELEASE2_TESTS.json)"""
import json
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(S31))
from isr31 import config as K, cost as C, dryrun as DR, ops2 as O, release2 as R2, units as U  # noqa: E402
from isr31.io import append_jsonl, read_jsonl, read_xyz, rj, sha256, wj  # noqa: E402
from isr31.qm import MockBackend  # noqa: E402

RES = {}
REF0 = K.REF


def check(name, cond, detail=""):
    RES[name] = {"pass": bool(cond), "detail": str(detail)[:600]}
    print(("PASS " if cond else "FAIL ") + name, "" if cond else str(detail)[:600])


def pad(t):
    return t.ljust(20) + "\t"


# ---------------------------------------------------------------------- P1 corrected pmset parser on real Release-1 lines (2026-10-22)
L = [("12:19:51", "Sleep", "Entering DarkWake state due to 'Software Sleep pid=429':TCPKeepAlive=active Using AC (Charge:95%)"),
     ("12:54:15", "Wake", "DarkWake to FullWake from Deep Idle [CDNVA] : due to HID Activity Using AC (Charge:100%)"),
     ("12:54:15", "WakeDetails", "DriverReason:smc.sysState.Wake(0x70070000) - DriverDetails:"),
     ("12:54:15", "WakeTime", "WakeTime: 0.008 sec"),
     ("15:46:34", "Sleep", "Entering Sleep state due to 'Clamshell Sleep':TCPKeepAlive=active Using Batt (Charge:100%) 92 secs"),
     ("15:46:36", "Wake Requests", "[process=mDNSResponder request=Maintenance deltaSecs=7198 wakeAt=2026-10-22 17:46:34 info=\"upkeep wake\"]"),
     ("15:46:36", "PM Client Acks", "Delays to Sleep notifications: [com.apple.bluetooth.sleep is slow(2008 ms)]"),
     ("15:48:06", "DarkWake", "DarkWake from Deep Idle [CDNP] : due to smc.sysState.Wake(0x70070000) Using BATT (Charge:100%) 45 secs"),
     ("15:48:06", "WakeDetails", "DriverReason:smc.sysState.Wake(0x70070000) - DriverDetails:"),
     ("15:48:06", "Kernel Client Acks", "Delays to Wake notifications: [AppleCS42L84Audio driver is slow(msg: DidChangeState to 1)(77 ms)]"),
     ("15:48:51", "Sleep", "Entering Sleep state due to 'Maintenance Sleep':TCPKeepAlive=active Using Batt (Charge:100%) 209 secs"),
     ("15:48:52", "Wake Requests", "[process=mDNSResponder request=Maintenance deltaSecs=7198 wakeAt=2026-10-22 17:48:51 info=\"upkeep wake\"]"),
     ("15:52:20", "DarkWake", "DarkWake from Deep Idle [CDNP] : due to smc.sysState.Wake(0x70070000) Using BATT (Charge:100%) 45 secs"),
     ("15:53:05", "Sleep", "Entering Sleep state due to 'Maintenance Sleep':TCPKeepAlive=active Using Batt (Charge:100%) 3 secs"),
     ("15:53:07", "Wake Requests", "[process=mDNSResponder request=Maintenance deltaSecs=7199 wakeAt=2026-10-22 17:53:06 info=\"upkeep wake\"]"),
     ("15:53:08", "DarkWake", "DarkWake from Deep Idle [CDNP] : due to smc.sysState.Wake(0x70070000) Using BATT (Charge:100%) 45 secs")]
TXT = "\n".join(f"2026-10-22 {t} -0500 {pad(typ)}{msg}           " for t, typ, msg in L) + "\n"
iv_frozen = C.sleep_intervals(C.pmset_events(TXT))
check("P1_frozen_parser_defect_reproduced", iv_frozen and max((b - a).total_seconds() for a, b in iv_frozen) <= 2,
      [(a.time().isoformat(), b.time().isoformat()) for a, b in iv_frozen])
iv = O.sleep_intervals(O.parse_pmset(TXT))
dur = [(b - a).total_seconds() for a, b, _ in iv]
check("P1_corrected_intervals", dur == [92.0, 209.0, 3.0] and [r for *_, r in iv] == ["Clamshell Sleep", "Maintenance Sleep", "Maintenance Sleep"], (dur, iv))
secs = [int(m.split("secs")[0].split()[-1]) for t, typ, m in L if typ == "Sleep" and "Entering Sleep" in m]
check("P1_durations_match_pmset_own_secs_field", dur == [float(s) for s in secs], (dur, secs))
check("P1_darkwake_entry_on_AC_not_a_sleep", all(a.hour != 12 for a, *_ in iv) and any(k == "darkwake_entry" for _, k, *_ in O.parse_pmset(TXT)))
check("P1_wake_requests_never_a_wake", not any(typ not in ("Wake", "DarkWake") for _, k, typ, _ in O.parse_pmset(TXT) if k == "wake"))
ov = O.overlap_s(datetime(2026, 10, 22, 15, 40), datetime(2026, 10, 22, 15, 50), iv)
check("P1_overlap", ov == 92.0 + (datetime(2026, 10, 22, 15, 50) - datetime(2026, 10, 22, 15, 48, 51)).total_seconds(), ov)

# ---------------------------------------------------------------------- P2 lid-aware launch policy
P = O.launch_permitted2
cases = [({"ok": True, "ac": True, "pct": 100, "lid_closed": True}, 5.0, True), ({"ok": True, "ac": True, "pct": 100, "lid_closed": False}, 5.0, True),
         ({"ok": True, "ac": False, "pct": 80, "lid_closed": False}, 5.0, True), ({"ok": True, "ac": False, "pct": 80, "lid_closed": True}, 5.0, False),
         ({"ok": True, "ac": False, "pct": 80, "lid_closed": None}, 5.0, False), ({"ok": True, "ac": False, "pct": 40, "lid_closed": False}, 0.01, True),
         ({"ok": True, "ac": False, "pct": 40, "lid_closed": False}, 5.0, False), ({"ok": True, "ac": False, "pct": 20, "lid_closed": False}, 0.01, False),
         ({"ok": False, "ac": False, "pct": None, "lid_closed": False}, 0.01, False), ({"ok": True, "ac": False, "pct": 40, "lid_closed": True}, 0.01, False)]
check("P2_policy_table", all(P(s, p)[0] is e for s, p, e in cases), [(s, p, P(s, p)) for s, p, e in cases if P(s, p)[0] is not e])
live = O.power_state2()
check("P2_live_power_and_lid_readable", live["ok"] and live["lid_closed"] in (True, False), live)

# ---------------------------------------------------------------------- P3 sleep detector (injected clocks)
clk = {"w": 1000.0, "a": 50.0}
det = O.SleepDetector(wall=lambda: clk["w"], awake=lambda: clk["a"])
clk["w"] += 10; clk["a"] += 10
e1 = det.tick()
clk["w"] += 610; clk["a"] += 10
e2 = det.tick()
check("P3_sleep_detected_only_on_gap", e1 is None and e2 is not None and abs(e2[2] - 600) < 1e-9, (e1, e2))
check("P3_uptime_clock_available", O.uptime_s() > 0)


# ---------------------------------------------------------------------- guard tests on fake processes
class Fake:
    """Fake unit process: after n polls it writes result.json (unless no_result) and books `alloc` in the ledger, as run_unit would."""
    pid = None

    def __init__(self, rd, uid, n, alloc, log, no_result=False):
        self.rd, self.uid, self.n, self.alloc, self.log, self.no_result, self.signals = rd, uid, n, alloc, log, no_result, []

    def poll(self):
        if self.n > 0:
            self.n -= 1
            if self.n == 0:
                if not self.no_result:
                    wj(self.rd / "units" / self.uid / "result.json", {"uid": self.uid, "status": "DONE", "alloc_core_h": self.alloc})
                    append_jsonl(self.rd / "ledger.jsonl", {"uid": self.uid, "status": "DONE", "alloc_core_h": self.alloc, "cpu_core_h": self.alloc})
                self.log.append(("done", self.uid))
        return 0 if self.n == 0 else None


def fake_blocks(spec):
    """spec: {block: [(uid, from_unit or None), ...]}"""
    return [(b, [{"uid": u, "start": ({"from_unit": f} if f else {"from_dir": "x"}), "candidate": b} for u, f in us]) for b, us in spec.items()]


def runner(rd, bl, ub, stop, alloc, log, n=3, lanes=2, ceiling=None, power=None, tick_s=None, no_result=(), procs=None, **kw):
    """tick_s: simulated wall seconds per scheduling pass (time advances only while the runner sleeps, as in real operation)."""
    procs = {} if procs is None else procs
    tm = {"t": 1.0e6}

    def launch(spec):
        (rd / "units" / spec["uid"]).mkdir(parents=True, exist_ok=True)
        log.append(("launch", spec["uid"]))
        p = Fake(rd, spec["uid"], n.get(spec["uid"], 3) if isinstance(n, dict) else n, alloc.get(spec["uid"], 0.5), log, spec["uid"] in no_result)
        procs[spec["uid"]] = p
        return p

    def sleeper(s):
        tm["t"] += tick_s or 0.0
    pw = power or (lambda: {"ok": True, "ac": True, "pct": 100, "lid_closed": False})
    return R2.BlockRunner(rd, bl, ub, ceiling or stop + 0.5, stop, launch, power=pw, lanes=lanes, poll_s=0, power_wait_s=0, sleeper=sleeper,
                          live_pid=lambda rd_, u: None, clock=(lambda: tm["t"]) if tick_s else __import__("time").time,
                          terminate=lambda h: h.signals.append("TERM"), **kw)


def events(rd, kind=None):
    return [r for r in read_jsonl(rd / "JOURNAL.jsonl") if kind is None or r["event"] == kind]


def status(rd, u):
    f = rd / "units" / u / "result.json"
    return rj(f)["status"] if f.exists() else None


# G1 outstanding commitments delay the next admission; every block completes
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []
    bl = fake_blocks({"A": [("A1", None), ("A2", None)], "B": [("B1", None), ("B2", None)], "C": [("C1", None), ("C2", None)]})
    ub = {u: 1.5 for u in ("A1", "A2", "B1", "B2", "C1", "C2")}
    out = runner(rd, bl, ub, 7.0, {}, log).run()
    jr = read_jsonl(rd / "JOURNAL.jsonl")
    i_admit_C = next(i for i, r in enumerate(jr) if r["event"] == "admit" and r["block"] == "C")
    i_end_A = max(i for i, r in enumerate(jr) if r["event"] == "end" and r["uid"] in ("A1", "A2"))
    check("G1_all_done", out == "DONE" and all(status(rd, u) == "DONE" for u in ub), out)
    check("G1_outstanding_commitments_delay_admission", i_admit_C > i_end_A, [(r["event"], r.get("block") or r.get("uid")) for r in jr])
    check("G1_admission_commitments_recorded", all(r["commitments"] + r["block_ub"] <= 7.0 + 1e-12 for r in events(rd, "admit")))

# G1m mutation: drop the outstanding term -> block C would be admitted before A finishes (the test detects it)
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []

    class Mut(R2.BlockRunner):
        def commitments(self, exclude=None):
            return self.budget.spent() + sum(self.committed(u) for u in self.running)
    r = runner(rd, bl, ub, 7.0, {}, log)
    r.__class__ = Mut
    r.run()
    jr = read_jsonl(rd / "JOURNAL.jsonl")
    i_admit_C = next(i for i, x in enumerate(jr) if x["event"] == "admit" and x["block"] == "C")
    ends = [i for i, x in enumerate(jr) if x["event"] == "end" and x["uid"] in ("A1", "A2")]
    check("G1m_mutation_detected", not ends or i_admit_C < max(ends), "mutant admitted C only after A ended")

# G2 a block that can never fit: it and every later block -> NOT_RUN_BUDGET, no skipping ahead
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []
    bl2 = fake_blocks({"A": [("A1", None)], "B": [("B1", None), ("B2", None)], "C": [("C1", None)]})
    out = runner(rd, bl2, {"A1": 2.0, "B1": 4.0, "B2": 4.0, "C1": 0.5}, 7.0, {"A1": 1.0}, log).run()
    check("G2_stop_and_no_skip_ahead", out == "STOP_BUDGET_GUARD" and [e for e in log if e[0] == "launch"] == [("launch", "A1")]
          and status(rd, "B1") == status(rd, "B2") == status(rd, "C1") == "NOT_RUN_BUDGET", (out, log))
    check("G2_reason_recorded", "does not fit" in rj(rd / "units" / "C1" / "result.json")["guard"] and events(rd, "stop")[0]["block"] == "B")

# G3 overrun inside an admitted block: the next unit waits for running units, then -> NOT_RUN_BUDGET with the rest
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []
    bl3 = fake_blocks({"A": [("A1", None), ("A2", None), ("A3", None)]})
    out = runner(rd, bl3, {"A1": 1.0, "A2": 1.0, "A3": 1.0}, 3.5, {"A1": 2.0}, log, lanes=1).run()
    check("G3_overrun_stops_unit_guard", out == "STOP_BUDGET_GUARD" and status(rd, "A1") == "DONE" and status(rd, "A2") == "NOT_RUN_BUDGET"
          and status(rd, "A3") == "NOT_RUN_BUDGET", (out, log))

# G4 committed cost of a running unit grows with its elapsed allocation and blocks a launch that fitted at admission
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []
    bl4 = fake_blocks({"A": [("A1", None)], "B": [("B0", None), ("B1", "B0")]})
    out = runner(rd, bl4, {"A1": 1.0, "B0": 0.5, "B1": 1.0}, 4.0, {"A1": 0.5, "B0": 0.1, "B1": 0.1}, log, n={"A1": 20, "B0": 8, "B1": 2},
                 tick_s=450.0, ceiling=1000.0).run()
    check("G4_committed_grows_with_elapsed", out == "DONE" and log.index(("launch", "B1")) > log.index(("done", "A1"))
          and log.index(("done", "B0")) < log.index(("done", "A1")), log)

# G5 ceiling watchdog: the running unit is terminated before the ceiling (pass granularity 0.02 core-h < margin), charged; the rest is not run
with tempfile.TemporaryDirectory() as t:
    rd, log, procs = Path(t), [], {}
    bl5 = fake_blocks({"A": [("A1", None)], "B": [("B1", None)]})
    out = runner(rd, bl5, {"A1": 1.0, "B1": 1.0}, 3.5, {}, log, n=10 ** 6, tick_s=18.0, ceiling=4.0, procs=procs, lanes=1).run()
    led = read_jsonl(rd / "ledger.jsonl")
    tot = sum(x["alloc_core_h"] for x in led)
    check("G5_watchdog_terminates", out == "STOP_CEILING_WATCHDOG" and procs["A1"].signals == ["TERM"] and status(rd, "A1") == "TERMINATED_CEILING", (out, log))
    check("G5_terminated_unit_charged_and_ceiling_held", len(led) == 1 and led[0]["status"] == "TERMINATED_CEILING" and 4.0 - R2.WATCHDOG_MARGIN <= tot < 4.0, tot)
    check("G5_rest_not_run", status(rd, "B1") == "NOT_RUN_BUDGET" and ("launch", "B1") not in log)

# R4 a unit process that exits without result.json: FAILED_TECHNICAL, charged, not retried; its dependant -> NOT_APPLICABLE
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []
    bl6 = fake_blocks({"A": [("CFN", None), ("CF", "CFN"), ("CS", None)]})
    out = runner(rd, bl6, {"CFN": 1.0, "CF": 1.0, "CS": 1.0}, 10.0, {}, log, no_result={"CFN"}).run()
    led = read_jsonl(rd / "ledger.jsonl")
    check("R4_exit_without_result_failed_and_charged", status(rd, "CFN") == "FAILED_TECHNICAL" and any(x["status"] == "EXITED_WITHOUT_RESULT" for x in led))
    check("R4_dependant_not_applicable_and_no_retry", status(rd, "CF") == "NOT_APPLICABLE" and [e[1] for e in log if e[0] == "launch"].count("CFN") == 1
          and status(rd, "CS") == "DONE" and out == "DONE", (out, log))

# R5 battery / lid: no expensive launch at 40 %, none with the lid closed on battery; resumes on AC; running units never signalled
with tempfile.TemporaryDirectory() as t:
    rd, log, procs = Path(t), [], {}
    seq = [{"ok": True, "ac": False, "pct": 40, "lid_closed": False}] * 3 + [{"ok": True, "ac": False, "pct": 80, "lid_closed": True}] * 3 \
        + [{"ok": True, "ac": True, "pct": 80, "lid_closed": True}]
    it = {"i": 0}

    def pw():
        s = seq[min(it["i"], len(seq) - 1)]
        it["i"] += 1
        return s
    bl7 = fake_blocks({"A": [("A1", None), ("A2", None)]})
    out = runner(rd, bl7, {"A1": 1.0, "A2": 1.0}, 10.0, {}, log, power=pw, procs=procs).run()
    w = events(rd, "power_wait")
    first = next(i for i, e in enumerate(read_jsonl(rd / "JOURNAL.jsonl")) if e["event"] == "launch")
    check("R5_waits_recorded_battery_and_lid", any("paused" in x["reason"] and "40%" in x["reason"] for x in w) and any("lid closed" in x["reason"] for x in w), w)
    check("R5_first_launch_only_on_AC", read_jsonl(rd / "JOURNAL.jsonl")[first]["power"]["ac"] is True and out == "DONE")
    check("R5_running_units_never_signalled", all(not p.signals for p in procs.values()))
    src = Path(R2.__file__).read_text()
    check("R5_power_path_has_no_kill", "terminate" not in src.split("def wait_power")[1].split("def step")[0])

# R2 adoption of a live unit (never relaunched) and R1 interrupted-attempt charge exactly once
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t), []
    bl8 = fake_blocks({"A": [("A1", None), ("A2", None)]})
    j = O.Journal(rd / "JOURNAL.jsonl")
    j.add("admit", block="A", commitments=0.0, block_ub=2.0, stop=10.0)
    p = subprocess.Popen(["sleep", "2"])
    import time as _t
    j.rows()
    append_jsonl(rd / "JOURNAL.jsonl", {"event": "launch", "uid": "A1", "attempt": 1, "t": _t.time(), "pid": p.pid, "time": "x"})
    append_jsonl(rd / "JOURNAL.jsonl", {"event": "launch", "uid": "A2", "attempt": 1, "t": _t.time() - 360.0, "pid": 1, "time": "x"})
    (rd / "units" / "A2").mkdir(parents=True)
    (rd / "units" / "A2" / "opt").write_text("partial")
    r = runner(rd, bl8, {"A1": 1.0, "A2": 1.0}, 10.0, {}, log)
    r.live_pid = lambda rd_, u: p.pid if u == "A1" and p.poll() is None else None

    class _W(R2.BlockRunner):
        pass

    def wj_result_when_adopted_finishes():
        p.wait()
        wj(rd / "units" / "A1" / "result.json", {"uid": "A1", "status": "DONE", "alloc_core_h": 0.0})
    import threading
    th = threading.Thread(target=wj_result_when_adopted_finishes)
    th.start()
    r.poll_s = 0.2
    r.sleeper = _t.sleep
    out = r.run()
    th.join()
    led = read_jsonl(rd / "ledger.jsonl")
    ch = [x for x in led if x["status"] == "INTERRUPTED_ATTEMPT"]
    check("R2_live_unit_adopted_not_relaunched", ("launch", "A1") not in log and any(e["event"] == "adopt" and e["uid"] == "A1" for e in events(rd)), log)
    check("R1_interrupted_attempt_charged_once", len(ch) == 1 and ch[0]["unit"] == "A2" and ch[0]["alloc_core_h"] >= 360 * 4 / 3600 - 1e-9, ch)
    r2 = runner(rd, bl8, {"A1": 1.0, "A2": 1.0}, 10.0, {}, log)
    out2 = r2.run()
    check("R1_restart_charges_nothing_twice_and_relaunches_nothing", out == out2 == "DONE" and len(read_jsonl(rd / "ledger.jsonl")) == len(led)
          and [e for e in log if e[0] == "launch"] == [("launch", "A2")], (out, out2, log))


# ---------------------------------------------------------------------- E1 end-to-end on the mock backend (mock Release-1 pilot in scratch)
def mock_launcher(rd):
    def launch(spec):
        wj(rd / "specs" / f"{spec['uid']}.json", spec)
        be = MockBackend(actuator=(1, 2, 3)) if spec["family"] == "pyrimidine" else MockBackend()
        U.run_unit(spec, be, rd)
        return None
    return launch


with tempfile.TemporaryDirectory() as t:
    DR.run("G2", t)
    DR.run("G1", t)
    pilot, rd = Path(t) / "pilot", Path(t) / "release2"
    h0 = {str(p.relative_to(pilot)): sha256(p) for p in pilot.rglob("*") if p.is_file()}
    bl = R2.blocks(pilot)
    by = {s["uid"]: s for _, sp in bl for s in sp}
    ok = all(R2.strip_provenance(s) == f for (grp, c), (_, sp) in zip(R2.ORDER, bl) for s, f in zip(sp, R2.campaign_at(grp, pilot).t3c_specs(c)))
    check("E1_specs_equal_frozen_t3c_specs", ok and len(by) > 0, len(by))
    geo_ok = all(read_xyz(Path(s["start"]["from_dir"]) / "opt.xyz")[1].tolist() == read_xyz(pilot / "units" / s["start"]["from_unit"] / "opt.xyz")[1].tolist()
                 for s in by.values() if "from_dir" in s["start"])
    check("E1_seed_geometry_identical_to_frozen_source", geo_ok)
    # an interrupted earlier attempt of one CS unit (partial directory + journal launch row) must be charged and preserved
    cs = next(u for u in by if u.startswith("CS_T01"))
    (rd / "units" / cs).mkdir(parents=True)
    (rd / "units" / cs / "partial.txt").write_text("interrupted")
    j = O.Journal(rd / "JOURNAL.jsonl")
    j.add("admit", block="T01", commitments=0.0, block_ub=1.0, stop=51.5)
    append_jsonl(rd / "JOURNAL.jsonl", {"event": "launch", "uid": cs, "attempt": 1, "t": __import__("time").time() - 60, "pid": None, "time": "x"})
    ub = {u: 0.1 for u in by}
    br = R2.BlockRunner(rd, bl, ub, 52.0, 51.5, mock_launcher(rd), power=lambda: {"ok": True, "ac": True, "pct": 100, "lid_closed": False},
                        poll_s=0, sleeper=lambda s: None, live_pid=lambda a, b: None)
    out = br.run()
    res = {u: rj(rd / "units" / u / "result.json")["status"] for u in by}
    check("E1_all_units_done", out == "DONE" and set(res.values()) == {"DONE"}, (out, res))
    check("E1_partial_attempt_preserved_and_charged", any(p.name.startswith(cs + ".") for p in (rd / "_incomplete").iterdir())
          and sum(1 for x in read_jsonl(rd / "ledger.jsonl") if x["status"] == "INTERRUPTED_ATTEMPT") == 1)
    ev = R2.evaluate(pilot, rd, write=False)
    dets = [c for c, r in ev["candidates"].items() if r.get("decomposition_determinate") is not None]
    check("E1_evaluate_identity", dets and all(r["identity_error"] < 1e-9 for r in ev["candidates"].values() if "identity_error" in r), dets)
    check("E1_controls_never_eligible_for_3b", not ev["candidates"]["T06"].get("eligible_for_3b") and not ev["candidates"]["Q06"].get("eligible_for_3b"))
    h1 = {str(p.relative_to(pilot)): sha256(p) for p in pilot.rglob("*") if p.is_file()}
    check("E1_release1_directory_untouched", h0 == h1)
    n = len(read_jsonl(rd / "ledger.jsonl"))
    hr = {u: sha256(rd / "units" / u / "result.json") for u in by}
    out2 = R2.BlockRunner(rd, bl, ub, 52.0, 51.5, mock_launcher(rd), power=lambda: {"ok": True, "ac": True, "pct": 100, "lid_closed": False},
                          poll_s=0, sleeper=lambda s: None, live_pid=lambda a, b: None).run()
    check("E1_rerun_repeats_nothing", out2 == "DONE" and len(read_jsonl(rd / "ledger.jsonl")) == n and hr == {u: sha256(rd / "units" / u / "result.json") for u in by})
K.REF = REF0

# ---------------------------------------------------------------------- S checks on the real Release-1 pilot (read-only)
blr = R2.blocks()
check("S1_real_plan_27_units_frozen_specs", sum(len(sp) for _, sp in blr) == 27 and all(
    R2.strip_provenance(s) == f for (grp, c), (_, sp) in zip(R2.ORDER, blr) for s, f in zip(sp, R2.campaign_at(grp, R2.PILOT).t3c_specs(c))))
uids = [s["uid"] for _, sp in blr for s in sp]
check("S2_no_Q06_sensitivity_unit_in_plan", not any(u.startswith("T2S_") or u.startswith(("CFN_Q06_s2",)) for u in uids)
      and all(s["start"].get("from_unit") != "T1_Q06_s2" for _, sp in blr for s in sp))
_r2 = R2.R2DIR
with tempfile.TemporaryDirectory() as t:
    R2.R2DIR = Path(t)
    try:
        R2.approval()
        check("S3_refuses_without_approval", False)
    except SystemExit as e:
        check("S3_refuses_without_approval", "no Release-2 approval" in str(e))
    wj(Path(t) / "APPROVAL_R2.json", {"tier": "3a", "scope": {"order": [["G1", "T01"], ["G1", "T03"]]}})
    try:
        R2.approval()
        check("S3_refuses_scope_mismatch", False)
    except SystemExit as e:
        check("S3_refuses_scope_mismatch", "does not match" in str(e))
R2.R2DIR = _r2

out_f = Path(sys.argv[1]) if len(sys.argv) > 1 else S31 / "run/release2/tests/RELEASE2_TESTS.json"
wj(out_f, {"n": len(RES), "n_pass": sum(v["pass"] for v in RES.values()), "results": RES})
print(f"{sum(v['pass'] for v in RES.values())}/{len(RES)} PASS")
