"""Dry-run tests of the pipeline mechanics on the mock backend (zero QM, scratch directories only).
  rl_cdftrsp python -B stage31/tests/test_pipeline_dryrun.py   -> stage31/run/tests/DRYRUN.json"""
import json
import shutil
import sys
import tempfile
from datetime import datetime
from pathlib import Path

S31 = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31")
sys.path.insert(0, str(S31))
from isr31 import arms as AR, certify as CE, config as K, cost as C, decomp as D, dryrun as DR, isr as ISR  # noqa: E402
from isr31.io import read_jsonl, rj, sha256, wj  # noqa: E402
from isr31.qm import MockBackend  # noqa: E402
from isr31.units import run_unit  # noqa: E402

R = {}
REF0 = K.REF


def check(name, cond, detail=""):
    R[name] = {"pass": bool(cond), "detail": str(detail)[:500]}
    print(("PASS " if cond else "FAIL ") + name, "" if cond else str(detail)[:500])


def units_dir(t):
    return Path(t) / "pilot" / "units"


def hashes(t):
    return {p.parent.name: sha256(p) for p in units_dir(t).glob("*/result.json")}


# D1 refuse without approval
with tempfile.TemporaryDirectory() as t:
    from isr31 import cli
    try:
        cli.drive("G1", mode="inline", backend=MockBackend(), run_dir=Path(t) / "pilot", ac_check=False, approval={"groups": []})
        check("D1_refuses_without_approval", False, "drive ran")
    except SystemExit as e:
        check("D1_refuses_without_approval", "no approval" in str(e), e)
    check("D1_no_unit_written", not units_dir(t).exists())

# D2 full G1 flow, D3 restart is idempotent (no unit repeated)
with tempfile.TemporaryDirectory() as t:
    log = DR.run("G1", t)
    led = read_jsonl(Path(t) / "pilot" / "ledger.jsonl")
    res = {p.parent.name: rj(p) for p in units_dir(t).glob("*/result.json")}
    t1 = [u for u in res if u.startswith("T1_")]
    check("D2_G1_tier1_all_starts", len(t1) == sum(len(v["neutral_starts"]) for v in rj(K.LIB / "group1/build/BUILD_REPORT.json")["records"].values()), len(t1))
    check("D2_G1_tier2_every_candidate", all(f"T2N_{c}" in res for c in ("T01", "T02", "T03", "T04", "T05", "T06")))
    check("D2_G1_negative_control_tier3", "T06" in log["tier3_candidates"] and any(u.startswith("CS_T06") for u in res), log["tier3_candidates"])
    check("D2_ledger_one_row_per_executed_unit", len(led) == sum(1 for r in res.values() if r["status"] in ("DONE", "FAILED_TECHNICAL", "REUSED")), (len(led), len(res)))
    check("D2_ledger_alloc_and_cpu_separate", all({"alloc_core_h", "cpu_core_h", "cpu_over_wall", "start_time", "end_time"} <= set(x) for x in led))
    h0 = hashes(t)
    DR.run("G1", t)
    check("D3_rerun_repeats_nothing", len(read_jsonl(Path(t) / "pilot" / "ledger.jsonl")) == len(led) and hashes(t) == h0)

# D4 interruption mid-campaign: completed results untouched, partial unit preserved and resumed
with tempfile.TemporaryDirectory() as t:
    try:
        DR.run("G1", t, backend=MockBackend(crash_on={"T1_T03_s1"}))
        check("D4_crash_simulated", False)
    except KeyboardInterrupt:
        check("D4_crash_simulated", True)
    before = hashes(t)
    check("D4_no_result_for_interrupted_unit", not (units_dir(t) / "T1_T03_s1" / "result.json").exists())
    DR.run("G1", t)
    after = hashes(t)
    check("D4_completed_results_untouched", all(after[k] == v for k, v in before.items()), [k for k, v in before.items() if after.get(k) != v])
    check("D4_partial_attempt_preserved", any(p.name.startswith("T1_T03_s1.") for p in (Path(t) / "pilot" / "_incomplete").iterdir()))
    check("D4_resumed_unit_completed", rj(units_dir(t) / "T1_T03_s1" / "result.json")["status"] == "DONE")

# D5 technical failure is isolated and never retried automatically
with tempfile.TemporaryDirectory() as t:
    DR.run("G1", t, backend=MockBackend(fail_on={"T1_T02_s1", "T1_T02_s2"}))
    res = {p.parent.name: rj(p) for p in units_dir(t).glob("*/result.json")}
    check("D5_failed_units_recorded", res["T1_T02_s1"]["status"] == "FAILED_TECHNICAL" and "simulated" in res["T1_T02_s1"]["error"])
    check("D5_failure_does_not_block_others", "T2N_T01" in res and not any(u.startswith("T2N_T02") for u in res))
    n = len(read_jsonl(Path(t) / "pilot" / "ledger.jsonl"))
    DR.run("G1", t)
    check("D5_failed_unit_not_retried", len(read_jsonl(Path(t) / "pilot" / "ledger.jsonl")) == n and rj(units_dir(t) / "T1_T02_s1" / "result.json")["status"] == "FAILED_TECHNICAL")

# D6 strict reservation: nothing launches beyond the stop
with tempfile.TemporaryDirectory() as t:
    DR.run("G1", t, approval={"ceiling": 1e-6, "stop": 1e-7, "groups": ["G1"]})
    res = {p.parent.name: rj(p) for p in units_dir(t).glob("*/result.json")}
    check("D6_all_NOT_RUN_BUDGET", res and all(r["status"] == "NOT_RUN_BUDGET" for r in res.values()) and not (Path(t) / "pilot" / "ledger.jsonl").exists(),
          {k: v["status"] for k, v in list(res.items())[:5]})

# D7 Group 2: own reference first; gate pass -> candidates; matched reference never in Tier 3
with tempfile.TemporaryDirectory() as t:
    log = DR.run("G2", t)
    ref = rj(Path(t) / "reference" / "pyrimidine" / "REFERENCE.json")
    check("D7_reference_gate_evaluated", "gate" in ref and ref["gate"]["pass"], ref.get("gate"))
    check("D7_family_from_own_reference", ref["family"]["actuator"] == [1, 2, 3] and abs(ref["family"]["s_B"] - K.TRIAZINE.s_B) > 0.1, ref["family"]["s_B"])
    check("D7_parent_symmetry_clause_in_gate", ref["gate"]["clauses"].get("parent_symmetry_le_0.1") is True and abs(ref["family"]["delta_rel_parent"]) < 1e-6, ref["gate"])
    res = {p.parent.name: rj(p) for p in units_dir(t).glob("*/result.json")}
    check("D7_candidates_ran_after_gate", "T2N_Q02" in res and not any(u.startswith(("T1_Q00", "T2N_Q00")) for u in res))
    check("D7_reference_molecules_not_in_tier3", "Q07" not in log["tier3_candidates"], log["tier3_candidates"])
K.REF = REF0

# D8 Group 2 gate failure stops the group (no site dependence in the mock -> no functional actuator)
with tempfile.TemporaryDirectory() as t:
    log = DR.run("G2", t, backend=MockBackend(actuator=(1, 2, 3), site_dependent=False))
    res = {p.parent.name for p in units_dir(t).glob("*/result.json")}
    check("D8_gate_failure_stops_group2", "stop" in log and not any(u.startswith("T1_Q") for u in res), log.get("stop"))
K.REF = REF0

# D9 reuse of completed QM: REUSED, zero cost, backend never called
with tempfile.TemporaryDirectory() as t:
    be = MockBackend()
    r = run_unit({"uid": "REUSE_tzH1", "kind": "reuse", "source": "stage27/run/sp/tzH1", "start": {}}, be, t)
    check("D9_reuse_zero_cost_no_qm", r["status"] == "REUSED" and r["alloc_core_h"] == 0.0 and not be.calls)

# D10 sleep accounting from a pmset log excerpt (the Stage-30 P2 pattern)
txt = """2026-10-21 17:26:10 -0500 Sleep               \tEntering Sleep state due to 'Clamshell Sleep':TCPKeepAlive=active Using Batt (Charge:80%) 3300 secs
2026-10-21 18:21:05 -0500 Wake                \tDarkWake to FullWake from Deep Idle [CDNVA] : due to UserActivity Assertion Using AC (Charge:79%) 54 secs
2026-10-21 20:40:17 -0500 Sleep               \tEntering DarkWake state due to 'Clamshell Sleep':TCPKeepAlive=active Using AC (Charge:100%)"""
iv = C.sleep_intervals(C.pmset_events(txt))
ov = C.sleep_overlap_s(datetime(2026, 10, 21, 17, 0), datetime(2026, 10, 21, 18, 30), iv)
check("D10_sleep_interval_detected", len(iv) == 1 and abs(ov - 3295) < 1, (iv, ov))
check("D10_darkwake_on_AC_not_counted_as_sleep", all(a.hour != 20 for a, _ in iv))

# D11 decomposition: identity enforced; physical inconsistency detected
d = D.decompose(-28.0, -20.0, -11.0, -11.07, -3.44)
check("D11_identity", abs(d["A"] + d["C"] + d["R"] - d["N"]) < 1e-12)
mk = lambda e, a, cl=None, conf="x": {"E_LE_kJ": e, "actuator": a, "clamp": cl, "conformer": conf}
sp = {"rel": {"t": mk(0.0, 126.0), "o": mk(0.0, 116.0)}, "X": {"t": mk(-1.0, 120.0, 120.0), "o": mk(3.0, 120.0, 120.0)},
      "CF": {"t": mk(5.0, 118.4, 118.4, "y"), "o": mk(4.0, 118.4, 118.4)}}
det, ch = D.consistency(sp)
check("D11_negative_clamp_cost_and_conformer_mix_flagged", not det and not ch["clamp_cost_nonneg_t"] and not ch["same_conformer_family_t"], ch)

# D12 certification generalised to a family with positive target direction (sigma = +1)
fam = K.Family(name="toy", core_labels=[], sites={}, target_site="a", other_site="b", actuator=[0, 1, 2], actuator_kind="angle", status="FROZEN",
               c0=120.0, dc_star=2.0, s_B=4.0, ddelta_plus=8.0, tau=4.0)
ev = {"rho": 0.8, "N": 9.0, "N_pbe0": 9.3, "A_pred": 6.4, "decomp": {"A": 6.0, "N": 9.0}, "decomp_pbe0": {"A": 6.1}, "decomposition_determinate": True,
      "states_ok": True, "minima": {"n": "VERIFIED_MINIMUM"}, "lowest_declared_conformers": True, "replica_dE": 0.001,
      "thermo": {"ddG_by_T": {"298.15": 8.5, "400.00": 8.4}, "ddG298_primary": 8.5, "qrrho298": 8.4}}
c = CE.evaluate(ev, fam)
check("D12_sigma_plus_E1_pass", c["verdict"] == "E1 (PASS)", c)
c2 = CE.evaluate({**ev, "replica_dE": 0.2}, fam)
check("D12_replica_over_0.05_fails_V7", c2["verdict"] == "NOT_E1 (FAIL)" and "V7" in c2["failed"], c2["failed"])
c3 = CE.evaluate({k: v for k, v in ev.items() if k != "thermo"}, fam)
check("D12_missing_thermo_not_determinable", c3["verdict"] == "E1_NOT_DETERMINABLE" and "V6" in c3["unperformed"], c3["unperformed"])

# D13 reference gate rejects a family without a functional actuator
g = ISR.reference_gate(ISR.family_response({"minus": (1.0, 1.1), "zero": (0.0, 0.0), "plus": (-1.2, -1.0)}, 2.0))
check("D13_weak_family_rejected", not g["pass"] and not g["clauses"]["abs_ddelta_plus_ge_3"], g)

# D14 arms replay: the ISR arm pays its guidance; exhaustive cost is the sum; budget points are monotone
T = {f"c{i}": {"c1": 1.0, "c2": 2.0, "c3": 5.0, "N": n, "rho": r, "A_pred": a, "dangle_target_N": r * 2.56, "features": {"sigma_p": s},
               "target_met": n <= -6.66, "e1": e} for i, (n, r, a, s, e) in enumerate([(-15, 0.9, -12, -0.2, True), (-8, 0.1, -1, 0.3, False),
                                                                                       (-3, 0.6, -8, -0.1, False), (2, -0.2, 3, 0.4, False)])}
cmp_ = AR.compare(T, -6.66, guidance_cost=2.0, chem_prior_mean=AR.chem_prior([{"features": {"sigma_p": 0.1}, "N": -5.0}, {"features": {"sigma_p": -0.2}, "N": -9.0}]))
check("D14_exhaustive_cost_is_sum", abs(cmp_["exhaustive_core_h"] - (4 * 3 + 5)) < 1e-9, cmp_["exhaustive_core_h"])  # Tier 3 only for the E1-eligible pick
check("D14_isr_pays_guidance", cmp_["curves"]["ISR"][0][0] == 2.0 + 4 * 1.0, cmp_["curves"]["ISR"][0])
bp = cmp_["budget_points"]
check("D14_budget_points_monotone", all(bp["25%"][a]["target"] <= bp["50%"][a]["target"] <= bp["100%"][a]["target"] for a in ("EXH", "CHEM", "GEOM", "ISR")))

# ---------------------------------------------------------------------- battery-aware power policy (Release 1 secs. 6-7)
from isr31 import cli, units as U  # noqa: E402

N_T1_G1 = sum(len(v["neutral_starts"]) for v in rj(K.LIB / "group1/build/BUILD_REPORT.json")["records"].values())


def power_seq(states):
    """Power function returning the given states in turn (the last one repeats); records what was returned last."""
    box = {"i": 0, "last": None}

    def f():
        st = states[min(box["i"], len(states) - 1)]
        box["i"] += 1
        box["last"] = st
        if isinstance(st, BaseException):
            raise st
        return st
    return f, box


AC, BAT = (lambda: {"ok": True, "ac": True, "pct": 100}), (lambda pct: {"ok": True, "ac": False, "pct": pct})


def drive_with_power(t, states, wrap_launch=None):
    f, box = power_seq(states)
    _ps, _sleep, _ru = U.power_state, U.time.sleep, U.run_unit
    U.power_state, U.time.sleep = f, (lambda s: None)
    if wrap_launch:
        U.run_unit = wrap_launch(_ru, box)
    try:
        K.REF = Path(t) / "reference"
        cli.drive("G1", mode="inline", backend=MockBackend(), run_dir=Path(t) / "pilot", ac_check=True, approval=DR.APPROVAL, isr_setup_fn=DR.stub_isr)
    finally:
        U.power_state, U.time.sleep, U.run_unit = _ps, _sleep, _ru
        K.REF = REF0
    return box


def all_done(t):
    res = {p.parent.name: rj(p) for p in units_dir(t).glob("*/result.json")}
    return res, (all(f"T2N_{c}" in res for c in ("T01", "T02", "T03", "T04", "T05", "T06"))
                 and len([u for u in res if u.startswith("T1_")]) == N_T1_G1 and all(r["status"] == "DONE" for r in res.values()))


# D15 policy table (frozen thresholds: >= 50 % launch; 25-50 % inexpensive only; < 25 % nothing; unreadable -> wait)
P = U.launch_permitted
cases = [(AC(), 1.0, True), (BAT(50), 1.0, True), (BAT(96), 1.0, True), (BAT(49), 1.0, False), (BAT(49), 0.01, True), (BAT(25), 0.049, True),
         (BAT(25), 0.05, False), (BAT(24), 0.001, False), (BAT(0), 0.001, False), ({"ok": False, "ac": False, "pct": None}, 0.001, False),
         ({"ok": True, "ac": False, "pct": None}, 0.001, False)]
check("D15_policy_table", all(P(st, pr)[0] is exp for st, pr, exp in cases), [(st, pr, P(st, pr)) for st, pr, exp in cases if P(st, pr)[0] is not exp])
check("D15_parse_pmset", U.power_state()["ok"] and isinstance(U.power_state()["pct"], int), U.power_state())

# D16 AC -> battery -> low battery -> recovery during a whole G1 flow: waits recorded, no launch outside the policy, nothing abandoned
with tempfile.TemporaryDirectory() as t:
    seq = [AC()] * 6 + [BAT(70)] * 6 + [BAT(40)] * 4 + [BAT(20)] * 4 + [BAT(55)]
    viol = []

    def wrap(ru, box):
        def g(spec, backend, run_dir):
            st = box["last"]
            if not (st["ac"] or st["pct"] >= 25):
                viol.append((spec["uid"], st))
            return ru(spec, backend, run_dir)
        return g
    drive_with_power(t, seq, wrap)
    res, ok = all_done(t)
    plan = rj(Path(t) / "pilot" / "PLAN.json")
    reasons = [w["reason"] for w in plan.get("power_waits", [])]
    check("D16_low_battery_waits_recorded", any("paused" in r for r in reasons) and any("< 25%" in r for r in reasons), reasons)
    check("D16_no_launch_below_floor", not viol, viol)
    check("D16_resumes_and_abandons_nothing", ok, sorted(res)[:8])
    check("D16_no_unit_marked_by_power", not any(r["status"] in ("NOT_RUN_BUDGET", "NOT_APPLICABLE") for r in res.values()))

# D17 running units are never signalled when power drops; new launches wait for recovery, then everything finishes
with tempfile.TemporaryDirectory() as t:
    class FakeProc:
        def __init__(self, n):
            self.n, self.signals = n, []

        def poll(self):
            self.n -= 1
            return 0 if self.n <= 0 else None

        def terminate(self):
            self.signals.append("terminate")

        def kill(self):
            self.signals.append("kill")

        def send_signal(self, sig):
            self.signals.append(sig)

    procs, launch_state = {}, {}
    f, box = power_seq([AC(), AC()] + [BAT(10)] * 8 + [BAT(30)] * 3 + [BAT(60)])

    class S(U.Scheduler):
        def _launch(self, spec):
            wj(self.run_dir / "specs" / f"{spec['uid']}.json", spec)
            launch_state[spec["uid"]] = box["last"]
            procs[spec["uid"]] = FakeProc(6)
            return procs[spec["uid"]]
    rd = Path(t) / "run"
    sch = S(rd, C.Budget(65.0, 64.5, [rd / "ledger.jsonl"]), lambda s: 0.2, mode="subprocess", lanes=3, poll_s=0, power=f, power_wait_s=0)   # 3 lanes: U2 is gated while U0, U1 run
    sch.run([{"uid": f"U{i}"} for i in range(4)], lambda s: True, "TEST")
    plan = rj(rd / "PLAN.json")
    check("D17_running_units_never_signalled", procs and all(not p.signals for p in procs.values()), {u: p.signals for u, p in procs.items()})
    check("D17_running_units_completed_during_low_battery", all(p.n <= 0 for p in procs.values()))
    check("D17_later_launches_waited_for_recovery", set(procs) == {"U0", "U1", "U2", "U3"} and all(launch_state[u]["ac"] or launch_state[u]["pct"] >= 50
                                                                                                     for u in ("U2", "U3")), launch_state)
    check("D17_wait_logged_with_running_units", any(w["running_at_start"] for w in plan["power_waits"]), plan["power_waits"][:2])
    src = Path(U.__file__).read_text()
    check("D17_scheduler_has_no_kill_path", not any(k in src for k in (".terminate(", ".kill(", "send_signal(", "os.kill(")))

# D18 interruption while waiting on low battery: nothing is marked, nothing repeats; a restart on AC completes the flow
with tempfile.TemporaryDirectory() as t:
    try:
        drive_with_power(t, [AC()] * 10 + [BAT(15)] * 3 + [KeyboardInterrupt()])
        check("D18_interrupt_simulated", False)
    except KeyboardInterrupt:
        check("D18_interrupt_simulated", True)
    res0 = {p.parent.name: sha256(p) for p in units_dir(t).glob("*/result.json")}
    n0 = len(read_jsonl(Path(t) / "pilot" / "ledger.jsonl"))
    check("D18_nothing_marked_during_wait", all(rj(units_dir(t) / u / "result.json")["status"] == "DONE" for u in res0) and n0 == len(res0), (n0, len(res0)))
    drive_with_power(t, [AC()])
    res, ok = all_done(t)
    led = read_jsonl(Path(t) / "pilot" / "ledger.jsonl")
    check("D18_restart_completes", ok)
    check("D18_completed_results_untouched", all(sha256(units_dir(t) / u / "result.json") == h for u, h in res0.items()))
    check("D18_no_unit_repeated", len(led) == len({x["uid"] for x in led}) == len(res), (len(led), len(res)))

# D19 recovery after system sleep: pmset sleep intervals are parsed and the overlap with a unit is reported (allocated wall stays binding)
log_txt = """2026-10-22 14:00:00 -0500 Sleep               \tEntering Sleep state due to 'Clamshell Sleep':TCPKeepAlive=active Using Batt (Charge:60%) 600 secs
2026-10-22 14:10:00 -0500 Wake                \tWake from Deep Idle [CDNVA] : due to lid Using BATT (Charge:59%) 100 secs
2026-10-22 14:20:00 -0500 Sleep               \tEntering DarkWake state due to 'Software Sleep pid=429':TCPKeepAlive=active Using AC (Charge:95%)
"""
iv = C.sleep_intervals(C.pmset_events(log_txt))
ov = C.sleep_overlap_s(datetime(2026, 10, 22, 13, 55), datetime(2026, 10, 22, 14, 30), iv)
check("D19_sleep_interval_parsed", len(iv) == 1 and abs(ov - 600) < 1e-9, (iv, ov))
# ---------------------------------------------------------------------- R1-B2 budget guard (Release 1 sec. 8)
import subprocess as SP  # noqa: E402
from isr31.io import append_jsonl  # noqa: E402


class LedgerProc:
    """Fake unit process: finishes after n polls and then books `alloc` core-h in the ledger (as a real unit would)."""

    def __init__(self, n, ledger, uid, alloc, log):
        self.n, self.ledger, self.uid, self.alloc, self.log, self.signals = n, ledger, uid, alloc, log, []

    def poll(self):
        if self.n > 0:
            self.n -= 1
            if self.n == 0:
                append_jsonl(self.ledger, {"uid": self.uid, "status": "DONE", "alloc_core_h": self.alloc})
                self.log.append(("done", self.uid))
        return 0 if self.n == 0 else None

    def terminate(self):
        self.signals.append("terminate")

    kill = terminate


def guard_sched(rd, stop, proj, committed, alloc, log, lanes=2):
    class S(U.Scheduler):
        def _launch(self, spec):
            wj(self.run_dir / "specs" / f"{spec['uid']}.json", spec)
            log.append(("launch", spec["uid"]))
            return LedgerProc(4, rd / "ledger.jsonl", spec["uid"], alloc, log)
    return S(rd, C.Budget(stop + 0.5, stop, [rd / "ledger.jsonl"]), proj, mode="inline", lanes=lanes, poll_s=0, ac_check=False,
             committed=committed, guard_stop=True)


# D20 a unit that does not fit waits while others run; once nothing runs and it still does not fit, it and every later unit -> NOT_RUN_BUDGET
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t) / "run", []
    guard_sched(rd, 2.5, lambda s: 1.0, None, 1.0, log).run([{"uid": f"U{i}"} for i in range(4)], lambda s: True, "G")
    st = {u: rj(rd / "units" / u / "result.json")["status"] for u in ("U2", "U3") if (rd / "units" / u / "result.json").exists()}
    check("D20_guard_waits_then_stops", [e for e in log if e[0] == "launch"] == [("launch", "U0"), ("launch", "U1")]
          and st == {"U2": "NOT_RUN_BUDGET", "U3": "NOT_RUN_BUDGET"}, (log, st))
    check("D20_guard_reason_recorded", "guard" in rj(rd / "units" / "U2" / "result.json") and "stopped at U2" in rj(rd / "units" / "U3" / "result.json")["guard"])
with tempfile.TemporaryDirectory() as t:                                # same queue, units book nothing: U2 fits after U0/U1 finish
    rd, log = Path(t) / "run", []
    guard_sched(rd, 2.5, lambda s: 1.0, None, 0.0, log).run([{"uid": f"U{i}"} for i in range(4)], lambda s: True, "G")
    ln = [e[1] for e in log if e[0] == "launch"]
    check("D20_guard_launches_after_running_finish", ln == ["U0", "U1", "U2", "U3"] and log.index(("launch", "U2")) > log.index(("done", "U0")), log)

# D21 committed cost of running units counts in the reservation (here 2.0 each, > projection)
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t) / "run", []
    seen = []
    guard_sched(rd, 2.5, lambda s: 1.0, lambda spec, el: (seen.append(el), 2.0)[1], 0.0, log).run([{"uid": "U0"}, {"uid": "U1"}], lambda s: True, "G")
    check("D21_committed_blocks_concurrent_launch", log.index(("launch", "U1")) > log.index(("done", "U0")) and all(e >= 0 for e in seen) and seen, log)

# D22 a live unit process left by a previous driver is adopted (reserved, never re-launched, never signalled)
with tempfile.TemporaryDirectory() as t:
    rd, log = Path(t) / "run", []
    (rd / "specs").mkdir(parents=True)
    wj(rd / "specs" / "U0.json", {"uid": "U0"})
    sh = SP.run(["sh", "-c", f"'{sys.executable}' -c 'import time; time.sleep(3)' isr31.cli unit '{rd}' U0 >/dev/null 2>&1 & echo $!"],
                capture_output=True, text=True)                          # detached like a unit orphaned by a previous driver
    dpid = int(sh.stdout.split()[0])

    class S(U.Scheduler):
        def _launch(self, spec):
            wj(self.run_dir / "specs" / f"{spec['uid']}.json", spec)
            log.append(spec["uid"])
            return LedgerProc(2, rd / "ledger.jsonl", spec["uid"], 0.0, [])
    sch = S(rd, C.Budget(10, 9.5, [rd / "ledger.jsonl"]), lambda s: 1.0, mode="subprocess", lanes=2, poll_s=0.2, ac_check=False, guard_stop=True)
    sch.run([{"uid": "U0"}, {"uid": "U1"}], lambda s: True, "G")
    plan = rj(rd / "PLAN.json")
    check("D22_live_unit_adopted_not_relaunched", log == ["U1"] and any(d.get("adopted_live_pid") == dpid for d in plan["decisions"]), (log, plan["decisions"]))
    check("D22_scheduler_waited_for_adopted_unit", U.PidHandle(dpid).poll() == 0)

wj(Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/release2/preflight/suites/DRYRUN.json"), {"n": len(R), "n_pass": sum(v["pass"] for v in R.values()), "results": R})
print(f"{sum(v['pass'] for v in R.values())}/{len(R)} PASS")
