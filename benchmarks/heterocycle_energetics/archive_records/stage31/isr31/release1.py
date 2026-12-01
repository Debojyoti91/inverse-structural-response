"""Stage-31 Release 1 driver (RELEASE1_EXECUTION.md). Scope: Group-2 reference, Tier 1 and Tier 2 for both groups. Tier 3 is never called.
Frozen order: G2 reference -> T1 G2 (+T1SP) -> T1 G1 (+T1SP) -> T2 G2 -> [memory benchmark gate] -> T2 G1, library order.
  run      execute up to the next stop point (reference gate, benchmark gate, budget, end); resumable, never repeats a completed unit
  bench    the authorised memory comparison on the first required direct-SCF single point (zero repeat of that unit)
  status   zero-QM progress summary"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from . import config as K
from . import cost as C
from .cli import GROUPS, lib_rows, projector, ready_factory
from .io import append_jsonl, now, read_jsonl, rj, wj
from .units import Scheduler, launch_permitted, power_state

RUN = K.RUN / "pilot"
OPS = RUN / "OPS.json"
LOG = RUN / "RELEASE1_LOG.json"
BENCH_MAXMEM = 48000
CRIT = {"max_abs_dE_Eh": 1e-8, "max_gap_diff_eV": 1e-4, "min_speedup": 1.5, "max_peak_rss_frac_ram_at_largest": 0.30}
LARGEST_AUG_NBF = 434                      # largest Release-1 species (T03 N-protonated cation 425 bf; margin to 434)


def missing(specs):
    """uids of a phase without a result.json (R1 sec. 6: a phase must be complete before anything that depends on it is planned)"""
    return [s["uid"] for s in specs if not (RUN / "units" / s["uid"] / "result.json").exists()]


B2 = RUN / "BUDGET_R1B2.json"            # budget amendment R1-B2 (sec. 8): separate from APPROVAL.json and from the scientific freeze
GUARD_RATE_FACTOR, GUARD_NEUTRAL_STEP_FACTOR = 1.10, 2


def amend_b2():
    """Write BUDGET_R1B2.json once: the approved ceiling/stop and the guard constants frozen from units measured before this point."""
    if B2.exists():
        raise SystemExit(f"{B2} exists; the amendment is written once")
    from .cli import spec_symbols
    m = C.fit_model()
    comp = lambda ns, na: (m["step"]["a"] * ns ** m["step"]["b"], m["stab"]["a"] * ns ** m["stab"]["b"], m["sp_incore"]["a"] * na ** m["sp_incore"]["b"])
    rows = []
    for p in sorted((RUN / "units").glob("T2*/result.json")):
        r = rj(p)
        if r.get("status") != "DONE" or not r.get("L_E", {}).get("incore") or r.get("maxmem_mb") != BENCH_MAXMEM and not r["candidate"].startswith("Q06"):
            continue
        sy = spec_symbols(rj(RUN / "specs" / f"{r['uid']}.json"), RUN)
        a, b, c = comp(C.nbf(sy, "svp"), C.nbf(sy, "aug"))
        t = r["timing_s"]
        rows.append({"uid": r["uid"], "candidate": r["candidate"], "charge": r["charge"], "steps": r["opt_steps"], "r_step": t["opt"] / r["opt_steps"] / a,
                     "r_stab": t["stab"] / b, "r_sp": t["sp_b3lyp"] / c, "alloc_core_h": r["alloc_core_h"]})
    g1 = [x for x in rows if x["candidate"].startswith("T")]
    q06 = [x for x in rows if x["candidate"] == "Q06" and x["charge"] == 1]
    g = {"r_step": max(x["r_step"] for x in g1), "r_stab": max(x["r_stab"] for x in g1), "r_sp": max(x["r_sp"] for x in g1),
         "steps_cation": max(x["steps"] for x in g1 if x["charge"] == 1),
         "steps_neutral": GUARD_NEUTRAL_STEP_FACTOR * max(x["steps"] for x in g1 if x["charge"] == 0),
         "slow_scf_candidates": ["T06"], "slow_scf_r_stab": max(x["r_stab"] for x in q06), "slow_scf_r_sp": max(x["r_sp"] for x in q06),
         "rate_factor": GUARD_RATE_FACTOR}
    wj(B2, {"amendment": "R1-B2", "approved": now(), "ceiling": 77.0, "stop": 76.5, "previous": {"ceiling": 65.0, "stop": 64.5},
            "justification": "complete the prospectively frozen Release-1 cohort incl. the T06 chemistry control, given measured Group-1 cation optimisation costs",
            "guard": g, "calibration_units": rows,
            "rule": "launch iff spent + sum(committed of running) + UB(unit) <= stop; committed = max(UB, 1.10 x elapsed allocated); "
                    "a unit that does not fit waits while anything runs, else it and every later unit -> NOT_RUN_BUDGET and launches stop"})
    print(json.dumps(rj(B2)["guard"], indent=1))


def guard_fns():
    """(upper_bound(spec), committed(spec, elapsed_s)) from the frozen R1-B2 constants."""
    from .cli import spec_symbols
    g, m = rj(B2)["guard"], C.fit_model()

    def ub(spec):
        sy = spec_symbols(spec, RUN)
        if sy is None:
            return 0.0
        ns, na = C.nbf(sy, "svp"), C.nbf(sy, "aug")
        slow = spec.get("candidate") in g["slow_scf_candidates"] and spec["charge"] == 1
        steps = g["steps_cation"] if spec["charge"] == 1 else g["steps_neutral"]
        w = steps * m["step"]["a"] * ns ** m["step"]["b"] * g["r_step"] \
            + m["stab"]["a"] * ns ** m["stab"]["b"] * (g["slow_scf_r_stab"] if slow else g["r_stab"]) \
            + m["sp_incore"]["a"] * na ** m["sp_incore"]["b"] * (g["slow_scf_r_sp"] if slow else g["r_sp"])
        return g["rate_factor"] * w * K.THREADS / 3600

    def committed(spec, elapsed_s):
        return max(ub(spec), 1.10 * elapsed_s * K.THREADS / 3600)
    return ub, committed


def ops():
    return rj(OPS) if OPS.exists() else {"maxmem_mb": None, "history": []}


def log(entry):
    L = rj(LOG) if LOG.exists() else {"started": now(), "entries": []}
    L["entries"].append({"time": now(), **entry})
    wj(LOG, L)


def wait_power(projection):
    """Battery-aware launch gate for the driver's own launches (R1 setup, benchmark); same policy as the scheduler (section 7)."""
    n = 0
    while True:
        st = power_state()
        ok, why = launch_permitted(st, projection)
        if ok:
            return
        if n % 20 == 0:
            log({"power_wait": why, "state": st})
        n += 1
        time.sleep(30)


def scheduler(model, budget):
    return Scheduler(RUN, budget, projector(model, RUN), mode="subprocess", ac_check=True)


def campaign(group, fam):
    from .workflow import Campaign
    g = GROUPS[group]
    br = g["lib"] / "build" / "BUILD_REPORT.json"
    camp = Campaign(RUN, fam, br, [r["id"] for r in lib_rows(group) if r.get("tier3_negative_control") == "yes"])
    cand = [c for c, v in camp.build.items() if v["valid"] and c != g["parent"]]
    return camp, cand


def run():
    appr = rj(RUN / "APPROVAL.json")
    if B2.exists():
        appr = {**appr, **{k: rj(B2)[k] for k in ("ceiling", "stop")}}
    o = ops()
    if o["maxmem_mb"]:
        os.environ["ISR31_MAXMEM_MB"] = str(o["maxmem_mb"])
    model = C.fit_model()
    budget = C.Budget(appr["ceiling"], appr["stop"], [RUN / "ledger.jsonl", K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl"])
    sch = scheduler(model, budget)
    ready = ready_factory(RUN)
    # ---- Group-2 reference
    from .reference import Reference
    g2 = GROUPS["G2"]
    ref = Reference("pyrimidine", g2["lib"] / "build" / "BUILD_REPORT.json", g2["parent"])
    ref.run = RUN
    if not (ref.dir / "isr_setup" / "pyrimidine" / "system.json").exists():
        from .projection import isr_setup_projection
        from .io import read_xyz
        proj = isr_setup_projection(read_xyz(ref.parent_xyz)[0])[0]
        if not budget.allows(proj, 0.0):
            log({"R1": "NOT_RUN_BUDGET"}); return "STOP_BUDGET"
        wait_power(proj)
        t0 = time.time()
        r = ref.run_isr_setup()
        (ref.dir / "isr_setup_stdout.log").write_text(r.stdout[-20000:] + "\n--- stderr ---\n" + r.stderr[-20000:])
        log({"R1_isr_setup": r.returncode, "wall_s": time.time() - t0})
        if r.returncode != 0 or not (ref.dir / "isr_setup" / "pyrimidine" / "system.json").exists():
            return "STOP_R1_FAILED"
    if ref.actuator() is None:
        r = subprocess.run(ref.actuator_cmd(), cwd=str(K.S31), capture_output=True, text=True)
        log({"R2_actuator_screen": r.returncode, "stderr": r.stderr[-2000:]})
        if ref.actuator() is None:
            return "STOP_R2_FAILED"
    specs = ref.specs()
    sch.run(specs[:1], ready, "REF")
    sch.run([ref.resolve_clamps(s) for s in specs[1:]], ready, "REF")
    ev = ref.evaluate()
    log({"R4": {k: ev.get(k) for k in ("status", "gate", "missing")}})
    fam2 = K.family("pyrimidine")
    g2_ok = fam2.status == "REFERENCE_MEASURED"
    if ev.get("status") != "EVALUATED":
        return "STOP_REFERENCE_INCOMPLETE"
    if not (RUN / "SMOKE_OK.json").exists():                           # RELEASE1_EXECUTION section 3: verified before Tier 1
        return "STOP_SMOKE_CHECK"
    # ---- Tier 1 (G2 only if its gate passed)
    fam1 = K.family("124triazine")
    camps = {}
    if g2_ok:
        camps["G2"] = campaign("G2", fam2)
    camps["G1"] = campaign("G1", fam1)
    for grp in ("G2", "G1"):
        if grp not in camps:
            continue
        camp, cand = camps[grp]
        for tag, fn in ((f"T1:{grp}", camp.t1_specs), (f"T1SP:{grp}", camp.t1sp_specs)):
            sp = [s for c in cand for s in fn(c)]
            sch.run(sp, ready, tag)
            if missing(sp):
                log({"stop": f"INCOMPLETE {tag}", "missing": missing(sp)}); return f"STOP_INCOMPLETE {tag}"
    # ---- Tier 2 G2
    if "G2" in camps:
        camp, cand = camps["G2"]
        sp = [s for c in cand if camp.kept_neutral(c) for s in camp.t2_specs(c)]
        sch.run(sp, ready, "T2:G2")
        if missing(sp):
            log({"stop": "INCOMPLETE T2:G2", "missing": missing(sp)}); return "STOP_INCOMPLETE T2:G2"
    # ---- memory benchmark gate before the expensive Tier-2 G1
    camp, cand = camps["G1"]
    if not o.get("decided"):
        req = first_required_direct_sp(camp, cand)
        if req is None:
            first = [s for s in camp.t2_specs(cand[0])][:1]           # T2N of the first G1 candidate (frozen order) is the required calculation
            sch.run(first, ready, "T2:G1")
            if missing(first):
                log({"stop": "INCOMPLETE bench-required unit", "missing": missing(first)}); return "STOP_INCOMPLETE T2:G1 required unit"
            req = first[0]["uid"]
        wj(OPS, {**o, "bench_required_unit": req})
        return "STOP_BENCH_PENDING"
    sp = [s for c in cand if camp.kept_neutral(c) for s in camp.t2_specs(c)]
    if B2.exists():
        ub, committed = guard_fns()
        Scheduler(RUN, budget, ub, mode="subprocess", ac_check=True, committed=committed, guard_stop=True).run(sp, ready, "T2:G1:guard")
    else:
        sch.run(sp, ready, "T2:G1")
    nrb = [s["uid"] for s in sp if (RUN / "units" / s["uid"] / "result.json").exists() and rj(RUN / "units" / s["uid"] / "result.json")["status"] == "NOT_RUN_BUDGET"]
    if nrb:
        log({"stop": "BUDGET_GUARD", "not_run_budget": nrb}); return "STOP_BUDGET_GUARD"
    if missing(sp):
        log({"stop": "INCOMPLETE T2:G1", "missing": missing(sp)}); return "STOP_INCOMPLETE T2:G1"
    return "DONE"


def first_required_direct_sp(camp, cand):
    for c in cand:
        for s in camp.t1sp_specs(c):
            r = camp.res(s["uid"])
            if r and r.get("status") == "DONE" and r.get("L_E") and not r["L_E"]["incore"]:
                return s["uid"]
    return None


def bench():
    """Re-run the L_E single point of the required unit on its own geometry with ISR31_MAXMEM_MB = 48000, under /usr/bin/time -l."""
    o = ops()
    uid = o["bench_required_unit"]
    req = rj(RUN / "units" / uid / "result.json")
    if req["L_E"]["incore"]:
        raise SystemExit(f"{uid} already ran in core; not a direct-SCF comparison")
    appr = rj(RUN / "APPROVAL.json")
    budget = C.Budget(appr["ceiling"], appr["stop"], [RUN / "ledger.jsonl", K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl"])
    proj = req["L_E"]["wall_s"] * K.THREADS / 3600
    if not budget.allows(proj, 0.0):
        log({"bench": "NOT_RUN_BUDGET"}); return
    wait_power(proj)
    spec = {"uid": f"BENCH_{uid}_incore", "kind": "sp", "charge": req["charge"], "start": {"from_unit": uid}, "sp": ["b3lyp"], "candidate": req.get("candidate"),
            "family": req.get("family"), "actuator": [0, 1, 2], "actuator_kind": "angle", "benchmark_of": uid}
    wj(RUN / "specs" / f"{spec['uid']}.json", spec)
    env = {**os.environ, "OMP_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4", "PYTHONPATH": str(K.S31),
           "ISR31_MAXMEM_MB": str(BENCH_MAXMEM)}
    swap0 = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout.strip()
    p = subprocess.run(["/usr/bin/time", "-l", K.PY_QM, "-B", "-m", "isr31.cli", "unit", str(RUN), spec["uid"]], cwd=str(K.S31), env=env,
                       capture_output=True, text=True)
    swap1 = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout.strip()
    rss = int(re.search(r"(\d+)\s+maximum resident set size", p.stderr).group(1))          # bytes on macOS
    b = rj(RUN / "units" / spec["uid"] / "result.json")
    ram = int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout)
    nbf = b["L_E"]["nbf"]
    out = {"required_unit": uid, "benchmark_unit": spec["uid"], "nbf_aug": nbf,
           "direct": {"incore": req["L_E"]["incore"], "E_Eh": req["L_E"]["E_Eh"], "gap_eV": req["L_E"]["homo_lumo_gap_eV"], "wall_s": req["L_E"]["wall_s"],
                      "maxmem_mb": req.get("maxmem_mb")},
           "incore": {"incore": b["L_E"]["incore"], "E_Eh": b["L_E"]["E_Eh"], "gap_eV": b["L_E"]["homo_lumo_gap_eV"], "wall_s": b["L_E"]["wall_s"],
                      "maxmem_mb": b.get("maxmem_mb"), "peak_rss_GB": rss / 1e9},
           "swap_before": swap0, "swap_after": swap1, "ram_GB": ram / 1e9, "criteria": CRIT,
           "power": {"direct_unit": {k: req.get(k) for k in ("power_start", "power_end")}, "incore_unit": {k: b.get(k) for k in ("power_start", "power_end")}}}
    dE = abs(out["incore"]["E_Eh"] - out["direct"]["E_Eh"])
    sp_up = out["direct"]["wall_s"] / out["incore"]["wall_s"]
    rss_largest = rss * (LARGEST_AUG_NBF / nbf) ** 4
    out["evaluation"] = {"abs_dE_Eh": dE, "gap_diff_eV": abs(out["incore"]["gap_eV"] - out["direct"]["gap_eV"]), "speedup": sp_up,
                         "peak_rss_extrapolated_to_largest_GB": rss_largest / 1e9, "two_lanes_largest_frac_ram": 2 * rss_largest / ram}
    ok = {"ran_in_core": bool(out["incore"]["incore"]), "numerically_equivalent": dE <= CRIT["max_abs_dE_Eh"] and out["evaluation"]["gap_diff_eV"] <= CRIT["max_gap_diff_eV"],
          "faster": sp_up >= CRIT["min_speedup"], "memory_safe": rss_largest / ram <= CRIT["max_peak_rss_frac_ram_at_largest"],
          "no_swap_growth": swap0.split("used = ")[1].split()[0] == swap1.split("used = ")[1].split()[0]}
    out["clauses"], out["adopt"] = ok, all(ok.values())
    wj(RUN / "MEMORY_BENCHMARK.json", out)
    hist = o.get("history", []) + [{"time": now(), "decision": "ADOPT 48000 MB" if out["adopt"] else "KEEP 20000 MB (frozen)", "clauses": ok}]
    wj(OPS, {**o, "maxmem_mb": BENCH_MAXMEM if out["adopt"] else None, "decided": True, "history": hist})
    log({"bench": out["evaluation"], "adopt": out["adopt"]})
    print(json.dumps(out, indent=1))


def status():
    led = read_jsonl(RUN / "ledger.jsonl") + read_jsonl(K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl")
    res = {p.parent.name: rj(p)["status"] for p in (RUN / "units").glob("*/result.json")} if (RUN / "units").exists() else {}
    print(json.dumps({"alloc_core_h": sum(x["alloc_core_h"] for x in led), "units": len(res),
                      "by_status": {s: sum(1 for v in res.values() if v == s) for s in set(res.values())}, "ops": ops()}, indent=1))


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "run":
        print("RELEASE1", run())
    else:
        {"bench": bench, "status": status, "amend_b2": amend_b2}[a]()
