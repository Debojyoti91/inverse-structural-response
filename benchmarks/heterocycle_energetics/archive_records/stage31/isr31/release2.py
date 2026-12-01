"""Stage-31 Release-2 driver: Tier 3a (counterfactual C block) only (RELEASE2_EXECUTION.md). Tier 3b is never called.
Scope (frozen order): T01, T02, T03, T06 (Group 1), then Q06 (Group 2). Each candidate's block is the frozen Campaign.t3c_specs(cid),
unchanged except for two provenance fields: start.from_dir (where a Release-1 seed geometry lives) and release = "R2-T3a".
Units run in run/release2/ (own units/, specs/, ledger.jsonl, JOURNAL.jsonl); run/pilot/ (Release 1) is only read.
  freeze-guard   write run/release2/GUARD_R2.json once: per-unit upper bounds from measured Release-1 units (zero QM)
  plan           zero-QM listing of the blocks, units, upper bounds and projections
  run            execute (resumable; refuses without APPROVAL_R2.json, GUARD_R2.json and PREFLIGHT_OK.json)
  status         zero-QM progress
  evaluate       zero-QM decomposition, Tier-3a gate and H_A readings -> run/release2/RELEASE2_RESULTS.json"""
from __future__ import annotations

import json
import math
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

from . import config as K
from . import cost as C
from . import ops2 as O
from . import units as U
from .cli import GROUPS, lib_rows, negative_controls
from .io import append_jsonl, now, read_jsonl, read_xyz, rj, wj

PILOT = K.RUN / "pilot"
R2DIR = K.RUN / "release2"
ORDER = (("G1", "T01"), ("G1", "T02"), ("G1", "T03"), ("G1", "T06"), ("G2", "Q06"))
FAMILY = {"G1": "124triazine", "G2": "pyrimidine"}
CERT_ELIGIBLE = ("T01", "T02", "T03")                  # hypothesis molecules; T06 and Q06 are controls and are never certified

# guard constants (frozen in RELEASE2_EXECUTION.md section 3 before any Release-2 QM)
RATE_FACTOR = 1.10                  # on every measured component time
CATION_STEPS_FLOOR, CATION_STEP_FACTOR = 20, 1.5   # clamped cation: max(20, ceil(1.5 x the candidate's largest Tier-2 cation step count));
                                                   # 20 > the Tier-2 cation median (12) and the frozen clamped p90 (15)
NEUTRAL_CLAMPED_STEPS = 30          # clamped neutral (CFN): Stage-30 CF_L21_neutral took 11
N_SP = 2                            # B3LYP + PBE0 single points (PBE0 timed as B3LYP: Stage-30 CF/CS units 407-410 s vs 378-409 s)
WATCHDOG_MARGIN = 0.10              # core-h: running units are terminated before spent + elapsed reaches the ceiling
POLL_S, POWER_WAIT_S = 10.0, 30.0


# ---------------------------------------------------------------------- frozen plan
def campaign_at(grp, run_dir, r2_dir=None):
    from .workflow import Campaign

    class R2Campaign(Campaign):
        """Reads Release-1 units from run_dir and C-block units (CS_/CF_/CFN_) from r2_dir. Nothing else differs."""

        def res(self, uid):
            if r2_dir is not None and uid.startswith(("CS_", "CF_", "CFN_")):
                f = Path(r2_dir) / "units" / uid / "result.json"
                return rj(f) if f.exists() else None
            return super().res(uid)

    g = GROUPS[grp]
    return R2Campaign(run_dir, K.family(FAMILY[grp]), g["lib"] / "build" / "BUILD_REPORT.json", negative_controls(grp))


def _where(p: Path) -> str:
    p = Path(p).resolve()
    try:
        return str(p.relative_to(K.ROOT))
    except ValueError:
        return str(p)


def blocks(pilot=PILOT, order=ORDER):
    """[(cid, [spec, ...])] in the frozen order; each spec is Campaign.t3c_specs plus start.from_dir for Release-1 seeds and release tag."""
    out = []
    for grp, cid in order:
        specs = campaign_at(grp, pilot).t3c_specs(cid)
        own = {s["uid"] for s in specs}
        for s in specs:
            fu = s["start"].get("from_unit")
            if fu and fu not in own:
                s["start"]["from_dir"] = _where(Path(pilot) / "units" / fu)
            s["release"] = "R2-T3a"
        out.append((cid, specs))
    return out


def strip_provenance(spec):
    s = json.loads(json.dumps(spec))
    s.pop("release", None)
    s["start"].pop("from_dir", None)
    return s


def symbols(spec, by_uid):
    st = spec["start"]
    if "from_dir" in st:
        sym = read_xyz(K.ROOT / st["from_dir"] / "opt.xyz")[0]
    else:
        sym = symbols(by_uid[st["from_unit"]], by_uid)
        sym = sym[:-1] if by_uid[st["from_unit"]]["start"].get("attach_site") is not None else sym
    return list(sym) + (["H"] if st.get("attach_site") is not None else [])


# ---------------------------------------------------------------------- guard: per-unit upper bounds (zero QM)
def calibration(pilot=PILOT):
    """Measured component times of every completed Release-1 Tier-2 unit, and their ratios to the frozen cost model."""
    m = C.fit_model()
    rows = []
    for p in sorted((Path(pilot) / "units").glob("T2*/result.json")):
        r = rj(p)
        if r.get("status") != "DONE" or not r.get("opt_steps"):
            continue
        sym = read_xyz(p.parent / "opt.xyz")[0]
        ns, na = C.nbf(sym, "svp"), C.nbf(sym, "aug")
        t = r["timing_s"]
        st = t["opt"] / r["opt_steps"]
        rows.append({"uid": r["uid"], "candidate": r["candidate"], "family": r["family"], "charge": r["charge"], "steps": r["opt_steps"],
                     "cpu_over_wall": r["cpu_over_wall"], "clean": r["cpu_over_wall"] >= K.LOW_CPU_OVER_WALL, "maxmem_mb": r.get("maxmem_mb"),
                     "nbf_svp": ns, "nbf_aug": na, "t_step": st, "t_stab": t["stab"], "t_sp": t["sp_b3lyp"],
                     "r_step": st / (m["step"]["a"] * ns ** m["step"]["b"]), "r_stab": t["stab"] / (m["stab"]["a"] * ns ** m["stab"]["b"]),
                     "r_sp": t["sp_b3lyp"] / C.t_sp(m, na)})
    return m, rows


def upper_bound(spec, sym, m, rows):
    cand, q = spec["candidate"], spec["charge"]
    own = [x for x in rows if x["candidate"] == cand and x["charge"] == q and x["clean"]]
    ns, na = C.nbf(sym, "svp"), C.nbf(sym, "aug")
    if own:
        t_step, t_stab, t_sp = (max(x[k] for x in own) for k in ("t_step", "t_stab", "t_sp"))
        basis = {"source": "own clean Tier-2 units", "units": [x["uid"] for x in own]}
    else:
        fam = [x for x in rows if x["family"] == spec["family"] and x["charge"] == q and x["clean"]]
        rs = {k: max(x[k] for x in fam) for k in ("r_step", "r_stab", "r_sp")}
        t_step = m["step"]["a"] * ns ** m["step"]["b"] * rs["r_step"]
        t_stab = m["stab"]["a"] * ns ** m["stab"]["b"] * rs["r_stab"]
        t_sp = C.t_sp(m, na) * rs["r_sp"]
        basis = {"source": "frozen cost model x max clean same-family same-charge ratio (own units sleep-affected or absent)", "ratios": rs,
                 "units": [x["uid"] for x in fam]}
    if q == 1:
        own_steps = [x["steps"] for x in rows if x["candidate"] == cand and x["charge"] == 1]
        steps = max(CATION_STEPS_FLOOR, math.ceil(CATION_STEP_FACTOR * max(own_steps))) if own_steps else CATION_STEPS_FLOOR
    else:
        steps = NEUTRAL_CLAMPED_STEPS
    w = RATE_FACTOR * (steps * t_step + t_stab + N_SP * t_sp)
    return {"ub_core_h": w * K.THREADS / 3600, "steps_bound": steps, "t_step_s": t_step, "t_stab_s": t_stab, "t_sp_s": t_sp, "nbf_svp": ns, "nbf_aug": na,
            "central_core_h": C.unit_cost(m, "opt_clamped", sym, "central", n_sp=N_SP), "high_core_h": C.unit_cost(m, "opt_clamped", sym, "high", n_sp=N_SP),
            "basis": basis}


def guard_table(pilot=PILOT):
    m, rows = calibration(pilot)
    bl = blocks(pilot)
    by_uid = {s["uid"]: s for _, sp in bl for s in sp}
    units = {u: upper_bound(s, symbols(s, by_uid), m, rows) for u, s in by_uid.items()}
    return {"blocks": [[c, [s["uid"] for s in sp]] for c, sp in bl], "units": units, "calibration": rows,
            "block_ub": {c: sum(units[s["uid"]]["ub_core_h"] for s in sp) for c, sp in bl},
            "constants": {"RATE_FACTOR": RATE_FACTOR, "CATION_STEPS_FLOOR": CATION_STEPS_FLOOR, "CATION_STEP_FACTOR": CATION_STEP_FACTOR,
                          "NEUTRAL_CLAMPED_STEPS": NEUTRAL_CLAMPED_STEPS, "N_SP": N_SP, "WATCHDOG_MARGIN": WATCHDOG_MARGIN, "threads": K.THREADS,
                          "lanes": K.LANES}}


def freeze_guard():
    f = R2DIR / "GUARD_R2.json"
    if f.exists():
        raise SystemExit(f"{f} exists; written once")
    g = guard_table()
    g["written"] = now()
    wj(f, g)
    print(json.dumps({"block_ub": g["block_ub"], "total_ub": sum(g["block_ub"].values())}, indent=1))


# ---------------------------------------------------------------------- block runner (guard, power, sleep, restart)
class BlockRunner:
    """Admission of whole candidate blocks in the frozen order, then unit launches inside admitted blocks.

    Commitments: spent (ledger) + committed(running) + UB(admitted units not yet launched).  committed(u) = max(UB(u), 1.10 x elapsed alloc).
    Admit the next block iff commitments + UB(block) <= stop. Otherwise wait while anything runs or is admitted; with nothing running or
    admitted, that block and every later one -> NOT_RUN_BUDGET (no skipping ahead). A unit of an admitted block launches iff the same sum
    with its own UB fits; else it waits while anything runs, or -> NOT_RUN_BUDGET with the rest. Watchdog: if spent + elapsed alloc of the
    running units reaches ceiling - WATCHDOG_MARGIN, the running units are terminated (TERMINATED_CEILING, charged) and the release stops."""

    def __init__(self, run_dir, blocks_, ub, ceiling, stop, launcher, power=O.power_state2, lanes=K.LANES, poll_s=POLL_S,
                 power_wait_s=POWER_WAIT_S, clock=time.time, sleeper=time.sleep, detector=None, live_pid=U.live_unit_pid, terminate=None,
                 threads=K.THREADS):
        self.rd, self.blocks, self.ub = Path(run_dir), list(blocks_), ub
        self.ceiling, self.stop = ceiling, stop
        self.launcher, self.power, self.lanes, self.poll_s, self.power_wait_s = launcher, power, lanes, poll_s, power_wait_s
        self.clock, self.sleeper, self.live_pid, self.threads = clock, sleeper, live_pid, threads
        self.detector = detector
        self.terminate = terminate or _terminate
        self.j = O.Journal(self.rd / "JOURNAL.jsonl")
        self.budget = C.Budget(ceiling, stop, [self.rd / "ledger.jsonl"])
        self.running = {}                                       # uid -> (handle, t0)
        self.spec = {s["uid"]: s for _, sp in self.blocks for s in sp}
        self.block_of = {s["uid"]: c for c, sp in self.blocks for s in sp}
        self._last_wait = None

    # -- helpers
    def res(self, uid):
        f = self.rd / "units" / uid / "result.json"
        return rj(f) if f.exists() else None

    def done(self, uid):
        return self.res(uid) is not None

    def mark(self, uid, status, **kw):
        wd = self.rd / "units" / uid
        wd.mkdir(parents=True, exist_ok=True)
        if not (wd / "spec.json").exists():
            wj(wd / "spec.json", self.spec[uid])
        wj(wd / "result.json", {"uid": uid, "status": status, "alloc_core_h": 0.0, "time": now(), **kw})
        self.j.add("end", uid=uid, attempt=self.j.attempts(uid), status=status)

    def charge(self, uid, status, t0, t1, **kw):
        row = O.charge_row(uid, self.j.attempts(uid), status, t0, t1, self.threads, **kw)
        append_jsonl(self.rd / "ledger.jsonl", row)
        self.j.add("charged", uid=uid, attempt=self.j.attempts(uid), alloc=row["alloc_core_h"], status=status)
        return row

    def elapsed(self, uid):
        return max(0.0, self.clock() - self.running[uid][1]) * self.threads / 3600

    def committed(self, uid):
        return max(self.ub[uid], 1.10 * self.elapsed(uid))

    def admitted(self):
        return set(self.j.admitted())

    def outstanding(self, exclude=None):
        adm = self.admitted()
        return [u for c, sp in self.blocks if c in adm for u in (s["uid"] for s in sp)
                if u not in self.running and not self.done(u) and u != exclude]

    def commitments(self, exclude=None):
        return self.budget.spent() + sum(self.committed(u) for u in self.running) + sum(self.ub[u] for u in self.outstanding(exclude))

    def ready(self, uid):
        fu = self.spec[uid]["start"].get("from_unit")
        if fu is None or fu not in self.spec:
            return True                                          # Release-1 seed (from_dir), complete by construction
        r = self.res(fu)
        if r is None:
            return False
        return True if r.get("status") == "DONE" else None

    # -- restart (checkpoint safety)
    def recover(self):
        for uid, row in self.j.open_attempts().items():
            r = self.res(uid)
            if r is not None:
                self.j.add("end", uid=uid, attempt=row["attempt"], status=r.get("status"), recovered=True)
                continue
            pid = self.live_pid(self.rd, uid)
            if pid:
                self.running[uid] = (U.PidHandle(pid), row["t"])
                self.j.add("adopt", uid=uid, attempt=row["attempt"], pid=pid)
                continue
            t1 = O.last_activity(self.rd, uid, row["t"])
            self.charge(uid, "INTERRUPTED_ATTEMPT", row["t"], t1, note="driver restart found the attempt neither live nor complete; "
                        "run_unit preserves its directory under _incomplete/ and restarts the unit from its start geometry")
        for uid in self.spec:                                    # a live unit without a journal row (should not happen): adopt, never duplicate
            if uid not in self.running and not self.done(uid) and (pid := self.live_pid(self.rd, uid)):
                wd = self.rd / "units" / uid / "spec.json"
                self.running[uid] = (U.PidHandle(pid), wd.stat().st_mtime if wd.exists() else self.clock())
                self.j.add("adopt", uid=uid, attempt=self.j.attempts(uid), pid=pid, journal_missing=True)

    # -- one pass
    def reap(self):
        for uid, (h, t0) in list(self.running.items()):
            if h is not None and h.poll() is None:
                continue
            self.running.pop(uid)
            r = self.res(uid)
            if r is not None:
                self.j.add("end", uid=uid, attempt=self.j.attempts(uid), status=r.get("status"))
            else:                                                # the process ended without result.json while the driver was alive
                row = self.charge(uid, "EXITED_WITHOUT_RESULT", t0, O.last_activity(self.rd, uid, t0))
                self.mark(uid, "FAILED_TECHNICAL", error="unit process exited without result.json (not retried)", charged_core_h=row["alloc_core_h"])

    def sleep_check(self):
        if self.detector is None:
            return
        ev = self.detector.tick()
        if ev:
            self.j.add("sleep", wall_start=ev[0], wall_end=ev[1], gap_s=ev[2], running=sorted(self.running))

    def watchdog(self):
        if not self.running:
            return False
        hard = self.budget.spent() + sum(self.elapsed(u) for u in self.running)
        if hard < self.ceiling - WATCHDOG_MARGIN:
            return False
        self.j.add("stop", reason="CEILING_WATCHDOG", spent=self.budget.spent(), running=sorted(self.running), hard=hard)
        for uid, (h, t0) in list(self.running.items()):
            self.terminate(h)
            row = self.charge(uid, "TERMINATED_CEILING", t0, self.clock())
            self.mark(uid, "TERMINATED_CEILING", charged_core_h=row["alloc_core_h"], reason=f"spent + elapsed {hard:.3f} >= ceiling - margin")
            self.running.pop(uid)
        self.not_run_rest("launches stopped by the ceiling watchdog")
        return True

    def not_run_rest(self, reason, from_block=None):
        adm = self.admitted()
        hit = False
        for c, sp in self.blocks:
            hit = hit or c == from_block or (from_block is None and c not in adm)
            for s in sp:
                u = s["uid"]
                if (hit or c in adm) and u not in self.running and not self.done(u):
                    self.mark(u, "NOT_RUN_BUDGET", guard=reason, ub_core_h=self.ub[u])

    def wait_power(self, uid, st, why):
        key = (uid, why)
        if self._last_wait != key:
            self.j.add("power_wait", uid=uid, state=st, reason=why, running=sorted(self.running))
            self._last_wait = key
        self.sleeper(self.power_wait_s)

    def step(self):
        """One scheduling pass. Returns a terminal status string or None."""
        self.sleep_check()
        self.reap()
        if self.watchdog():
            return "STOP_CEILING_WATCHDOG"
        adm = self.admitted()
        nxt = next((c for c, _ in self.blocks if c not in adm), None)
        acted = False
        if nxt is not None:
            need = sum(self.ub[s["uid"]] for s in dict(self.blocks)[nxt] if not self.done(s["uid"]))
            com = self.commitments()
            if com + need <= self.stop:
                self.j.add("admit", block=nxt, commitments=com, block_ub=need, stop=self.stop)
                return None
            if not self.running and not self.outstanding():
                self.j.add("stop", reason="BUDGET_GUARD_ADMISSION", block=nxt, commitments=com, block_ub=need, stop=self.stop)
                self.not_run_rest(f"block {nxt} upper bound {need:.3f} does not fit: commitments {com:.3f} + {need:.3f} > {self.stop}", from_block=nxt)
                return "STOP_BUDGET_GUARD"
        for uid in self.outstanding():
            if len(self.running) >= self.lanes:
                break
            rd = self.ready(uid)
            if rd is None:
                self.mark(uid, "NOT_APPLICABLE", reason=f"dependency {self.spec[uid]['start']['from_unit']} did not complete as DONE")
                acted = True
                continue
            if not rd:
                continue
            st = self.power()
            ok, why = O.launch_permitted2(st, self.ub[uid])
            if not ok:
                self.wait_power(uid, st, why)
                return None
            com = self.commitments(exclude=uid)
            if com + self.ub[uid] > self.stop:
                if self.running:
                    break                                          # wait: running units usually finish below their committed cost
                self.j.add("stop", reason="BUDGET_GUARD_UNIT", uid=uid, commitments=com, ub=self.ub[uid], stop=self.stop)
                self.not_run_rest(f"unit {uid} upper bound {self.ub[uid]:.3f} does not fit: commitments {com:.3f} > stop {self.stop}",
                                  from_block=self.block_of[uid])
                return "STOP_BUDGET_GUARD"
            attempt = self.j.attempts(uid) + 1
            h = self.launcher(self.spec[uid])
            self.j.add("launch", uid=uid, attempt=attempt, pid=getattr(h, "pid", None), power=st, commitments=com, ub=self.ub[uid])
            self._last_wait = None
            self.running[uid] = (h, self.clock())
            acted = True
            if h is None:                                          # inline launcher: already complete
                self.reap()
        if not self.running and not self.outstanding() and nxt is None:
            return "DONE"
        if not self.running and not acted and nxt is None and self.outstanding():
            stuck = [u for u in self.outstanding() if self.ready(u) is False]
            if stuck and all(self.res(self.spec[u]["start"]["from_unit"]) is None and self.spec[u]["start"]["from_unit"] not in self.running
                             and self.spec[u]["start"]["from_unit"] not in self.outstanding() for u in stuck):
                self.j.add("stop", reason="DEPENDENCY_UNMET", units=stuck)
                return "STOP_DEPENDENCY_UNMET"
        if not acted:
            self.sleeper(self.poll_s)
        return None

    def run(self):
        self.recover()
        while True:
            out = self.step()
            if out:
                self.j.add("terminal", status=out, spent=self.budget.spent())
                return out


def _terminate(h):
    pid = getattr(h, "pid", None)
    if not pid:
        return
    try:
        os.kill(pid, signal.SIGTERM)
        for _ in range(30):
            time.sleep(1)
            if U.PidHandle(pid).poll() is not None:
                return
        os.kill(pid, signal.SIGKILL)
    except ProcessLookupError:
        pass


def subprocess_launcher(run_dir, maxmem):
    def launch(spec):
        wj(Path(run_dir) / "specs" / f"{spec['uid']}.json", spec)
        env = {**os.environ, "OMP_NUM_THREADS": str(K.THREADS), "MKL_NUM_THREADS": str(K.THREADS), "OPENBLAS_NUM_THREADS": str(K.THREADS),
               "PYTHONPATH": str(K.S31)}
        if maxmem:
            env["ISR31_MAXMEM_MB"] = str(maxmem)
        log = Path(run_dir) / "logs" / f"{spec['uid']}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        p = subprocess.Popen([K.PY_QM, "-B", "-m", "isr31.cli", "unit", str(run_dir), spec["uid"]], cwd=str(K.S31), env=env,
                             stdout=open(log, "w"), stderr=subprocess.STDOUT, start_new_session=True)
        subprocess.Popen(["caffeinate", "-i", "-m", "-s", "-w", str(p.pid)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                         start_new_session=True)                   # holds the assertion even if the driver dies
        return p
    return launch


# ---------------------------------------------------------------------- commands
def approval():
    f = R2DIR / "APPROVAL_R2.json"
    if not f.exists():
        raise SystemExit(f"no Release-2 approval: {f}")
    a = rj(f)
    if [tuple(x) for x in a["scope"]["order"]] != list(ORDER) or a.get("tier") != "3a":
        raise SystemExit("APPROVAL_R2.json scope does not match the frozen Tier-3a order")
    return a


def run():
    a = approval()
    for f in ("GUARD_R2.json", "PREFLIGHT_OK.json"):
        if not (R2DIR / f).exists():
            raise SystemExit(f"missing {R2DIR / f}")
    g = rj(R2DIR / "GUARD_R2.json")
    bl = blocks()
    if [[c, [s["uid"] for s in sp]] for c, sp in bl] != g["blocks"]:
        raise SystemExit("the frozen Tier-3a plan differs from GUARD_R2.json; refusing")
    maxmem = rj(PILOT / "OPS.json").get("maxmem_mb")
    ub = {u: v["ub_core_h"] for u, v in g["units"].items()}
    br = BlockRunner(R2DIR, bl, ub, a["ceiling"], a["stop"], subprocess_launcher(R2DIR, maxmem), detector=O.SleepDetector())
    out = br.run()
    print("RELEASE2", out, f"spent {br.budget.spent():.3f}")
    if out == "DONE":
        evaluate()
    return out


def status():
    led = read_jsonl(R2DIR / "ledger.jsonl")
    res = {p.parent.name: rj(p)["status"] for p in (R2DIR / "units").glob("*/result.json")} if (R2DIR / "units").exists() else {}
    j = O.Journal(R2DIR / "JOURNAL.jsonl")
    print(json.dumps({"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_core_h"] for x in led), "rows": len(led),
                      "results": res, "open_attempts": sorted(j.open_attempts()), "admitted": j.admitted(),
                      "last_events": [{k: r[k] for k in r if k not in ("power",)} for r in j.rows()[-6:]]}, indent=1, default=str))


def plan():
    g = rj(R2DIR / "GUARD_R2.json") if (R2DIR / "GUARD_R2.json").exists() else guard_table()
    for c, uids in g["blocks"]:
        print(c, f"UB {g['block_ub'][c]:.2f}", f"central {sum(g['units'][u]['central_core_h'] for u in uids):.2f}",
              f"high {sum(g['units'][u]['high_core_h'] for u in uids):.2f}")
        for u in uids:
            x = g["units"][u]
            print(f"   {u:14s} UB {x['ub_core_h']:.3f} steps<={x['steps_bound']} t_step {x['t_step_s']:.1f} stab {x['t_stab_s']:.0f} sp {x['t_sp_s']:.0f}"
                  f"  ({x['basis']['source'][:28]})")
    print("total UB", round(sum(g["block_ub"].values()), 3))


# ---------------------------------------------------------------------- evaluation (zero QM)
def h_a_reading(n_det, n_agree, n_disagree):
    """Protocol 4.3: SUPPORTED if AGREE in >= 2 counterfactuals, FALSIFIED if DISAGREE in >= 2; both can hold and are then reported as such."""
    if n_agree >= 2 and n_disagree >= 2:
        return "BOTH_CONDITIONS_MET"
    if n_agree >= 2:
        return "SUPPORTED"
    if n_disagree >= 2:
        return "FALSIFIED"
    return "NOT_ASSESSABLE (fewer than 2 determinate counterfactuals)" if n_det < 2 else "UNDECIDED"


def evaluate(pilot=PILOT, r2=R2DIR, write=True):
    from . import certify as CE
    from . import classify as CL
    from .cli import qrrho_fn
    q = qrrho_fn("subprocess") if pilot == PILOT else (lambda f, T=298.15: 0.0)
    led = read_jsonl(Path(r2) / "ledger.jsonl")
    out = {"written": now(), "candidates": {}, "frame": "parent (Ref = family parent, c_ref = c0)"}
    for grp, cid in ORDER:
        camp = campaign_at(grp, pilot, r2)
        fam = camp.fam
        o = camp.t2_outcome(cid)
        uids = [s["uid"] for s in camp.t3c_specs(cid)]
        st = {u: (camp.res(u) or {}).get("status", "NOT_RUN") for u in uids}
        rec = {"group": grp, "family": fam.name, "role": "control" if cid in camp.negative_controls else "hypothesis",
               "units": st, "tier2": {k: o.get(k) for k in ("N", "delta", "class", "flag", "rho", "dc", "c", "A_pred", "rest_est", "kept_neutral", "kept_cations")},
               "A_pred_observed": o["A_pred"], "A_pred_pbe0_slope": fam.s_B_pbe0 * o["dc"] if fam.s_B_pbe0 is not None else None,
               "alloc_core_h": sum(x["alloc_core_h"] for x in led if x.get("unit", x["uid"]) in uids),
               "cpu_core_h": sum(x["cpu_core_h"] for x in led if x.get("unit", x["uid"]) in uids)}
        if grp == "G1":
            pr = rj(K.LIB / "group1" / "PREDICTIONS.json")["candidates"].get(cid, {})
            rec["A_pred_frozen"] = pr.get("A_pred", pr.get("A_pred_range"))
            rec["gamma_pred_frozen"] = pr.get("gamma_pred")
        cert = camp.certify(cid, q) if all(v == "DONE" for v in st.values()) else None
        if cert is None or "decomp" not in cert:
            rec["decomposition"] = "NOT_AVAILABLE (C block incomplete)"
            rec["gate"] = {"decision": "STOP", "reason": "C block incomplete"}
            out["candidates"][cid] = rec
            continue
        d, dp = cert["decomp"], cert.get("decomp_pbe0") or {}
        det = cert["ev"]["decomposition_determinate"]
        A, Ap, N = d["A"], cert["ev"]["A_pred"], d["N"]           # A_pred of the frozen certification (s_B x dc of the T2N neutral)
        A_pb = dp.get("A")
        rl = camp.roles(cid)
        states_ok = cert["ev"].get("states_ok")
        A_res, A_res_cl = CE.resolved(A, A_pb, K.U_NUM_FLOOR, states_ok) if A_pb is not None else (False, None)
        u_meth = abs(A - A_pb) if A_pb is not None else None
        tol = K.CLAMP_TOL_DEG if fam.actuator_kind == "angle" else K.CLAMP_TOL_A
        clamps = {k: {"actuator": rl[k]["actuator"], "clamp": rl[k]["clamp"], "dev": rl[k]["actuator"] - rl[k]["clamp"]}
                  for k in ("X_t", "X_o", "CF_t", "CF_o", "CF_neutral") if rl.get(k)}
        V = cert["certification"]["criteria"]
        gate = camp.gate_c(cid, q)
        rec.update({
            "decomposition_determinate": det, "consistency": cert["consistency"], "states_ok": states_ok,
            "N": N, "A": A, "C": d["C"], "R": d["R"], "rest": d["rest"], "gamma": d["gamma"], "identity_error": d["identity_error"],
            "delta": {k: d[k] for k in ("delta_rel_X", "delta_s_X", "delta_s_CF", "delta_rel_ref", "delta_s_ref")},
            "A_pbe0": A_pb, "u_meth_A": u_meth, "u_num_floor": K.U_NUM_FLOOR, "u_num_measured": None,
            "gamma_method_interval": sorted([(A - u_meth) / N, (A + u_meth) / N]) if u_meth is not None and abs(N) > 1e-12 else None,
            "A_pred_cert": Ap, "dc_cert": cert["dc"], "rho_cert": cert["ev"]["rho"],
            "A_minus_A_pred": A - Ap, "A_rel_error": (A - Ap) / Ap if abs(Ap) > 1e-9 else None, "effective_slope": A / cert["dc"] if cert["dc"] else None,
            "s_B": fam.s_B, "agree_band": V["V2"].get("band") or [Ap - max(1.0, 0.25 * abs(Ap)), Ap + max(1.0, 0.25 * abs(Ap))],
            "H_A_agree": CE.agree(A, Ap), "A_resolved_at_floor": A_res, "A_resolved_clauses": A_res_cl,
            "q2_class": CL.stage28_q2(A, Ap, A_res),
            "clamps": clamps, "clamps_within_tol": all(abs(v["dev"]) <= tol for v in clamps.values()),
            "clamp_cost_kJ": {s: rl[f"X_{s}"]["E_LE_kJ"] - rl[f"rel_{s}"]["E_LE_kJ"] for s in ("t", "o")},
            "cf_neutral_strain_kJ": rl["CF_neutral"]["E_LE_kJ"] - rl["neutral"]["E_LE_kJ"] if rl.get("CF_neutral") else None,
            "conformers": {s: {f: rl[f"{f}_{s}"]["conformer"] for f in ("rel", "X", "CF")} for s in ("t", "o")},
            "criteria": {k: V[k]["status"] for k in V}, "V4": V["V4"], "V2": {k: V["V2"].get(k) for k in ("status", "agree", "band", "A_pbe0", "resolved")},
            "verdict_at_3a": cert["certification"]["verdict"], "unperformed_at_3a": cert["certification"]["unperformed"],
            "gate": {k: gate.get(k) for k in ("decision", "reason")},
            "eligible_for_3b": gate.get("decision") == "CONTINUE" and cid in CERT_ELIGIBLE,
            "eligible_for_further_certification": gate.get("decision") == "CONTINUE" and cid in CERT_ELIGIBLE
            and cert["certification"]["verdict"] != "NOT_E1 (FAIL)"})
        out["candidates"][cid] = rec
    # H_A per family (protocol 4.3; reading frozen in RELEASE2_EXECUTION.md section 7)
    for grp in ("G1", "G2"):
        det = {c: r for c, r in out["candidates"].items() if r["group"] == grp and r.get("decomposition_determinate")}
        n_agree = sum(r["H_A_agree"] for r in det.values())
        n_dis = sum(r["q2_class"] == "DISAGREE" for r in det.values())
        n_not = sum(not r["H_A_agree"] for r in det.values())
        out[f"H_A_{grp}"] = {"determinate": sorted(det), "AGREE": n_agree, "DISAGREE_q2": n_dis, "not_AGREE": n_not,
                             "classes": {c: r["q2_class"] for c, r in det.items()},
                             "reading": h_a_reading(len(det), n_agree, n_dis),
                             "sensitivity_reading_not_AGREE_as_disagree": h_a_reading(len(det), n_agree, n_not)}
    out["cost"] = {"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_core_h"] for x in led), "rows": len(led),
                   "charges": [x for x in led if x.get("kind") == "charge"]}
    if write:
        wj(Path(r2) / "RELEASE2_RESULTS.json", out)
    return out


if __name__ == "__main__":
    {"freeze-guard": freeze_guard, "plan": plan, "run": run, "status": status, "evaluate": evaluate}[sys.argv[1]]()
