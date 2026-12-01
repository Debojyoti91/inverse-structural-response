"""Units, ledger, checkpointing and the budget-guarded scheduler.

A unit is one QM job with a JSON spec (uid, kind, charge, start, clamp, single-point levels, stability, ...). Guarantees:
- result.json is written once, atomically, at the end. A completed unit is never re-run or rewritten.
- An interrupted unit leaves no result.json. On restart its partial directory is moved (not deleted) to run/_incomplete/<uid>.<time>
  and the unit starts again from its start geometry (checkpoint resumption at unit granularity).
- A unit that raises gets status FAILED_TECHNICAL. It is never retried automatically; a retry needs a new uid (recorded).
- A unit can be satisfied by reuse of a completed historical record (status REUSED, 0 core-h): completed QM is never repeated.
- The ledger is append-only JSONL: wall, CPU, threads, allocated core-h (= wall x threads, binding), CPU core-h, CPU/wall, start/end.

Unit kinds: opt_lgeo (L_geo optimisation only; Tier-1 conformer start) | opt_full (optimisation + L_geo stability + L_E [+ L_M]) |
opt_clamped (same, actuator clamped) | opt_replica (seeded perturbed restart of a completed unit) | sp (single points on a unit's geometry) |
hess (L_geo Hessian + thermochemistry)."""
from __future__ import annotations

import json
import os
import shutil
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from . import config as K
from .io import actuator_value, append_jsonl, now, read_jsonl, read_xyz, ring_planarity, rj, wj, write_xyz


# ---------------------------------------------------------------------- start geometry resolution
def attach_h(sym, x, site):
    """Frozen Stage-27/P2 attach rule: proton at 1.02 A along the external bisector of the ring angle at `site` (6-ring core 0..5)."""
    k = site
    v = 2 * x[k] - x[(k - 1) % 6] - x[(k + 1) % 6]
    v = v / np.linalg.norm(v)
    return list(sym) + ["H"], np.vstack([x, x[k] + 1.02 * v])


def resolve_start(spec, run_dir):
    st = spec["start"]
    if "xyz" in st:
        sym, x = read_xyz(K.ROOT / st["xyz"] if not Path(st["xyz"]).is_absolute() else st["xyz"])
    else:
        src = Path(run_dir) / "units" / st["from_unit"] / "opt.xyz"
        if "from_dir" in st:
            src = K.ROOT / st["from_dir"] / "opt.xyz"
        sym, x = read_xyz(src)
    if st.get("attach_site") is not None:
        sym, x = attach_h(sym, x, st["attach_site"])
    if st.get("perturb_seed") is not None:
        rng = np.random.default_rng(st["perturb_seed"])
        x = x + rng.uniform(-st.get("amp", 0.05), st.get("amp", 0.05), x.shape)
    return sym, x


# ---------------------------------------------------------------------- conformer signature (generic rotor labels)
def conformer_signature(sym, x, bonds, core=range(6)):
    """For each substituent root atom bonded to a core atom r: the heavy (else H) neighbour of the root closest to the ring plane, labelled by
    the core neighbour of r it is syn to (e.g. tBu at C3: 'syn-N2' / 'syn-N4', identical to the Stage-30 tbu_label rule)."""
    from .io import dihedral
    core = list(core)
    nb = {i: set() for i in range(len(sym))}
    for a, b in bonds:
        nb[a].add(b); nb[b].add(a)
    labs = []
    for r in core:
        for root in sorted(nb[r] - set(core)):
            if sym[root] == "H":
                continue
            ring_nb = sorted(n for n in nb[r] if n in core)
            subs = [n for n in nb[root] if n != r]
            heavy = [n for n in subs if sym[n] != "H"] or subs
            if len(ring_nb) != 2 or not heavy or len(nb[root]) < 2:
                continue
            d = [(abs(dihedral(x, ring_nb[0], r, root, n)), n) for n in heavy]
            best = min(d, key=lambda t: min(t[0], 180 - t[0]))
            syn = ring_nb[0] if best[0] < 90 else ring_nb[1]
            labs.append(f"{root}@{r}:syn-{syn}")
    return "|".join(labs) or "rigid"


# ---------------------------------------------------------------------- one unit
def run_unit(spec: dict, backend, run_dir) -> dict:
    run_dir = Path(run_dir)
    wd = run_dir / "units" / spec["uid"]
    out = wd / "result.json"
    if out.exists():
        return rj(out)
    if wd.exists():                                                     # interrupted earlier: preserve, then start afresh
        dst = run_dir / "_incomplete" / f"{spec['uid']}.{time.strftime('%Y%m%dT%H%M%S')}"
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(wd), str(dst))
    wd.mkdir(parents=True)
    wj(wd / "spec.json", spec)
    t_start, w0, c0 = now(), time.time(), time.process_time()
    rec = {"uid": spec["uid"], "kind": spec["kind"], "backend": backend.name, "maxmem_mb": getattr(backend, "maxmem", None), "threads": K.THREADS, "charge": spec.get("charge"),
           "site": spec.get("site"), "candidate": spec.get("candidate"), "family": spec.get("family"), "start_time": t_start,
           "power_start": power_state() if backend.name != "mock" else None}                          # operational record only (sec. 7)
    try:
        if spec["kind"] == "reuse":
            rec.update({"status": "REUSED", "source": spec["source"]})
        else:
            _compute(spec, backend, run_dir, wd, rec)
    except KeyboardInterrupt:
        raise                                                           # interruption: no result.json -> resumable
    except Exception as ex:                                             # noqa: BLE001  (recorded, never retried automatically)
        rec.update({"status": "FAILED_TECHNICAL", "error": f"{type(ex).__name__}: {ex}"})
    rec["wall_s"], rec["cpu_s"] = time.time() - w0, time.process_time() - c0
    if rec["status"] == "REUSED":
        rec["wall_s"] = rec["cpu_s"] = 0.0
    rec["alloc_core_h"] = rec["wall_s"] * K.THREADS / 3600
    rec["cpu_core_h"] = rec["cpu_s"] / 3600
    rec["cpu_over_wall"] = rec["cpu_s"] / max(rec["wall_s"], 1e-9) if rec["wall_s"] else None
    rec["end_time"] = now()
    rec["power_end"] = power_state() if backend.name != "mock" else None
    wj(out, rec)
    append_jsonl(run_dir / "ledger.jsonl", {k: rec[k] for k in ("uid", "kind", "status", "wall_s", "cpu_s", "threads", "alloc_core_h", "cpu_core_h",
                                                                 "cpu_over_wall", "start_time", "end_time", "power_start", "power_end")} | {"backend": backend.name})
    return rec


def _compute(spec, backend, run_dir, wd, rec):
    sym, x0 = resolve_start(spec, run_dir)
    act, akind = spec.get("actuator", [0, 1, 2]), spec.get("actuator_kind", "angle")
    clamp = (spec["clamp"]["atoms"], spec["clamp"]["kind"], spec["clamp"]["value"]) if spec.get("clamp") else None
    if spec["kind"] == "hess":
        hs = backend.hessian(sym, x0, spec["charge"])
        big = [v for v in hs["imag_cm1"] if v > 30.0]
        write_xyz(wd / "opt.xyz", sym, x0, f"Stage-31 {spec['uid']} Hessian geometry")
        rec.update({"status": "DONE", "thermo": hs, "minimum": "VERIFIED_MINIMUM" if not big else "NOT_A_MINIMUM", "imag_gt_30i": big,
                    "species_unit": spec["start"].get("from_unit")})
        return
    if spec["kind"] == "sp":
        write_xyz(wd / "opt.xyz", sym, x0, f"Stage-31 {spec['uid']} single-point geometry")
        for lvl in spec.get("sp", ["b3lyp"]):
            rec["L_E" if lvl == "b3lyp" else "L_M"] = backend.single_point(sym, x0, spec["charge"], lvl, wd, lvl)
        rec.update({"status": "DONE", "species_unit": spec["start"].get("from_unit"), "actuator": actuator_value(x0, act, akind)})
        return
    xo, e, steps, t_opt, mf = backend.optimise(sym, x0, spec["charge"], wd / "opt", clamp)
    write_xyz(wd / "opt.xyz", sym, xo, f"Stage-31 {spec['uid']} L_geo charge {spec['charge']}" + (f" clamp {clamp}" if clamp else ""))
    g0, g1 = backend.graph(sym, x0), backend.graph(sym, xo)
    rec.update({"status": "DONE", "E_Lgeo_Eh": e, "opt_steps": steps, "actuator": actuator_value(xo, act, akind), "clamp": clamp[2] if clamp else None,
                "graph_preserved": g0 == g1, "ring_planarity_A": ring_planarity(xo), "conformer": conformer_signature(sym, xo, g1),
                "timing_s": {"opt": t_opt}})
    if spec.get("stability", spec["kind"] != "opt_lgeo"):
        rec["L_geo_stability"] = backend.stability(mf)
        rec["timing_s"]["stab"] = rec["L_geo_stability"]["wall_s"]
    for lvl in spec.get("sp", [] if spec["kind"] == "opt_lgeo" else ["b3lyp"]):
        key = "L_E" if lvl == "b3lyp" else "L_M"
        rec[key] = backend.single_point(sym, xo, spec["charge"], lvl, wd, lvl)
        rec["timing_s"][f"sp_{lvl}"] = rec[key]["wall_s"]
    if spec.get("site") is not None:
        a = len(sym) - 1
        d = float(np.linalg.norm(xo[a] - xo[spec["site"]]))
        other = min(float(np.linalg.norm(xo[a] - xo[i])) for i, s in enumerate(sym) if s != "H" and i != spec["site"])
        rec["mapping"] = {"proton_on_site": bool(d <= 1.10 and d < other), "d_site_A": d, "d_nearest_other_heavy_A": other}


def state_ok(r) -> bool:
    if not r or r.get("status") not in ("DONE",):
        return False
    st = r.get("L_geo_stability")
    ok = bool(r.get("graph_preserved", True) and r.get("ring_planarity_A", 0.0) <= 0.10)
    if st is not None:
        ok = ok and st["internal_stable"] and st["external_stable"]
    if r.get("L_E"):
        ok = ok and r["L_E"]["converged"] and r["L_E"]["homo_lumo_gap_eV"] >= 1.0
    if r.get("mapping"):
        ok = ok and r["mapping"]["proton_on_site"]
    return bool(ok)


# ---------------------------------------------------------------------- scheduler
def on_ac() -> bool:
    try:
        return "AC Power" in subprocess.run(["pmset", "-g", "batt"], capture_output=True, text=True, timeout=20).stdout
    except Exception:                                                   # noqa: BLE001
        return False


# Battery-aware launch policy (RELEASE1_EXECUTION.md section 7). It only ever gates NEW launches; running units are never signalled.
BATTERY_FULL_PCT, BATTERY_FLOOR_PCT = 50, 25    # >= 50 %: launch normally; 25-50 %: no new expensive launch; < 25 %: no new launch
EXPENSIVE_CORE_H = 0.05                          # projected allocated core-h at or above which a launch counts as expensive


def power_state() -> dict:
    """{'ac': bool, 'pct': int | None} from pmset; 'ok': False if pmset cannot be read (treated as 'do not launch')."""
    try:
        out = subprocess.run(["pmset", "-g", "batt"], capture_output=True, text=True, timeout=20).stdout
    except Exception:                                                   # noqa: BLE001
        return {"ok": False, "ac": False, "pct": None}
    m = re.search(r"(\d+)%", out)
    return {"ok": "drawing from" in out, "ac": "AC Power" in out, "pct": int(m.group(1)) if m else None}


def launch_permitted(state: dict, projection: float) -> tuple:
    """(allowed, reason) for one new launch of the given projected cost under the battery-aware policy."""
    if not state.get("ok"):
        return False, "power state unreadable"
    if state["ac"]:
        return True, "AC"
    pct = state.get("pct")
    if pct is None:
        return False, "battery level unreadable"
    if pct >= BATTERY_FULL_PCT:
        return True, f"battery {pct}% >= {BATTERY_FULL_PCT}%"
    if pct < BATTERY_FLOOR_PCT:
        return False, f"battery {pct}% < {BATTERY_FLOOR_PCT}%: no new launch"
    if projection >= EXPENSIVE_CORE_H:
        return False, f"battery {pct}% in [{BATTERY_FLOOR_PCT},{BATTERY_FULL_PCT}): expensive launch ({projection:.3f} core-h) paused"
    return True, f"battery {pct}%: inexpensive launch ({projection:.3f} core-h)"


def live_unit_pid(run_dir, uid):
    """pid of a live `isr31.cli unit <run_dir> <uid>` process (e.g. launched by a previous driver), else None."""
    out = subprocess.run(["pgrep", "-f", f"isr31.cli unit {Path(run_dir)} {uid}$"], capture_output=True, text=True).stdout.split()
    return int(out[0]) if out else None


class PidHandle:
    """Popen-like handle for an adopted unit process: poll() is None while the pid is alive. It is never signalled."""

    def __init__(self, pid):
        self.pid = pid

    def poll(self):
        st = subprocess.run(["ps", "-o", "stat=", "-p", str(self.pid)], capture_output=True, text=True).stdout.strip()
        return None if st and not st.startswith("Z") else 0                # gone or zombie -> finished


class Scheduler:
    """Priority-ordered launcher. ready(spec) -> True | False (wait) | None (never: NOT_APPLICABLE). Strict reservation via budget.
    mode='inline' runs units in this process (dry runs / tests); mode='subprocess' launches `python -B -m isr31.cli unit <run> <uid>`."""

    def __init__(self, run_dir, budget, projection, backend=None, mode="subprocess", lanes=K.LANES, ac_check=True, poll_s=5.0, power=None,
                 power_wait_s=30.0, committed=None, guard_stop=False):
        self.run_dir, self.budget, self.projection, self.backend = Path(run_dir), budget, projection, backend
        self.mode, self.lanes, self.ac_check, self.poll_s = mode, lanes, ac_check, poll_s
        self.power, self.power_wait_s = power or power_state, power_wait_s   # ac_check=True enables the battery-aware power gate
        # R1-B2 (sec. 8): committed(spec, elapsed_s) = core-h committed by a running unit (default: its projection); guard_stop: a unit that
        # does not fit waits while anything runs; if it still does not fit with nothing running, it and every later unit -> NOT_RUN_BUDGET.
        self.committed, self.guard_stop = committed, guard_stop
        self.started = {}
        self.plan_f = self.run_dir / "PLAN.json"
        self.plan = rj(self.plan_f) if self.plan_f.exists() else {"started": now(), "decisions": [], "ac_waits": []}

    def _save(self):
        wj(self.plan_f, self.plan)

    def _mark(self, spec, status, **kw):
        wd = self.run_dir / "units" / spec["uid"]
        wd.mkdir(parents=True, exist_ok=True)
        wj(wd / "spec.json", spec)
        wj(wd / "result.json", {"uid": spec["uid"], "status": status, "alloc_core_h": 0.0, **kw})

    def _committed(self, uid):
        spec = rj(self.run_dir / "specs" / f"{uid}.json")
        if self.committed is None:
            return self.projection(spec)
        return self.committed(spec, time.time() - self.started.get(uid, time.time()))

    def _launch(self, spec):
        wj(self.run_dir / "specs" / f"{spec['uid']}.json", spec)
        if self.mode == "inline":
            run_unit(spec, self.backend, self.run_dir)
            return None
        env = {**os.environ, "OMP_NUM_THREADS": str(K.THREADS), "MKL_NUM_THREADS": str(K.THREADS), "OPENBLAS_NUM_THREADS": str(K.THREADS),
               "PYTHONPATH": str(K.S31)}
        log = (self.run_dir / "logs").joinpath(f"{spec['uid']}.log")
        log.parent.mkdir(parents=True, exist_ok=True)
        return subprocess.Popen([K.PY_QM, "-B", "-m", "isr31.cli", "unit", str(self.run_dir), spec["uid"]], cwd=str(K.S31), env=env,
                                stdout=open(log, "w"), stderr=subprocess.STDOUT)

    def run(self, specs: list, ready, tag: str, all_or_nothing=False):
        pending = [s for s in specs if not (self.run_dir / "units" / s["uid"] / "result.json").exists()]
        if all_or_nothing and pending:
            need = sum(self.projection(s) for s in pending)
            ok = self.budget.allows(need, 0.0)
            self.plan["decisions"].append({"phase": tag, "block": [s["uid"] for s in pending], "time": now(), "spent": self.budget.spent(),
                                           "block_projection": need, "launch": ok})
            self._save()
            if not ok:
                for s in pending:
                    self._mark(s, "NOT_RUN_BUDGET", block_projection=need)
                return
        running = {}
        while pending or running:
            for u, p in list(running.items()):
                if p is None or p.poll() is not None:
                    running.pop(u)
            progressed = False
            for s in list(pending):
                if len(running) >= self.lanes:
                    break
                rd = ready(s)
                if rd is None:
                    self._mark(s, "NOT_APPLICABLE")
                    pending.remove(s)
                    progressed = True
                    continue
                if not rd:
                    continue
                proj = self.projection(s)
                if self.ac_check:
                    st = self.power()
                    allowed, why = launch_permitted(st, proj)
                    if not allowed:                                     # wait in order (no skipping ahead); running units continue untouched
                        pw = self.plan.setdefault("power_waits", [])
                        if pw and pw[-1]["uid"] == s["uid"] and pw[-1]["reason"] == why:   # one record per wait episode
                            pw[-1].update(until=now(), n=pw[-1]["n"] + 1, running=sorted(running))
                        else:
                            self.plan["ac_waits"].append(now())
                            pw.append({"time": now(), "until": now(), "n": 1, "uid": s["uid"], "state": st, "reason": why,
                                       "running_at_start": sorted(running), "running": sorted(running)})
                        self._save()
                        time.sleep(self.power_wait_s)
                        progressed = True                               # a power wait is a wait, never 'dependency unmet' (R1 secs. 6-7)
                        break
                if self.mode == "subprocess" and (pid := live_unit_pid(self.run_dir, s["uid"])):   # never duplicate a live unit
                    running[s["uid"]] = PidHandle(pid)
                    self.started[s["uid"]] = (self.run_dir / "units" / s["uid"] / "spec.json").stat().st_mtime \
                        if (self.run_dir / "units" / s["uid"] / "spec.json").exists() else time.time()
                    self.plan["decisions"].append({"phase": tag, "uid": s["uid"], "time": now(), "adopted_live_pid": pid})
                    pending.remove(s)
                    progressed = True
                    self._save()
                    continue
                reserved = sum(self._committed(u) for u in running)
                ok = self.budget.allows(proj, reserved)
                if not ok and self.guard_stop and running:
                    break                                               # wait: running units may finish below their committed cost
                self.plan["decisions"].append({"phase": tag, "uid": s["uid"], "time": now(), "spent": self.budget.spent(), "reserved": reserved,
                                               "projection": proj, "launch": ok, **({"guard": True} if self.guard_stop else {})})
                pending.remove(s)
                if ok:
                    running[s["uid"]] = self._launch(s)
                    self.started[s["uid"]] = time.time()
                else:
                    self._mark(s, "NOT_RUN_BUDGET", projection=proj, **({"guard": "credible upper bound exceeds remaining authorization"}
                                                                         if self.guard_stop else {}))
                    if self.guard_stop:                                 # stop further launches; later units stay in the denominator
                        for r in list(pending):
                            self._mark(r, "NOT_RUN_BUDGET", projection=self.projection(r), guard=f"launches stopped at {s['uid']}")
                            pending.remove(r)
                        self._save()
                        progressed = True
                        break
                progressed = True
                self._save()
            if not progressed and running:
                time.sleep(self.poll_s)
            elif not progressed and not running and pending:
                break                                                   # nothing ready and nothing running: dependency unmet
        self._save()


def ledger(run_dir):
    return read_jsonl(Path(run_dir) / "ledger.jsonl")
