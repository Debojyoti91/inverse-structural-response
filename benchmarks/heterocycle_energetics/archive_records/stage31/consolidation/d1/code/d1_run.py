"""D1 driver. Refuses any QM without run/APPROVAL_D1.json and a matching freeze manifest.

  cd stage31 && PYTHONPATH=$PWD ISR31_MAXMEM_MB=48000 $PY -B consolidation/d1/code/d1_run.py plan       (zero QM: specs, cost, order)
                                                                                     ... preflight  (zero QM: all checks, writes run/PREFLIGHT_D1.json)
                                                                                     ... run        (QM; needs approval + freeze match)
                                                                                     ... status     (zero QM)
                                                                                     ... evaluate   (zero QM: d1_analyse -> run/D1_RESULTS.json)

Execution: 2 lanes x 4 threads; frozen isr31 Scheduler (strict reservation, guard_stop: a unit launches only if spent + upper bounds of
running units + its own upper bound <= stop); battery/lid-aware launch gate (isr31.ops2, as in Releases 2-3); completed units never
re-run; interrupted units preserved in run/_incomplete and restarted; FAILED_TECHNICAL recorded and never retried."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_common as C  # noqa: E402
import d1_specs as SP  # noqa: E402

sys.path.insert(0, str(C.S31))
from isr31 import config as K  # noqa: E402
from isr31 import units as U  # noqa: E402
from isr31.cost import Budget  # noqa: E402

FREEZE = C.D1 / "freeze" / "FREEZE_SHA256_D1.json"
APPROVAL = C.RUN / "APPROVAL_D1.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def freeze_check():
    if not FREEZE.exists():
        return False, ["freeze manifest missing"]
    man = C.rj(FREEZE)["files"]
    bad = [p for p, h in man.items() if not (C.ROOT / p).exists() or sha(C.ROOT / p) != h]
    return not bad, bad


class D1Scheduler(U.Scheduler):
    def _launch(self, spec):
        C.wj(self.run_dir / "specs" / f"{spec['uid']}.json", spec)
        env = {**os.environ, "OMP_NUM_THREADS": str(K.THREADS), "MKL_NUM_THREADS": str(K.THREADS), "OPENBLAS_NUM_THREADS": str(K.THREADS),
               "PYTHONPATH": str(K.S31), "ISR31_MAXMEM_MB": os.environ.get("ISR31_MAXMEM_MB", "48000")}
        log = self.run_dir / "logs" / f"{spec['uid']}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        if spec["arm"] == "descriptor":
            cmd = [C.PY_QM, "-B", str(HERE / "d1_desc_unit.py"), str(self.run_dir), spec["uid"]]
        else:
            cmd = [C.PY_QM, "-B", "-m", "isr31.cli", "unit", str(self.run_dir), spec["uid"]]
        return subprocess.Popen(cmd, cwd=str(K.S31), env=env, stdout=open(log, "w"), stderr=subprocess.STDOUT)


def all_specs():
    return C.rj(C.RUN / "SPECS_D1.json")["specs"]


def status():
    sp = all_specs()
    res = {}
    for s in sp:
        f = C.RUN / "units" / s["uid"] / "result.json"
        res[s["uid"]] = C.rj(f).get("status") if f.exists() else "PENDING"
    led = C.RUN / "ledger.jsonl"
    spent = sum(json.loads(l)["alloc_core_h"] for l in led.read_text().splitlines() if l.strip()) if led.exists() else 0.0
    counts = {}
    for v in res.values():
        counts[v] = counts.get(v, 0) + 1
    return {"counts": counts, "spent_alloc_core_h": spent, "units": res}


def run():
    ok, bad = freeze_check()
    if not ok:
        sys.exit(f"REFUSED: freeze mismatch {bad}")
    if not APPROVAL.exists():
        sys.exit("REFUSED: run/APPROVAL_D1.json absent (budget authorisation required)")
    ap = C.rj(APPROVAL)
    if ap.get("scope") != "D1" or not (0 < ap["stop"] <= ap["ceiling"]):
        sys.exit(f"REFUSED: approval malformed {ap}")
    pf = C.RUN / "PREFLIGHT_D1.json"
    if not pf.exists() or not C.rj(pf).get("pass"):
        sys.exit("REFUSED: preflight not passed")
    from isr31 import ops2
    U.launch_permitted = ops2.launch_permitted2                         # process-local: lid-aware battery gate (Releases 2-3 policy)
    sp = all_specs()
    ub = {s["uid"]: s["upper_bound"] for s in sp}
    budget = Budget(ap["ceiling"], ap["stop"], [C.RUN / "ledger.jsonl"])
    sch = D1Scheduler(C.RUN, budget, projection=lambda s: s["upper_bound"], mode="subprocess", lanes=K.LANES, ac_check=True,
                      power=ops2.power_state2, committed=lambda s, el: ub[s["uid"]], guard_stop=True)
    def ready(s):
        """Failure stop rule (D1_PROTOCOL section 8): once >= 4 units of an arm failed technically and the arm's failure fraction among its
        completed units is >= 25 %, no further unit of that arm is launched (recorded NOT_APPLICABLE, reason in run/STOP_RULE_D1.json)."""
        done = [x for x in sp if x["arm"] == s["arm"] and (C.RUN / "units" / x["uid"] / "result.json").exists()]
        st = [C.rj(C.RUN / "units" / x["uid"] / "result.json").get("status") for x in done]
        nf = sum(v == "FAILED_TECHNICAL" for v in st)
        if nf >= 4 and nf / max(1, len(st)) >= 0.25:
            C.wj(C.RUN / "STOP_RULE_D1.json", {"arm": s["arm"], "failed": nf, "completed": len(st), "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
            return None
        return True

    sch.run(sp, ready=ready, tag="D1")
    C.wj(C.RUN / "STATUS_D1.json", {"finished": time.strftime("%Y-%m-%dT%H:%M:%S"), **status()})


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "status"
    if cmd == "plan":
        if FREEZE.exists():
            sys.exit("REFUSED: D1 is frozen; SPECS_D1.json may not be regenerated")
        pred = C.rj(C.RUN / "PREDICTIONS_D1.json")
        sp = SP.specs(pred)
        C.wj(C.RUN / "SPECS_D1.json", {"specs": sp, "cost": SP.cost(sp)})
        print(json.dumps(SP.cost(sp), indent=1))
    elif cmd == "preflight":
        import d1_preflight
        sys.exit(0 if d1_preflight.main() else 1)
    elif cmd == "run":
        run()
    elif cmd == "status":
        print(json.dumps({k: v for k, v in status().items() if k != "units"}, indent=1))
    elif cmd == "evaluate":
        import d1_analyse
        d1_analyse.main()
