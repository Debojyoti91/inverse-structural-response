"""Stage-31 command line (run from stage31/, rl_cdftrsp python, -B):
  python -B -m isr31.cli build G1|G2            Tier 0 in the isolated RDKit env (zero QM)
  python -B -m isr31.cli project                measured-rate projection of the proposed pilot (zero QM) -> run/PILOT_PROJECTION.json
  python -B -m isr31.cli drive G1|G2            execute the pilot for one group. REFUSES unless run/pilot/APPROVAL.json exists
  python -B -m isr31.cli unit <run_dir> <uid>   one unit (used by the scheduler)
  python -B -m isr31.cli report G1|G2           zero-QM summary -> run/pilot/<group>_REPORT.json
  python -B -m isr31.cli dryrun                 the whole pilot logic on the mock backend in a scratch directory (zero QM)"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from . import config as K
from . import cost as C
from .io import read_xyz, rj, wj
from .units import Scheduler, attach_h, run_unit

PILOT = K.RUN / "pilot"
GROUPS = {"G1": {"family": "124triazine", "lib": K.LIB / "group1", "parent": None},
          "G2": {"family": "pyrimidine", "lib": K.LIB / "group2", "parent": "Q00"}}


def lib_rows(group):
    return list(csv.DictReader(open(GROUPS[group]["lib"] / "library.csv")))


def negative_controls(group):
    return [r["id"] for r in lib_rows(group) if r.get("tier3_negative_control") == "yes"]


def build(group):
    g = GROUPS[group]
    cmd = [K.PY_RDKIT, "-B", str(K.S31 / "isr31" / "chem.py"), str(g["lib"] / "library.csv"), str(g["lib"] / "build"), g["family"]]
    p = subprocess.run(cmd, capture_output=True, text=True)
    print(p.stdout[-3000:], p.stderr[-3000:])
    return p.returncode


# ---------------------------------------------------------------------- projection helpers
def spec_symbols(spec, run_dir):
    st = spec["start"]
    if "xyz" in st:
        sym = read_xyz(K.ROOT / st["xyz"])[0]
    else:
        f = Path(run_dir) / "units" / st["from_unit"] / "opt.xyz"
        sym = read_xyz(f)[0] if f.exists() else None
        if sym is None:
            spec_f = Path(run_dir) / "specs" / f"{st['from_unit']}.json"
            sym = spec_symbols(rj(spec_f), run_dir) if spec_f.exists() else None
    if sym is not None and st.get("attach_site") is not None:
        sym = list(sym) + ["H"]
    return sym


def projector(model, run_dir):
    def proj(spec):
        sym = spec_symbols(spec, run_dir)
        if sym is None:
            return 0.0
        kind = {"opt_lgeo": "opt_lgeo", "opt_full": "opt_full", "opt_clamped": "opt_clamped", "opt_replica": "opt_replica", "sp": "sp", "hess": "hess"}[spec["kind"]]
        return C.unit_cost(model, kind, sym, n_sp=len(spec.get("sp", [])) or 1, stab=spec.get("stability", True))
    return proj


def ready_factory(run_dir):
    def ready(spec):
        fu = spec["start"].get("from_unit")
        if fu is None:
            return True
        f = Path(run_dir) / "units" / fu / "result.json"
        if not f.exists():
            return False
        return True if rj(f).get("status") in ("DONE", "REUSED") else None
    return ready


# ---------------------------------------------------------------------- pilot driver
def drive(group, mode="subprocess", backend=None, run_dir=PILOT, ac_check=True, approval=None, isr_setup_fn=None):
    from .workflow import Campaign
    run_dir = Path(run_dir)
    appr = approval or (rj(run_dir / "APPROVAL.json") if (run_dir / "APPROVAL.json").exists() else None)
    if appr is None or group not in appr.get("groups", []):
        raise SystemExit(f"no approval for {group}: write {run_dir / 'APPROVAL.json'} with ceiling, stop, groups (the user's release)")
    g = GROUPS[group]
    model = C.fit_model() if mode == "subprocess" else _mock_model()
    ledgers = [run_dir / "ledger.jsonl", K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl"]
    budget = C.Budget(appr["ceiling"], appr["stop"], ledgers)
    sch = Scheduler(run_dir, budget, projector(model, run_dir), backend=backend, mode=mode, ac_check=ac_check)
    ready = ready_factory(run_dir)
    log = {"group": group, "steps": []}
    fam = K.family(g["family"])
    br = g["lib"] / "build" / "BUILD_REPORT.json"
    if g["parent"]:
        from .reference import Reference
        ref = Reference(g["family"], br, g["parent"])
        ref.run = run_dir
        if not (ref.dir / "isr_setup" / g["family"] / "system.json").exists():
            proj = 2.5                                                   # measured Stage-23 setup cost for a 9-10 atom azine (about 2 core-h) + margin
            if not budget.allows(proj, 0.0):
                log["steps"].append({"R1": "NOT_RUN_BUDGET"})
                wj(run_dir / f"{group}_DRIVE.json", log)
                return log
            r = isr_setup_fn(ref) if isr_setup_fn else ref.run_isr_setup()
            log["steps"].append({"R1": getattr(r, "returncode", r)})
        if ref.actuator() is None:
            subprocess.run(ref.actuator_cmd(), cwd=str(K.S31)) if isr_setup_fn is None else isr_setup_fn(ref, actuator=True)
        specs = ref.specs()
        if not specs:
            log["steps"].append({"R2": "no actuator"}); wj(run_dir / f"{group}_DRIVE.json", log); return log
        first, rest = specs[:1], specs[1:]
        sch.run(first, ready, "REF")
        sch.run([ref.resolve_clamps(s) for s in rest], ready, "REF")
        ev = ref.evaluate()
        log["steps"].append({"R4": ev.get("gate")})
        fam = K.family(g["family"])
        if fam.status != "REFERENCE_MEASURED":
            log["stop"] = "Group-2 reference gate failed or incomplete: no candidate is judged (protocol section 4.2)"
            wj(run_dir / f"{group}_DRIVE.json", log)
            return log
    cand = [c for c, v in rj(br)["records"].items() if v["valid"] and c != g["parent"]]
    camp = Campaign(run_dir, fam, br, negative_controls(group))
    camp.build = {c: v for c, v in camp.build.items() if c in cand}
    sch.run([s for c in cand for s in camp.t1_specs(c)], ready, "T1")
    sch.run([s for c in cand for s in camp.t1sp_specs(c)], ready, "T1SP")
    sch.run([s for c in cand if camp.kept_neutral(c) for s in camp.t2_specs(c)], ready, "T2")
    refs = {r["id"] for r in lib_rows(group) if r.get("role") in ("matched_reference", "reference")}
    t3 = [c for c in cand if c not in refs and camp.e1_eligible(c)] + [c for c in negative_controls(group) if c in cand and c not in refs
                                                                         and camp.t2_outcome(c).get("status") == "DONE" and not camp.e1_eligible(c)]
    log["tier3_candidates"] = t3
    q = qrrho_fn(mode)
    for c in t3:
        specs = camp.t3c_specs(c)
        sch.run(specs[:sum(1 for s in specs if s["uid"].startswith("CFN_"))], ready, f"C:{c}", all_or_nothing=True)
        sch.run([s for s in specs if not s["uid"].startswith("CFN_")], ready, f"C:{c}", all_or_nothing=True)
        gate = camp.gate_c(c, q)
        log["steps"].append({f"gate:{c}": gate.get("decision"), "reason": gate.get("reason")})
        if gate.get("decision") == "CONTINUE" and c not in negative_controls(group):
            sch.run(camp.t3cert_specs(c), ready, f"CERT:{c}")
    wj(run_dir / f"{group}_DRIVE.json", log)
    return log


def qrrho_fn(mode):
    if mode != "subprocess":
        return lambda f, T=298.15: 0.0
    sys.path.insert(0, str(K.ROOT / "stage30/p4/code"))
    import p4
    return p4.qrrho_dG


def _mock_model():
    m = {"step": {"a": 1e-6, "b": 3.0}, "stab": {"a": 1e-6, "b": 3.0}, "sp_incore": {"a": 1e-7, "b": 3.0}, "sp_direct": {"a": 3e-7, "b": 3.0},
         "hess": {"a": 1e-7, "b": 4.0}, "steps": {"relaxed": {"central": 10, "high": 17}, "clamped": {"central": 11, "high": 15},
                                                  "replica": {"central": 17, "high": 26}}, "threads": 4}
    return m


def report(group, run_dir=PILOT, mode="subprocess"):
    from .workflow import Campaign
    from . import classify as CL
    g = GROUPS[group]
    fam = K.family(g["family"])
    br = g["lib"] / "build" / "BUILD_REPORT.json"
    rows = {r["id"]: r for r in lib_rows(group)}
    camp = Campaign(run_dir, fam, br, negative_controls(group))
    preds = rj(g["lib"] / "PREDICTIONS.json") if (g["lib"] / "PREDICTIONS.json").exists() else {}
    q = qrrho_fn(mode)
    out = {"group": group, "family": fam.to_json(), "candidates": {}}
    for c, v in camp.build.items():
        if c == g["parent"]:
            continue
        rec = {"valid": v["valid"], "role": rows.get(c, {}).get("role"), "prediction": preds.get("candidates", {}).get(c)}
        if v["valid"]:
            o = camp.t2_outcome(c)
            rec["tier2"] = o
            cert = camp.certify(c, q) if o.get("status") == "DONE" else None
            if cert:
                rec["certification"] = {k: cert.get(k) for k in ("decomp", "decomp_pbe0", "consistency", "certification", "outcome_class", "thermo")}
                d = cert.get("decomp")
                rec["continuous"] = CL.continuous_metrics({"A": d and d["A"], "A_pred": o.get("A_pred"), "dc": o.get("dc"), "rho": o.get("rho"),
                                                           "gamma": d and d["gamma"], "N": o.get("N"), "rest": d and d["rest"], "C": d and d["C"], "R": d and d["R"]})
        out["candidates"][c] = rec
    led = [json.loads(l) for l in (Path(run_dir) / "ledger.jsonl").read_text().splitlines()] if (Path(run_dir) / "ledger.jsonl").exists() else []
    out["cost"] = {"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_core_h"] for x in led),
                   "low_cpu_over_wall": [x["uid"] for x in led if x.get("cpu_over_wall") is not None and x["cpu_over_wall"] < K.LOW_CPU_OVER_WALL]}
    wj(Path(run_dir) / f"{group}_REPORT.json", out)
    return out


def main():
    a = sys.argv[1]
    if a == "build":
        sys.exit(build(sys.argv[2]))
    if a == "unit":
        run_dir, uid = Path(sys.argv[2]), sys.argv[3]
        spec = rj(run_dir / "specs" / f"{uid}.json")
        from .qm import FrozenBackend
        run_unit(spec, FrozenBackend(), run_dir)
        return
    if a == "drive":
        print(json.dumps(drive(sys.argv[2]), indent=1, default=str))
        return
    if a == "report":
        print(json.dumps(report(sys.argv[2])["cost"], indent=1))
        return
    if a == "project":
        from .projection import project
        print(json.dumps(project(), indent=1, default=str)[:4000])
        return
    if a == "dryrun":
        from .dryrun import main as dm
        dm()
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
