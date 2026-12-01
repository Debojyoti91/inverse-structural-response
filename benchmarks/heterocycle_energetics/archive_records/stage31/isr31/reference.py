"""Group-2 family reference (STAGE31_PROTOCOL section 4.2). Establishes the family's own ISR actuator and response coefficient from its own
QM; nothing is transferred from the triazine.

R1  ISR setup of the parent (isr_setup_wrapper.py -> frozen Stage-23 setup), ISR target = +0.010 e in f- at the target site (app C)
R2  actuator screen (frozen Stage-25 analyse, zero QM): top single internal coordinate, retention r, dc*; gate r >= 0.5
R3  L_geo parent units: REF_neutral, REF_<site> relaxed cations, clamp ladder REF_<site>_{minus,zero,plus} at c0 - dc*, c0, c0 + dc*
    (all with L_E and L_M), parent cation Hessians REF_HS_<site>
R4  family response (s_B central difference, ddelta_plus, tau = 0.5 ddelta_plus) and the reference gate (isr.reference_gate);
    REFERENCE.json completes the PENDING family only if the gate passes."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

from . import config as K
from . import isr as ISR
from .io import read_xyz, rj, wj, write_xyz

RETENTION_MIN = 0.5


def rel(p):
    """Path relative to the project root when inside it (normal runs), absolute otherwise (scratch dry runs)."""
    p = Path(p).resolve()
    try:
        return str(p.relative_to(K.ROOT))
    except ValueError:
        return str(p)


class Reference:
    def __init__(self, name: str, build_report, parent_id: str):
        self.fam0 = K.FAMILIES[name]
        self.name = name
        self.dir = K.REF / name
        self.run = self.dir / "run"
        rec = rj(build_report)["records"][parent_id]
        self.parent_xyz = K.ROOT / rec["neutral_starts"][0]["file"]
        self.target = self.fam0.sites[self.fam0.target_site]
        self.symmetric_sites = name == "pyrimidine"                     # parent N1/N3 are symmetry-equivalent (C2v)

    # R1
    def isr_inputs(self):
        sym, x = read_xyz(self.parent_xyz)
        write_xyz(self.dir / "isr" / "inputs" / f"{self.name}.xyz", sym, x, f"Stage-31 {self.name} parent start (core map first)")

    def isr_setup_cmd(self, workers=4, threads=4):
        return [K.PY_QM, "-B", str(K.S31 / "isr31" / "isr_setup_wrapper.py"), self.name, str(self.target), str(self.dir), str(workers), str(threads)]

    def run_isr_setup(self, workers=4, threads=4):
        self.isr_inputs()
        import os
        env = {**os.environ, "OMP_NUM_THREADS": str(threads), "MKL_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": str(threads)}   # R0 phases at 4 threads
        return subprocess.run(self.isr_setup_cmd(workers, threads), cwd=str(K.S31), capture_output=True, text=True, env=env)

    # R2 (fresh process: s23_core reads STAGE23_SETUP_ROOT at import)
    def actuator_cmd(self):
        code = (f"import json,sys; sys.path.insert(0, {str(K.S31)!r}); from isr31 import isr; "
                f"r = isr.actuator_screen({self.name!r}, {str(self.dir / 'isr_setup')!r}, {str(self.dir / 'isr_run')!r}); "
                f"open({str(self.dir / 'ACTUATOR.json')!r}, 'w').write(json.dumps(r, indent=1, default=float))")
        return [K.PY_QM, "-B", "-c", code]

    def actuator(self):
        f = self.dir / "ACTUATOR.json"
        return rj(f) if f.exists() else None

    # R3
    def specs(self):
        act = self.actuator()
        if act is None:
            return []
        atoms, kind, dcs = act["actuator_atoms"], act["actuator_kind"], act["dc_star"]
        base = lambda uid, k, ch, start, **kw: {"uid": uid, "kind": k, "charge": ch, "start": start, "candidate": "parent", "family": self.name,
                                                "actuator": atoms, "actuator_kind": kind, **kw}
        out = [base("REF_neutral", "opt_full", 0, {"xyz": str(self.parent_xyz.relative_to(K.ROOT))}, stability=True, sp=["b3lyp", "pbe0"])]
        for s in (self.fam0.target_site, self.fam0.other_site):
            i = self.fam0.sites[s]
            out.append(base(f"REF_{s}", "opt_full", 1, {"from_unit": "REF_neutral", "attach_site": i}, site=i, stability=True, sp=["b3lyp", "pbe0"]))
            for tag, f in (("minus", -1), ("zero", 0), ("plus", 1)):
                out.append(base(f"REF_{s}_{tag}", "opt_clamped", 1, {"from_unit": "REF_neutral", "attach_site": i}, site=i, stability=True,
                                sp=["b3lyp", "pbe0"], clamp={"atoms": atoms, "kind": kind, "value": ("c0", f * dcs)}))
            out.append(base(f"REF_HS_{s}", "hess", 1, {"from_unit": f"REF_{s}"}))
        return out

    def resolve_clamps(self, spec):
        """Clamp values are relative to c0 of REF_neutral (known only after it ran)."""
        if spec.get("clamp") and isinstance(spec["clamp"]["value"], (list, tuple)):
            c0 = rj(self.run / "units" / "REF_neutral" / "result.json")["actuator"]
            spec = {**spec, "clamp": {**spec["clamp"], "value": c0 + spec["clamp"]["value"][1]}}
        return spec

    # R4
    def evaluate(self):
        act = self.actuator()
        u = lambda uid: rj(self.run / "units" / uid / "result.json") if (self.run / "units" / uid / "result.json").exists() else None
        t, o = self.fam0.target_site, self.fam0.other_site
        need = ["REF_neutral", f"REF_{t}", f"REF_{o}"] + [f"REF_{s}_{g}" for s in (t, o) for g in ("minus", "zero", "plus")]
        recs = {k: u(k) for k in need}
        if act is None or any(r is None or r.get("status") != "DONE" for r in recs.values()):
            return {"status": "INCOMPLETE", "missing": [k for k, r in recs.items() if r is None or r.get("status") != "DONE"]}
        E = lambda r, lvl="L_E": r[lvl]["E_Eh"] * K.HARTREE_KJ
        ladder = {g: (E(recs[f"REF_{t}_{g}"]) - E(recs[f"REF_{o}_{g}"]), E(recs[f"REF_{t}_{g}"], "L_M") - E(recs[f"REF_{o}_{g}"], "L_M"))
                  for g in ("minus", "zero", "plus")}
        resp = ISR.family_response(ladder, act["dc_star"])
        gate = ISR.reference_gate(resp)
        gate["clauses"]["actuator_retention_ge_0.5"] = act["retention"] >= RETENTION_MIN
        d_par = E(recs[f"REF_{t}"]) - E(recs[f"REF_{o}"])
        if self.symmetric_sites:                                       # numerical-symmetry QC of the parent (N1 and N3 are equivalent)
            gate["clauses"]["parent_symmetry_le_0.1"] = abs(d_par) <= 0.1
        gate["pass"] = all(gate["clauses"].values())
        c0 = recs["REF_neutral"]["actuator"]
        fam = {"actuator": act["actuator_atoms"], "actuator_kind": act["actuator_kind"], "c0": c0, "dc_star": act["dc_star"],
               "s_B": resp["B3LYP"]["s_B"], "s_B_pbe0": resp["PBE0"]["s_B"],
               "delta_rel_parent": E(recs[f"REF_{t}"]) - E(recs[f"REF_{o}"]), "delta_rel_parent_pbe0": E(recs[f"REF_{t}"], "L_M") - E(recs[f"REF_{o}"], "L_M"),
               "delta_s_parent": ladder["zero"][0], "delta_s_parent_pbe0": ladder["zero"][1], "ddelta_plus": resp["B3LYP"]["ddelta_plus"],
               "tau": resp["B3LYP"]["tau"],
               "parent_records": {"rel_target": rel(self.run / "units" / f"REF_{t}"), "rel_other": rel(self.run / "units" / f"REF_{o}"),
                                  "hess_target": rel(self.run / "units" / f"REF_HS_{t}"), "hess_other": rel(self.run / "units" / f"REF_HS_{o}")}}
        out = {"status": "EVALUATED", "actuator_screen": act, "ladder": ladder, "response": resp, "gate": gate, "family": fam,
               "symmetry_check_delta_rel_parent": fam["delta_rel_parent"]}
        wj(self.dir / "REFERENCE.json", out)
        return out
