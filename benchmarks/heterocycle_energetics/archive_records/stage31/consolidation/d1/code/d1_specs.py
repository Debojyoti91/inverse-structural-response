"""D1 unit specifications, priority order and cost projections (zero QM).

Descriptor arm DA_* (ISR level, the Stage-25 actuator-demonstration protocol): RKS B3LYP-D3(BJ)/aug-cc-pVDZ constrained optimisation of the
  parent neutral with one coordinate clamped at c0_ISR +- dc*_k, then the Stage-23 property evaluation (neutral RKS + gradient, vertical UKS
  cation, Multiwfn Hirshfeld f-). Run by d1_desc_unit.py.
Functional arm FA_* (Stage-27/31 ladder protocol): parent cation (target or other site) at L_geo with the same coordinate clamped at
  c0_Lgeo + {-dc*, 0, +dc*}; L_geo stability; L_E and L_M single points. Run by the frozen isr31 unit runner (FrozenBackend).
Existing units (triazine top: Stage 25 descriptor + Stage 27 ladder; pyrimidine top: Stage-31 REF ladder) are reused, never recomputed."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import d1_common as C  # noqa: E402

# measured analogues (allocated core-h): Stage-25 demo_triazine124_p_full_opt_and_point 0.227; Stage-31 REF_N*_{minus,zero,plus} 0.091-0.103
PROJ_CENTRAL = {"DA": 0.23, "FA": 0.10}
PROJ_UB = {"DA": 0.57, "FA": 0.26}           # 2.5 x central: about 25-30 optimisation steps against 9-14 measured


def short(label):
    return label.replace("Angle(", "A_").replace("Separation(", "S_").replace("...", "_").replace("-", "").replace(")", "")


def specs(pred):
    out = []
    for name, P in pred["parents"].items():
        par = C.PARENTS[name]
        for c in P["harmonic"]["coords"]:
            tag = f"{name}_{short(c['label'])}"
            # descriptor arm: every coordinate except the triazine top (already measured in Stage 25, and part of the calibration history)
            if not (name == "triazine124" and c["role"].startswith("ISR_TOP")):
                for sgn, s in (("p", +1), ("m", -1)):
                    out.append({"uid": f"DA_{tag}_{sgn}", "arm": "descriptor", "parent": name, "label": c["label"], "role": c["role"], "sign": s,
                                "clamp": {"atoms": c["atoms"], "kind": c["clamp_kind"], "value": c["clamp_isr"]["plus" if s > 0 else "minus"]},
                                "dc_star": c["dc_star"], "unit": c["unit"], "projection": PROJ_CENTRAL["DA"], "upper_bound": PROJ_UB["DA"]})
            if not c["new_qm"]:
                continue                                                 # top-coordinate cation ladders exist (calibration only)
            for site_key in ("target_site", "other_site"):
                site = par[site_key]
                slab = par["target_label"] if site_key == "target_site" else par["other_label"]
                for g in ("minus", "zero", "plus"):
                    out.append({"uid": f"FA_{tag}_{slab}_{g}", "arm": "functional", "parent": name, "label": c["label"], "role": c["role"],
                                "kind": "opt_clamped", "charge": 1, "start": {"xyz": par["lgeo_neutral"], "attach_site": site}, "site": site,
                                "stability": True, "sp": ["b3lyp", "pbe0"], "clamp": {"atoms": c["atoms"], "kind": c["clamp_kind"], "value": c["clamp_lgeo"][g]},
                                "actuator": c["atoms"], "actuator_kind": c["clamp_kind"], "family": par["family"], "candidate": f"parent_{name}",
                                "ladder_point": g, "site_label": slab, "projection": PROJ_CENTRAL["FA"], "upper_bound": PROJ_UB["FA"]})
    return order(out)


# Priority (fixed before data): the two discriminating triazine coordinates' cation ladders, then the pyrimidine heuristic ladder (the
# selection test), then the whole descriptor arm, then the remaining ladders. Within a block: target before other, minus/zero/plus.
PRIORITY = [("functional", "triazine124", "ALT_N"), ("functional", "triazine124", "LOW"), ("functional", "pyrimidine", "HEURISTIC"),
            ("descriptor", "pyrimidine", None), ("descriptor", "triazine124", None),
            ("functional", "triazine124", "MID"), ("functional", "pyrimidine", "ALT_N"), ("functional", "pyrimidine", "LOW")]


def order(sp):
    def key(s):
        for i, (arm, par, role) in enumerate(PRIORITY):
            if s["arm"] == arm and s["parent"] == par and (role is None or s["role"] == role):
                return (i, s["uid"])
        return (len(PRIORITY), s["uid"])
    return sorted(sp, key=key)


def cost(sp):
    c = sum(s["projection"] for s in sp)
    u = sum(s["upper_bound"] for s in sp)
    by = {}
    for s in sp:
        b = by.setdefault(s["arm"], {"n": 0, "central": 0.0, "upper_bound": 0.0})
        b["n"] += 1; b["central"] += s["projection"]; b["upper_bound"] += s["upper_bound"]
    return {"n_units": len(sp), "central_core_h": c, "upper_bound_core_h": u, "by_arm": by,
            "basis": "measured analogues: Stage-25 triazine actuator demo 0.227 alloc core-h (14 SCF incl. 11 optimisation steps + property point); "
                     "Stage-31 pyrimidine REF clamp-ladder cations 0.091-0.103. Upper bound = 2.5 x central per unit (about 25-30 optimisation steps "
                     "against 9-14 measured for these analogues)."}


if __name__ == "__main__":
    import json
    pred = C.rj(C.RUN / "PREDICTIONS_D1.json")
    sp = specs(pred)
    C.wj(C.RUN / "SPECS_D1.json", {"specs": sp, "cost": cost(sp)})
    print(json.dumps(cost(sp), indent=1))
    for s in sp:
        print(s["uid"], s["clamp"]["kind"], round(s["clamp"]["value"], 5))
