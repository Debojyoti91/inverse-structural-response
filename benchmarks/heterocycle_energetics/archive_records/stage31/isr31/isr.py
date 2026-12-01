"""ISR layer. Nothing new is fitted here: every function is a thin adapter around the validated Stage 23/25/27 mathematics.

1. actuator_screen(): the Stage-25 harmonic actuator analysis (stage25/s25_actuator.analyse, unchanged) on a Stage-23-format system:
   retention r = cos^2_{K^-1}(J, grad c) for every primitive internal coordinate, and the minimum-strain clamp change dc* that reaches the
   ISR target (app C: +0.010 e in f- at the target atom).
2. family_response(): the Stage-27 clamp ladder. s_B = [delta_s(c0 + dc*) - delta_s(c0 - dc*)] / (2 dc*) (central difference; this
   reproduces s_B = -5.3034 for the triazine), ddelta_plus = delta_s(c0 + dc*) - delta_s(c0), tau = 0.5 * ddelta_plus.
3. predict(): Tier-1 prediction A_pred = s_B * dc_X, rho = dc_X / dc*, the AGREE band and the design condition.
4. mechanism_slope(): diagnostic only - the slope implied by quadratic fits of each cation's clamp ladder (Stage-27 cation-angle mechanism)."""
from __future__ import annotations

import math
import os
import sys

import numpy as np

from . import config as K


def actuator_screen(name: str, setup_root, run_root) -> dict:
    """Run the frozen Stage-25 analysis on a system written by the Stage-23 setup under setup_root (zero QM)."""
    os.environ["STAGE23_SETUP_ROOT"] = str(setup_root)
    os.environ["STAGE23_RUN_ROOT"] = str(run_root)
    for p in (K.ROOT / "stage25", K.ROOT / "stage23/scripts"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import s23_core as X
    if str(X.SETUP) != str(setup_root):
        raise RuntimeError("s23_core already imported with a different STAGE23_SETUP_ROOT; run in a fresh process")
    import s25_actuator as A
    X.B_SET  # noqa: B018 (module loaded)
    if name not in X.C_SET:
        X.C_SET = tuple(X.C_SET) + (name,)
    res = A.analyse(name)
    best = res["best_single_setting"]
    top = res["top_single"][0]
    conv = math.degrees if top["kind"] == "Angle" else (lambda v: v * 0.52917721092)
    out = {"name": name, "property": res["property"], "delta": res["delta"], "top_single": res["top_single"], "top_pairs": res["top_pairs"],
           "actuator_label": top["label"], "actuator_atoms": top["atoms"], "actuator_kind": "angle" if top["kind"] == "Angle" else "distance",
           "retention": top["retention"], "dc_star": float(conv(best["clamp_change_full_target"][0])),
           "dE_harm_full_target_kcal": best["dE_harm_full_target_kcal"], "dE_isr1_kcal": res["dE_isr1_kcal"]}
    return out


def family_response(ladder: dict, dc_star: float) -> dict:
    """ladder: {"minus": (dB3, dPBE0), "zero": (...), "plus": (...)} with delta_s = E(target cation) - E(other cation), kJ/mol."""
    m, z, p = (ladder[k] for k in ("minus", "zero", "plus"))
    out = {}
    for i, lab in ((0, "B3LYP"), (1, "PBE0")):
        if m[i] is None or z[i] is None or p[i] is None:
            continue
        dplus, dminus = p[i] - z[i], m[i] - z[i]
        out[lab] = {"s_B": (p[i] - m[i]) / (2 * dc_star), "ddelta_plus": dplus, "ddelta_minus": dminus, "tau": 0.5 * dplus,
                    "linearity_plus_over_minus": dplus / (-dminus) if abs(dminus) > 1e-12 else None}
    return out


def reference_gate(resp: dict, u_num=K.U_NUM_FLOOR) -> dict:
    """Group-2 reference gate (STAGE31_PROTOCOL section 4.2): the functional actuator must exist before any candidate is judged."""
    b, p = resp.get("B3LYP"), resp.get("PBE0")
    cl = {"both_methods": b is not None and p is not None}
    if cl["both_methods"]:
        cl.update({"abs_ddelta_plus_ge_3": abs(b["ddelta_plus"]) >= 3.0, "pbe0_same_sign": np.sign(b["ddelta_plus"]) == np.sign(p["ddelta_plus"]),
                   "u_meth_lt_half": abs(b["ddelta_plus"] - p["ddelta_plus"]) < 0.5 * abs(b["ddelta_plus"]),
                   "linear_0.5_to_2": b["linearity_plus_over_minus"] is not None and 0.5 <= b["linearity_plus_over_minus"] <= 2.0,
                   "above_noise": abs(b["ddelta_plus"]) >= 3 * u_num})
    return {"pass": all(cl.values()), "clauses": cl}


def predict(c_X: float, fam: K.Family, c_ref: float | None = None) -> dict:
    c_ref = fam.c0 if c_ref is None else c_ref
    dc = c_X - c_ref
    A_pred = fam.s_B * dc
    return {"c": c_X, "dc": dc, "rho": dc / fam.dc_star, "A_pred": A_pred, "A_band": [A_pred - max(1.0, 0.25 * abs(A_pred)), A_pred + max(1.0, 0.25 * abs(A_pred))],
            "rest_needed_for_target": fam.tau - A_pred, "rest_window_for_E1_flag": sorted([A_pred, fam.tau - A_pred]) if np.sign(A_pred) == np.sign(fam.tau) else None}


def mechanism_slope(ladder_E: dict, c_points: dict, c0: float) -> dict:
    """ladder_E: {site: {"minus": E, "zero": E, "plus": E, "relaxed": (c_rel, E)}} in kJ/mol; quadratic fit per site (4 points) ->
    preferred actuator value c*, stiffness and dE/dc at c0. Returns the implied slope target - other (diagnostic only)."""
    out = {}
    for s, d in ladder_E.items():
        xs = [c_points["minus"], c_points["zero"], c_points["plus"], d["relaxed"][0]]
        ys = [d["minus"], d["zero"], d["plus"], d["relaxed"][1]]
        a, b, c = np.polyfit(xs, ys, 2)
        out[s] = {"c_star": -b / (2 * a), "k": a, "dEdc_at_c0": 2 * a * c0 + b}
    return out
