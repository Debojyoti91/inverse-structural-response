"""D1 analysis and pre-registered decision rules (zero QM). Frozen before any D1 QM; nothing here is fitted to D1 outcomes.

  rl_cdftrsp python -B d1_analyse.py   -> ../run/D1_RESULTS.json

Endpoints (D1_PROTOCOL.md section 6):
  E1 H_MAP  inverse/compliance map on the descriptor arm: target attainment, displacement, strain (and IP cross-talk, secondary)
  E2 H_SEL  functional strain efficiency eta_k = |ddelta+_k| / E_k(QM): is the retention-top coordinate the most efficient?
  E3 MECH   descriptor mediation (H_DESC) vs local protonation-angle mechanism (H_LPA) on the ratio R_k = ddelta+_k / ddelta+_top
  E4        secondary: absolute ddelta in kJ/mol vs both models (Stage-30 AGREE band), linearity, method agreement
Every unit, including failed ones, is kept in the denominators."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import d1_common as C  # noqa: E402

H_MAP_PASS_MIN, H_MAP_PARTIAL_MIN = 12, 8          # of 14 descriptor units
RATIO_TOL = 0.08                                   # relative, = the Stage-23 certification band (8 %)
METHOD_RATIO_TOL = 0.04                            # |R(L_E) - R(L_M)|
DISPLACEMENT_TOL = 0.25                            # |rms_obs / rms_pred - 1| (Stage-30 25 % convention)
EFF_TIE = 0.08                                     # eta_k within 8 % of eta_top counts as a tie
S2_MAX = 0.80                                      # Stage-23 S2_CATION_MAX
LINEARITY = (0.5, 2.0)                             # Stage-31 reference-gate linearity window


def unit(run_dir, uid):
    f = Path(run_dir) / "units" / uid / "result.json"
    return C.rj(f) if f.exists() else None


def fa_ok(r, s):
    if not r or r.get("status") != "DONE":
        return False, "not DONE"
    sys.path.insert(0, str(C.S31))
    from isr31.units import state_ok
    tol = C.CLAMP_TOL_DEG if s["clamp"]["kind"] == "angle" else C.CLAMP_TOL_A
    if r.get("actuator") is None or abs(r["actuator"] - s["clamp"]["value"]) > tol:
        return False, "clamp not held"
    if not state_ok(r):
        return False, "state check failed"
    if not r.get("L_M"):
        return False, "no L_M"
    return True, "ok"


def da_ok(r, s):
    if not r or r.get("status") != "DONE":
        return False, "not DONE"
    tol = C.CLAMP_TOL_DEG if s["clamp"]["kind"] == "angle" else C.CLAMP_TOL_A
    pt = r["point"]
    if r.get("clamp_achieved") is None or abs(r["clamp_achieved"] - r["clamp_target"]) > tol:
        return False, "clamp not held"
    if not pt.get("hole_from_homo") or (pt.get("S2_cation") or 0) > S2_MAX:
        return False, "cation state check failed"
    return True, "ok"


def top_descriptor_triazine():
    """Stage-25 triazine top-coordinate demonstration (existing; comparator only, never D1 validation)."""
    f = C.ROOT / "stage25/run/demo/triazine124_p_full/demo.json"
    if not f.exists():
        return None
    pt = C.rj(f)["constrained_point"]
    return {"delta_fminus": pt["delta"]["fminus"], "dE_kcal": pt["dE_kcal"], "source": str(f.relative_to(C.ROOT))}


def analyse(pred, specs, run_dir, top_tz=None):
    top_tz = top_tz if top_tz is not None else top_descriptor_triazine()
    res = {"E1_H_MAP": {}, "E2_H_SEL": {}, "E3_MECH": {}, "E4": {}, "unit_checks": {}}
    by_uid = {s["uid"]: s for s in specs}
    # ---------------- E1
    rows, n_pass = [], 0
    for s in specs:
        if s["arm"] != "descriptor":
            continue
        r = unit(run_dir, s["uid"])
        ok, why = da_ok(r, s)
        h = next(c for c in pred["parents"][s["parent"]]["harmonic"]["coords"] if c["label"] == s["label"])
        row = {"uid": s["uid"], "parent": s["parent"], "label": s["label"], "role": s["role"], "sign": s["sign"], "determinate": ok, "check": why,
               "pred_delta_fminus": s["sign"] * C.FMINUS_TARGET, "pred_strain_kcal": h["harmonic_strain_kcal"], "pred_rms_A": h["pred_cart_rms_A"],
               "pred_d_ip_eV": s["sign"] * h["pred_d_ip_eV"]}
        if ok:
            pt = r["point"]
            dfm, de = pt["delta"]["fminus"], pt["dE_kcal"]
            rms = (r.get("structure_vs_R0") or {}).get("rms_displacement_A")
            row.update({"obs_delta_fminus": dfm, "obs_strain_kcal": de, "obs_rms_A": rms, "obs_d_ip_eV": pt["delta"].get("ip"),
                        "target_ok": abs(dfm - row["pred_delta_fminus"]) <= C.FMINUS_BAND,
                        "strain_ratio": de / h["harmonic_strain_kcal"],
                        "displacement_ratio": (rms / h["pred_cart_rms_A"]) if rms else None})
            row["strain_ok"] = C.STRAIN_RATIO_WINDOW[0] <= row["strain_ratio"] <= C.STRAIN_RATIO_WINDOW[1]
            row["displacement_ok"] = row["displacement_ratio"] is not None and abs(row["displacement_ratio"] - 1) <= DISPLACEMENT_TOL
            row["ip_ok_secondary"] = abs(row["obs_d_ip_eV"] - row["pred_d_ip_eV"]) <= max(0.008, 0.25 * abs(row["pred_d_ip_eV"]))
            row["pass"] = bool(row["target_ok"] and row["strain_ok"] and row["displacement_ok"])
        else:
            row["pass"] = False
        n_pass += row["pass"]
        rows.append(row)
    n = len(rows)
    res["E1_H_MAP"] = {"rows": rows, "n": n, "n_pass": n_pass,
                       "verdict": "H_MAP_SUPPORTED" if n_pass >= H_MAP_PASS_MIN else "H_MAP_PARTIAL" if n_pass >= H_MAP_PARTIAL_MIN else "H_MAP_NOT_SUPPORTED",
                       "reading": "standard harmonic compliance response (algebraically identical to the ISR actuator prediction)"}
    # ---------------- functional ladders
    lad = {}
    for name, P in pred["parents"].items():
        par = C.PARENTS[name]
        for c in P["harmonic"]["coords"]:
            if not c["new_qm"]:
                tl = P["top_ladder_measured"]
                lad[(name, c["label"])] = {"determinate": True, "source": "existing (calibration only)",
                                           "L_E": {"plus": tl["L_E"]["ddelta_plus"], "minus": tl["L_E"]["ddelta_minus"]},
                                           "L_M": {"plus": tl["L_M"]["ddelta_plus"], "minus": tl["L_M"]["ddelta_minus"]}}
                continue
            ds, ok_all, why_all = {"L_E": {}, "L_M": {}}, True, []
            for g in ("minus", "zero", "plus"):
                E = {}
                for slab in (par["target_label"], par["other_label"]):
                    uid = [u for u, s in by_uid.items() if s["arm"] == "functional" and s["parent"] == name and s["label"] == c["label"]
                           and s["site_label"] == slab and s["ladder_point"] == g][0]
                    r = unit(run_dir, uid)
                    ok, why = fa_ok(r, by_uid[uid])
                    res["unit_checks"][uid] = why
                    if not ok:
                        ok_all = False; why_all.append(f"{uid}: {why}")
                        continue
                    E[slab] = (r["L_E"]["E_Eh"] * C.HARTREE_KJ, r["L_M"]["E_Eh"] * C.HARTREE_KJ)
                if len(E) == 2:
                    for i, lvl in ((0, "L_E"), (1, "L_M")):
                        ds[lvl][g] = E[par["target_label"]][i] - E[par["other_label"]][i]
            entry = {"determinate": ok_all, "failures": why_all, "source": "D1"}
            if ok_all:
                for lvl in ("L_E", "L_M"):
                    entry[lvl] = {"plus": ds[lvl]["plus"] - ds[lvl]["zero"], "minus": ds[lvl]["minus"] - ds[lvl]["zero"], "delta_s": ds[lvl]}
                lin = entry["L_E"]["plus"] / (-entry["L_E"]["minus"]) if abs(entry["L_E"]["minus"]) > 1e-9 else None
                entry["linearity_plus_over_minus"] = lin
                entry["linearity_ok"] = lin is not None and LINEARITY[0] <= lin <= LINEARITY[1]
            lad[(name, c["label"])] = entry
    # ---------------- E2 efficiency
    for name, P in pred["parents"].items():
        rows = []
        for c in P["harmonic"]["coords"]:
            L = lad[(name, c["label"])]
            if c["role"].startswith("ISR_TOP") and name == "triazine124":
                eq = top_tz["dE_kcal"] if top_tz else None
                esrc = "stage25 demo (existing)"
            else:
                da = next((x for x in res["E1_H_MAP"]["rows"] if x["parent"] == name and x["label"] == c["label"] and x["sign"] == 1), None)
                eq = da.get("obs_strain_kcal") if da and da["determinate"] else None
                esrc = "D1 descriptor arm"
            eta = abs(L["L_E"]["plus"]) / eq if (L.get("determinate") and eq) else None
            rows.append({"label": c["label"], "role": c["role"], "ddelta_plus_LE": L.get("L_E", {}).get("plus"), "E_QM_kcal": eq, "E_source": esrc,
                         "eta_obs": eta, "eta_pred_DESC": P["functional_models"]["L_E"][[x["label"] for x in P["functional_models"]["L_E"]].index(c["label"])]["efficiency_DESC_kJ_per_kcal"],
                         "eta_pred_LPA": P["functional_models"]["L_E"][[x["label"] for x in P["functional_models"]["L_E"]].index(c["label"])]["efficiency_LPA_kJ_per_kcal"]})
        top = next(x for x in rows if x["role"].startswith("ISR_TOP"))
        others = [x for x in rows if x is not top and x["eta_obs"] is not None]
        if top["eta_obs"] is None or not others:
            v = "H_SEL_INDETERMINATE"
        elif any(x["eta_obs"] > (1 + EFF_TIE) * top["eta_obs"] for x in others):
            v = "H_SEL_FAIL"
        elif all(x["eta_obs"] < top["eta_obs"] for x in others):
            v = "H_SEL_SUPPORTED"
        else:
            v = "H_SEL_SUPPORTED_WITH_TIE"
        res["E2_H_SEL"][name] = {"rows": rows, "verdict": v, "n_compared": len(others),
                                 "reading": "predicted by standard response theory under both mechanisms; a FAIL falsifies retention-based selection"}
    # ---------------- E3 mechanism
    coords_rows = []
    for name, P in pred["parents"].items():
        top = next(c for c in P["harmonic"]["coords"] if c["role"].startswith("ISR_TOP"))
        Ltop = lad[(name, top["label"])]
        if name == "triazine124":
            a_top = (top_tz["delta_fminus"] / C.FMINUS_TARGET) if top_tz else 1.0
        else:
            da = next((x for x in res["E1_H_MAP"]["rows"] if x["parent"] == name and x["label"] == top["label"] and x["sign"] == 1), None)
            a_top = da["obs_delta_fminus"] / C.FMINUS_TARGET if da and da["determinate"] else 1.0
        for c in P["harmonic"]["coords"]:
            if not c["new_qm"]:
                continue
            L = lad[(name, c["label"])]
            disc = c["label"] in pred["discriminating_frozen"][name]
            row = {"parent": name, "label": c["label"], "role": c["role"], "discriminating": disc, "LPA_pred": c["Lambda_deg"] / top["Lambda_deg"]}
            da = next((x for x in res["E1_H_MAP"]["rows"] if x["parent"] == name and x["label"] == c["label"] and x["sign"] == 1), None)
            a_k = da["obs_delta_fminus"] / C.FMINUS_TARGET if da and da["determinate"] else 1.0
            row["DESC_pred"] = a_k / a_top
            row["DESC_pred_source"] = "measured descriptor attainment ratio" if (da and da["determinate"]) else "1.0 (descriptor unit indeterminate)"
            if not L.get("determinate"):
                row.update({"class": "INDETERMINATE", "reason": L.get("failures")})
            else:
                R = L["L_E"]["plus"] / Ltop["L_E"]["plus"]
                Rm = L["L_M"]["plus"] / Ltop["L_M"]["plus"]
                row.update({"R_LE": R, "R_LM": Rm, "R_minus_branch_LE": L["L_E"]["minus"] / Ltop["L_E"]["minus"]})
                if abs(R - Rm) > METHOD_RATIO_TOL:
                    row.update({"class": "INDETERMINATE", "reason": "method disagreement"})
                else:
                    d_ok = abs(R - row["DESC_pred"]) <= RATIO_TOL * abs(row["DESC_pred"])
                    l_ok = abs(R - row["LPA_pred"]) <= RATIO_TOL * abs(row["LPA_pred"])
                    row["class"] = "BOTH" if d_ok and l_ok else "DESC" if d_ok else "LPA" if l_ok else "NEITHER"
                    sep = row["LPA_pred"] - row["DESC_pred"]
                    row["t"] = (R - row["DESC_pred"]) / sep if abs(sep) >= 0.10 else None
            coords_rows.append(row)
    disc = [r for r in coords_rows if r["discriminating"] and r["class"] != "INDETERMINATE"]
    classes = {r["class"] for r in disc}
    ts = [r.get("t") for r in disc]
    if len(disc) < 2:
        mv = "INCONCLUSIVE"
    elif classes == {"DESC"}:
        mv = "DESCRIPTOR_MEDIATION_FAVOURED"
    elif classes == {"LPA"}:
        mv = "LOCAL_ANGLE_FAVOURED"
    elif all(t is not None and 0.25 <= t <= 0.75 for t in ts) or {"DESC", "LPA"} <= classes:
        mv = "COMBINED"
    elif classes == {"NEITHER"} and all(t is not None and (t < -0.25 or t > 1.25) for t in ts):
        mv = "NEITHER_MODEL"
    else:
        mv = "MIXED_INCONCLUSIVE"
    nd = [r for r in coords_rows if not r["discriminating"] and r["class"] != "INDETERMINATE"]
    res["E3_MECH"] = {"rows": coords_rows, "verdict": mv, "n_discriminating_determinate": len(disc),
                      "non_discriminating_both_consistent": sum(r["class"] == "BOTH" for r in nd), "n_non_discriminating_determinate": len(nd),
                      "both_supported_simultaneously": bool(nd) and all(r["class"] == "BOTH" for r in nd) and mv in ("COMBINED", "INCONCLUSIVE")}
    # ---------------- E4 secondary
    e4 = []
    for name, P in pred["parents"].items():
        for row in P["functional_models"]["L_E"]:
            L = lad[(name, row["label"])]
            if not L.get("determinate") or L.get("source") != "D1":
                continue
            obs = L["L_E"]["plus"]
            e4.append({"parent": name, "label": row["label"], "obs_plus": obs, "obs_plus_LM": L["L_M"]["plus"], "DESC": row["H_DESC"]["plus"], "LPA": row["H_LPA"]["plus"],
                       "agree_DESC_25pct": abs(obs - row["H_DESC"]["plus"]) <= C.band(row["H_DESC"]["plus"]),
                       "agree_LPA_25pct": abs(obs - row["H_LPA"]["plus"]) <= C.band(row["H_LPA"]["plus"]),
                       "linearity": L.get("linearity_plus_over_minus"), "linearity_ok": L.get("linearity_ok"), "method_spread": abs(obs - L["L_M"]["plus"])})
    res["E4"] = {"rows": e4}
    res["ladders"] = {f"{k[0]}|{k[1]}": v for k, v in lad.items()}
    return res


def main():
    pred = C.rj(C.RUN / "PREDICTIONS_D1.json")
    specs = C.rj(C.RUN / "SPECS_D1.json")["specs"]
    out = analyse(pred, specs, C.RUN)
    C.wj(C.RUN / "D1_RESULTS.json", {"written": __import__("time").strftime("%Y-%m-%dT%H:%M:%S"), **out})
    print(out["E1_H_MAP"]["verdict"], {k: v["verdict"] for k, v in out["E2_H_SEL"].items()}, out["E3_MECH"]["verdict"])


if __name__ == "__main__":
    main()
