"""Apply the UNMODIFIED frozen Stage-13 pole/locality guard to the 16 archived Stage-17 paths (zero QM).

Refuses to run unless POLE_RULE_PREDECLARATION.md has the SHA-256 recorded at its creation.
Rule (Stage-13 protocol section 1): UNSAFE iff pole_margin < 0.10 or condition_number > 1000 or ||q2||/||q1|| > 1.50.
Outcome (Stage-13 protocol section 5): PASS |closure| <= 0.002 eV with valid geometry, converged SCF, no path event;
PARTIAL 0.002 < |closure| <= 0.010; FAIL otherwise. Writes results/pole_rule_stage17.json, source_data/fig3_pole_rule.csv.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

PREDECL_SHA = "aebc5f5df0040eae46befa0b74f3a569a1237c4840443c30e813f94ebb3d003a"
THR = {"pole_margin_lt": 0.10, "condition_number_gt": 1000.0, "q_ratio_gt": 1.50}
POLE_PATHS = {("cyanomethyl", 0.05), ("ethyl", 0.05), ("methyloxidanyl", 0.05), ("cyano_methyl_aminyl", 0.05)}


def guard(m, c, d):
    fired = [n for n, f in (("pole_margin<0.10", m < THR["pole_margin_lt"]), ("condition_number>1000", c > THR["condition_number_gt"]),
                            ("q2/q1>1.50", d > THR["q_ratio_gt"])) if f]
    return ("POLE_LOCALITY_UNSAFE" if fired else "SAFE"), fired


def outcome(ep):
    e = ep["endpoint"]
    event = ep["gate1_summary"]["path_gate"] != "PASS"
    cl = abs(e["closure_error_eV"])
    ok = e["geometry_valid"] and e["SCF_converged"] and not event
    if ok and cl <= 0.002:
        return "PASS", event
    if ok and cl <= 0.010:
        return "PARTIAL", event
    return "FAIL", event


def main():
    p = C.DEMO / "POLE_RULE_PREDECLARATION.md"
    if C.sha(p) != PREDECL_SHA:
        raise SystemExit("predeclaration changed or missing; refusing to run")
    C.src(C.rel(p))
    C.src("stage13/STAGE13_PREDECLARED_PROTOCOL.md")
    C.src("scripts/stage12_common.py")
    table = C.csv_rows("stage17/G5/path_table.csv")
    rows, recs = [], []
    for row in table:
        rad, tgt = row["radical"], float(row["target_eV"])
        tag = f"{'p' if tgt > 0 else 'm'}005"
        cands = C.jload(f"stage17/run/radicals/{rad}/candidates.json")
        cand = next((c for c in cands if c["variant"] == "full" and abs(c["target_eV"] - tgt) < 1e-9), None)
        rec = {"radical": rad, "target_eV": tgt, "final_certification_stage17": row["final_certification"],
               "isr2_closure_meV_table": row["ISR2_closure_meV"], "stage17_pole_attributed": (rad, tgt) in POLE_PATHS}
        if cand is None or cand["ISR2_route"] != "CANDIDATE":
            rec.update({"guard": "NO_QUADRATIC_ROOT", "fired": [], "outcome": "NO_QUADRATIC_ROOT", "cell": "NOT_CLASSIFIABLE (no quadratic root; routed to fallback by the frozen rule)"})
            recs.append(rec)
            continue
        pm = cand["pole_metrics"]
        m, c, d = pm["pole_margin"], pm["condition_number"], pm["q_norm_ratio_q2_over_q1"]
        lab, fired = guard(m, c, d)
        # independent recomputation from archived K, b (Stage-16 tier1 provenance) and W(0.003)
        t1 = C.jload(f"stage16/radicals/{rad}/tier1.json")
        base = t1["provenance"]["source_base"]
        base = base if not base.startswith("/") else C.rel(base)
        K = C.npload(f"{base}/stage1/K_modes.npy")
        b = C.npload(f"{base}/stage1/b_omega_modes.npy")
        W = C.npload(f"stage17/run/radicals/{rad}/W_omega_modes_0.003.npy")
        q2 = np.asarray(cand["Q_modes"]); lam = cand["lambda"]
        Lam, _ = C.generalized_spectrum(K, W)
        q1 = tgt / C.EV / float(np.sum(b * b / K)) * b / K
        sv = np.linalg.svd(np.diag(K) - lam * W, compute_uv=False)
        m2, c2, d2 = float(np.min(np.abs(1 - lam * Lam))), float(sv[0] / sv[-1]), float(np.linalg.norm(q2) / np.linalg.norm(q1))
        lab2, fired2 = guard(m2, c2, d2)
        constraint = float((b @ q2 + 0.5 * q2 @ W @ q2) * C.EV - tgt)
        ep = C.jload(f"stage17/run/radicals/{rad}/endpoints/full_{tag}.json")
        oc, event = outcome(ep)
        e = ep["endpoint"]
        cell = {("POLE_LOCALITY_UNSAFE", True): "TP (true unsafe)", ("POLE_LOCALITY_UNSAFE", False): "FP (conservative flag)",
                ("SAFE", True): "FN (false safe)", ("SAFE", False): "TN (true safe)"}[(lab, oc != "PASS")]
        if lab != lab2:
            cell = "INCONCLUSIVE (record and recomputed labels differ)"
        rec.update({"pole_margin": m, "condition_number": c, "q_ratio": d, "guard": lab, "fired": fired,
                    "recomputed": {"pole_margin": m2, "condition_number": c2, "q_ratio": d2, "guard": lab2, "fired": fired2,
                                   "max_rel_diff": max(abs(m2 - m) / max(abs(m), 1e-12), abs(c2 - c) / c, abs(d2 - d) / d), "constraint_residual_eV": constraint},
                    "poles_between_zero_and_lambda": pm["poles_between_zero_and_lambda"], "lambda": lam, "nearest_pole_lambda": pm["nearest_pole_lambda"],
                    "closure_eV": e["closure_error_eV"], "geometry_valid": e["geometry_valid"], "SCF_converged": e["SCF_converged"], "path_event": event,
                    "gate1": ep["gate1_summary"]["path_gate"], "gate2": ep["gate2"]["gate2"], "gate2_reasons": ep["gate2"]["gate2_reasons"],
                    "certified_stage17": ep["certification"]["certified"], "outcome": oc, "cell": cell,
                    "event_layer_covered": bool(event and lab == "SAFE" and oc != "PASS")})
        if lab == "SAFE" and oc != "PASS":
            # frozen Stage-13 protocol section 6 sub-label (not part of POLE_RULE_PREDECLARATION.md; reported as an additional frozen label)
            if event:
                rec["stage13_s6_label"] = "EVENT_LAYER_COVERED"
            else:
                rec["stage13_s6_label"] = "UNCOVERED_" + ("POLE_TYPE" if (m < 0.2191 or c > 590 or d > 1.14) else "OTHER_MECHANISM")
        recs.append(rec)
    cls = [r for r in recs if r["outcome"] != "NO_QUADRATIC_ROOT"]
    cnt = {k: sum(r["cell"].startswith(k) for r in cls) for k in ("TP", "FN", "FP", "TN", "INCONCLUSIVE")}
    sens = cnt["TP"] / (cnt["TP"] + cnt["FN"]) if cnt["TP"] + cnt["FN"] else None
    spec = cnt["TN"] / (cnt["TN"] + cnt["FP"]) if cnt["TN"] + cnt["FP"] else None
    # secondary S1: Stage-17 certification of the full ISR-2 endpoint as outcome
    s1 = {"TP": 0, "FN": 0, "FP": 0, "TN": 0}
    for r in cls:
        fail = not r["certified_stage17"]
        s1[{("POLE_LOCALITY_UNSAFE", True): "TP", ("POLE_LOCALITY_UNSAFE", False): "FP", ("SAFE", True): "FN", ("SAFE", False): "TN"}[(r["guard"], fail)]] += 1
    s2 = [{k: r.get(k) for k in ("radical", "target_eV", "guard", "fired", "pole_margin", "condition_number", "q_ratio", "poles_between_zero_and_lambda", "outcome", "closure_eV")}
          for r in recs if r["stage17_pole_attributed"]]
    res = {"predeclaration_sha256": PREDECL_SHA, "thresholds": THR, "paths": recs, "counts_primary": cnt, "n_classifiable": len(cls),
           "n_not_classifiable": len(recs) - len(cls), "sensitivity": sens, "specificity": spec, "counts_secondary_S1_certification": s1,
           "secondary_S2_pole_attributed": s2, "max_record_vs_recomputed_rel_diff": max(r["recomputed"]["max_rel_diff"] for r in cls)}
    res["false_safe_stage13_s6_labels"] = {f"{r['radical']} {r['target_eV']:+.2f}": r["stage13_s6_label"] for r in recs if "stage13_s6_label" in r}
    res["inputs_sha256"] = C.inputs_read()
    C.wjson(C.RESULTS / "pole_rule_stage17.json", res)
    C.wcsv(C.SRC / "fig3_pole_rule.csv",
           ["radical", "target_eV", "pole_margin", "condition_number", "q2_over_q1", "poles_between_zero_and_lambda", "guard", "criteria_fired", "closure_meV", "outcome",
            "path_event", "cell", "stage17_pole_attributed", "stage17_final"],
           [[r["radical"], r["target_eV"], r.get("pole_margin", ""), r.get("condition_number", ""), r.get("q_ratio", ""), r.get("poles_between_zero_and_lambda", ""),
             r["guard"], ";".join(r["fired"]), 1000 * r["closure_eV"] if "closure_eV" in r else "", r["outcome"], r.get("path_event", ""), r["cell"],
             r["stage17_pole_attributed"], r["final_certification_stage17"]] for r in recs])
    print("false-safe labels", res["false_safe_stage13_s6_labels"])
    for r in recs:
        if r["outcome"] != "NO_QUADRATIC_ROOT":
            print(f"  {r['radical']:22s} {r['target_eV']:+.2f} m={r['pole_margin']:.3g} c={r['condition_number']:.3g} d={r['q_ratio']:.3f} closure={1000*r['closure_eV']:+.3f} meV event={r['path_event']} geom={r['geometry_valid']} gate2={r['gate2']} {r['gate2_reasons']} cert={r['certified_stage17']}")
    print("counts", cnt, "sens", sens, "spec", spec, "S1", s1, "max rel diff", res["max_record_vs_recomputed_rel_diff"])
    for r in recs:
        print(f"{r['radical']:24s} {r['target_eV']:+.2f} {r['guard']:22s} {','.join(r['fired']):40s} {r['outcome']:8s} {r['cell']}")


if __name__ == "__main__":
    main()
