"""Stage 25 Task 3 (zero QM): BASELINE_COMPARISON.csv from Stage-23/24/25 records and ledgers. Six coupled challenges, one ISR-failure and one
ISR-success case per application; identical targets, start (R0), property definitions, validator and admissibility for both methods.
Cost convention (allocated core-h, wall x threads): setup = new QM before the first target; per-target optimisation = QM to produce the candidate
(0 for ISR); certification = the identical validator run for either method. Historical (pre-Stage-23) A stencils are reused and not costed."""
import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R23, R24, R25 = ROOT / "stage23/run", ROOT / "stage24/run", ROOT / "stage25/run"
KC = 627.5095
CASES = [("A", "ethyl", "coupled_p"), ("A", "cyano_methyl_aminyl", "coupled_m"), ("B", "acrylonitrile", "coupled_p"), ("B", "butadiene", "coupled_p"),
         ("C", "imidazole", "coupled_p"), ("C", "triazine124", "coupled_p")]
CTRL = {"A": ("omega", "eta"), "B": ("gap", "ip"), "C": ("fminus", "ip")}


def led(path):
    return [json.loads(l) for l in path.read_text().splitlines() if l.strip()]


def main():
    s23 = json.loads((R23 / "STAGE23_RESULTS.json").read_text())["costs"]["per_molecule"]
    L23, L24, L25 = led(R23 / "ledger.jsonl"), led(R24 / "ledger.jsonl"), led(R25 / "ledger.jsonl")
    rows = []
    for app, name, ch in CASES:
        tag = f"{name}_{ch}"
        c, k = CTRL[app]
        pm = s23[name]
        setup_isr = pm["setup_alloc_core_h"]
        st = pm.get("stencil") or {}
        setup_cco = setup_isr - (st.get("alloc_core_h", 0) - pm.get("cco_equivalent_setup_alloc_core_h", 0)) if st else setup_isr   # no Hessian columns
        n_setup = sum(max(r["n_scf"], 0) for r in L23 if r["kind"] == "setup" and (r["unit"].endswith(f"_{name}") or f"_{name}_" in r["unit"]))
        # ---------------- ISR (Stage-23 record; Stage-24 reduced ISR-2 where it applies)
        rec = json.loads((R23 / "challenges" / tag / "challenge.json").read_text())
        qm = [a for a in rec["attempts"] if a.get("QM")]
        acc = next((a for a in qm if a["outcome"] == "CERTIFIED"), None)
        cert_units = [r for r in L23 if r["kind"] == "challenge" and tag in r["unit"]]
        isr = {"method": "ISR (Stage 23)", "route": ";".join(f"{a['route']}:{a['outcome']}" for a in rec["attempts"]), "full_certified": bool(acc and acc["fraction"] >= 1.0),
               "controlled_error": (acc or (qm[0] if qm else {})).get("closure_error", {}).get(c), "constraint_drift": (acc or (qm[0] if qm else {})).get("closure_error", {}).get(k),
               "dE_QM_kcal": (acc or (qm[0] if qm else {})).get("dE_QM_Eh", float("nan")) * KC, "failed_or_rejected": len([a for a in rec["attempts"] if a["outcome"] != "CERTIFIED"]),
               "qm_evals_setup": n_setup, "qm_evals_candidate": 0, "qm_evals_certification": sum(a.get("n_scf", 0) for a in qm),
               "setup_alloc": setup_isr, "curvature_extra_alloc": 0.0, "per_target_optimisation_alloc": 0.0, "certification_alloc": sum(r["alloc_core_h"] for r in cert_units)}
        rows_this = [isr]
        if name == "imidazole":
            r24 = json.loads((R24 / "challenges" / tag / "R2_both" / "s23_result.json").read_text())
            curv = next(r for r in L24 if r["unit"] == "curvature_imidazole")
            cert24 = next(r for r in L24 if r["unit"].endswith(f"{tag}_R2_both"))
            rows_this.append({"method": "reduced ISR-2 (Stage 24, after ISR-1 rejection)", "route": "R2_both", "full_certified": r24["accepted"],
                              "controlled_error": r24["closure_error"][c], "constraint_drift": r24["closure_error"][k], "dE_QM_kcal": r24["dE_QM_Eh"] * KC,
                              "failed_or_rejected": 0, "qm_evals_setup": n_setup + curv["n_scf"], "qm_evals_candidate": 0, "qm_evals_certification": r24["n_scf"],
                              "setup_alloc": setup_isr, "curvature_extra_alloc": curv["alloc_core_h"], "per_target_optimisation_alloc": 0.0,
                              "certification_alloc": cert24["alloc_core_h"] + isr["certification_alloc"]})
        if name == "acrylonitrile":
            rows_this.append({"method": "reduced ISR-2 (Stage 24)", "route": "not executed (constraint |cos| 0.971 > 0.90)", "full_certified": False,
                              "curvature_extra_alloc": next(r for r in L24 if r["unit"] == "curvature_acrylonitrile")["alloc_core_h"], "setup_alloc": setup_isr})
        # ---------------- CCO (Stage 23 or Stage 25 record)
        cf = R25 / "cco" / tag / "cco.json"
        src = "Stage 25" if cf.exists() else "Stage 23"
        cf = cf if cf.exists() else R23 / "cco" / tag / "cco.json"
        cr = json.loads(cf.read_text())
        Lsrc = L25 if src == "Stage 25" else L23
        opt = next(r for r in Lsrc if r["unit"] == f"cco_{tag}")
        cert = cr.get("certification")
        cert_alloc = sum(r["alloc_core_h"] for r in Lsrc if r["kind"] == "cco_certify" and tag in r["unit"])
        if name == "imidazole":                                          # Stage-23 converged geometry, certified in Stage 25
            cert = json.loads((R25 / "cco_certify" / tag / "s23_result.json").read_text())
            cert_alloc = sum(r["alloc_core_h"] for r in L25 if r["kind"] == "cco_certify" and "imidazole" in r["unit"])
            src = "Stage 23 optimisation + Stage 25 certification"
        rows_this.append({"method": f"CCO ({src})", "route": cr["outcome"] if name != "imidazole" else "CCO_CERTIFIED (Stage-25 certification)",
                          "full_certified": bool(cert and cert["accepted"]), "controlled_error": (cert or {}).get("closure_error", {}).get(c),
                          "constraint_drift": (cert or {}).get("closure_error", {}).get(k),
                          "dE_QM_kcal": (cert["dE_QM_Eh"] * KC) if cert else (cr["history"][-1]["E_Eh"] - cr["history"][0]["E_Eh"]) * KC,
                          "failed_or_rejected": 0 if cert and cert["accepted"] else 1, "qm_evals_setup": n_setup - (st.get("n_points", 0) if False else 0),
                          "qm_evals_candidate": cr["n_scf_optimisation"], "qm_evals_certification": (cert or {}).get("n_scf", 0),
                          "setup_alloc": setup_cco, "curvature_extra_alloc": 0.0, "per_target_optimisation_alloc": opt["alloc_core_h"], "certification_alloc": cert_alloc,
                          "iterations": cr["iterations"]})
        isr_extra = setup_isr - setup_cco
        cco_marg = rows_this[-1]["per_target_optimisation_alloc"]
        for r in rows_this:
            r.update({"application": app, "challenge_id": tag, "molecule": name})
            r["total_alloc_first_target"] = sum(r.get(x, 0) or 0 for x in ("setup_alloc", "curvature_extra_alloc", "per_target_optimisation_alloc", "certification_alloc"))
            r["isr_extra_setup_vs_cco"] = isr_extra + (r.get("curvature_extra_alloc") or 0) if r["method"].startswith(("ISR", "reduced")) else ""
            r["break_even_targets"] = ((isr_extra + (r.get("curvature_extra_alloc") or 0)) / cco_marg) if r["method"].startswith(("ISR", "reduced")) and cco_marg > 0 else ""
        rows += rows_this
    lim = {"ethyl": "curvature (omega strongly curved; ISR-2 inadmissible: non-perturbative/non-convex)", "cyano_methyl_aminyl": "none at this target (ISR-2 required, admissible)",
           "acrylonitrile": "conditioning (gap/IP near-collinear, |cos| 0.975) + curvature; CCO stationarity also not reached in Stage 23",
           "butadiene": "none (ISR-1 certified)", "imidazole": "curvature of held-fixed IP (resolved by reduced ISR-2)", "triazine124": "none (ISR-1 certified)"}
    for r in rows:
        r["limiting_factor_for_ISR"] = lim[r["molecule"]]
    keys = ["application", "challenge_id", "molecule", "method", "route", "full_certified", "controlled_error", "constraint_drift", "dE_QM_kcal", "failed_or_rejected",
            "iterations", "qm_evals_setup", "qm_evals_candidate", "qm_evals_certification", "setup_alloc", "curvature_extra_alloc", "per_target_optimisation_alloc",
            "certification_alloc", "total_alloc_first_target", "isr_extra_setup_vs_cco", "break_even_targets", "limiting_factor_for_ISR"]
    with (ROOT / "stage25/BASELINE_COMPARISON.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    for r in rows:
        print(f"{r['challenge_id']:28s} {r['method'][:34]:34s} cert={str(r['full_certified']):5s} err={r.get('controlled_error')} drift={r.get('constraint_drift')} "
              f"dE={r.get('dE_QM_kcal', float('nan')):.3f} setup={r['setup_alloc']:.3f} curv={r.get('curvature_extra_alloc') or 0:.3f} "
              f"opt={r.get('per_target_optimisation_alloc') or 0:.3f} cert={r.get('certification_alloc') or 0:.3f} be={r['break_even_targets']}")


if __name__ == "__main__":
    main()
