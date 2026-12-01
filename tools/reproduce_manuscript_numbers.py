"""Recompute the manuscript's reported numbers from released inputs (Level 2; no quantum chemistry).

Each check compares a recomputed value with the value printed in the manuscript/SI at the printed
precision (|computed - printed| <= half a unit in the last printed digit, unless stated). The kind of
each check is recorded:

* RECOMPUTED  - derived by the released ``isr`` package from archived derivative arrays / raw records;
* RE-DERIVED  - a count or classification re-derived from archived per-case values with the predefined rule;
* ARCHIVED    - an archived QM/endpoint value read at full precision and rounded (no recomputation possible
                without QM).

Writes validation/NUMERICAL_REPRODUCTION.json and validation/NUMERICAL_REPRODUCTION_REPORT.md.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import isr  # noqa: E402
from isr import constraints as C  # noqa: E402
from isr import criteria, diagnostics, directional  # noqa: E402
from isr import modes as M  # noqa: E402
from isr import second_order as S  # noqa: E402
from isr.units import BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCAL_MOL  # noqa: E402

CHECKS = []


def rows(p):
    return list(csv.DictReader(open(ROOT / p)))


def check(section, claim, printed, computed, kind, digits=None, tol=None, source="", manuscript_printed=None, correction=None):
    if isinstance(printed, str):
        ok = str(computed) == printed
    else:
        if tol is None:
            tol = 0.5 * 10 ** (-digits) * (1 + 1e-9)
        ok = abs(computed - printed) <= tol
    CHECKS.append({"section": section, "claim": claim, "printed": printed, "computed": computed, "kind": kind,
                   "tolerance": tol, "pass": bool(ok), "source": source,
                   "manuscript_printed": printed if manuscript_printed is None else manuscript_printed, "correction": correction})


def triazine():
    d = np.load(ROOT / "benchmarks/molecular_response/data/triazine124/system.npz")
    K, J, N, r0, m = d["K"], d["J_fminus"], d["N"], d["r0"], d["masses"]
    s = isr.first_order_response(K, J, 0.010)
    src = "benchmarks/molecular_response/data/triazine124/system.npz"
    check("2.2", "harmonic cost of +/-0.010 e (kcal/mol)", 0.302, s.energy * HARTREE_TO_KCAL_MOL, "RECOMPUTED", 3, source=src)
    dx = (N @ s.displacement).reshape(-1, 3) * BOHR_TO_ANGSTROM
    check("2.2 / Fig. 2a", "largest atomic displacement (A)", 0.0187, float(np.linalg.norm(dx, axis=1).max()), "RECOMPUTED", 4, source=src)
    t = {float(r["target_e"]): r for r in rows("source_data/Figure2/fig1_targets.csv")}
    check("2.2", "QM change at +0.010 e target (e)", 0.010055, float(t[0.01]["qm_change_e"]), "ARCHIVED", 6, source="stage23 s23_result.json")
    check("2.2", "QM change at -0.010 e target (e)", -0.009843, float(t[-0.01]["qm_change_e"]), "ARCHIVED", 6, source="stage23 s23_result.json")
    check("Fig. 2c", "QM/harmonic energy ratio (+)", 0.99982, float(t[0.01]["energy_ratio"]), "ARCHIVED", 5)
    check("Fig. 2c", "QM/harmonic energy ratio (-)", 0.99947, float(t[-0.01]["energy_ratio"]), "ARCHIVED", 5)
    sh = isr.mode_compliance_shares(K, J)
    check("2.3", "six leading in-plane modes, share of compliance (%)", 90.0, 100 * float(np.sort(sh)[::-1][:6].sum()), "RECOMPUTED", 1, source=src)
    k3 = int(np.argmin(np.abs(d["freqs"] - 634.9)))
    check("2.3", "634.9 cm-1 mode share (%)", 28.7, 100 * float(sh[k3]), "RECOMPUTED", 1, source=src)
    _, reflect = M.plane_reflection(r0)
    par = C.symmetry_parity(N, M.mass_vector(m), reflect)
    check("2.3", "number of mirror-antisymmetric modes with vanishing coupling", 6, int((par < -0.99).sum()), "RECOMPUTED", tol=0)
    R0b = r0 / BOHR_TO_ANGSTROM
    u = N.T @ C.angle_gradient(R0b, 0, 1, 2)
    v = N.T @ C.angle_gradient(R0b, 5, 0, 1)
    check("2.3", "N1-N2-C3 angle opening (deg)", 2.04, float(np.degrees(u @ s.displacement)), "RECOMPUTED", 2, source=src)
    check("2.3", "C6-N1-N2 angle closing (deg)", -1.70, float(np.degrees(v @ s.displacement)), "RECOMPUTED", 2, source=src)
    r = C.coordinate_retention(K, J, u)
    check("2.3", "predicted retention of the angle clamp (%)", 79.6, 100 * r.retention, "RECOMPUTED", 1, source=src)
    c = r.clamp_for_full_target(0.010)
    check("2.3", "clamp angle for the full target (deg)", 2.561, float(np.degrees(c)), "RECOMPUTED", 3, source=src)
    check("2.3", "harmonic cost of the full-target clamp (kcal/mol)", 0.380, r.energy_at_clamp(c) * HARTREE_TO_KCAL_MOL, "RECOMPUTED", 3, source=src)
    check("Fig. 3e", "clamp at ISR value: harmonic cost (kcal/mol)", 0.2405, r.energy_at_clamp(r.coordinate_in_full_response(0.01)) * HARTREE_TO_KCAL_MOL, "RECOMPUTED", 4, source=src)
    qe = isr.first_order_response(N.T @ N, J, 0.010).displacement
    check("Fig. 3d", "unweighted / ISR harmonic energy ratio", 1.417, isr.deformation_energy(K, qe) / s.energy, "RECOMPUTED", 3, source=src)
    ip_lin = abs(float(d["J_ip"] @ s.displacement)) * 1000
    check("2.3", "first-order IP cross-response (meV)", 12.09, ip_lin, "RECOMPUTED", 2, source=src)
    p, mneg = float(t[0.01]["ip_change_meV"]), float(t[-0.01]["ip_change_meV"])
    check("2.3", "odd IP component, QM (meV)", 12.06, abs(p - mneg) / 2, "ARCHIVED", 2)
    check("2.3", "even IP component, QM (meV)", 6.80, abs(p + mneg) / 2, "ARCHIVED", 2)
    qm = [float(x["energy_kcal"]) for x in rows("source_data/Figure3/fig2_energy_ladder.csv") if x["route"].startswith("angle clamp, others relaxed (QM")]
    check("2.3", "QM constrained energies at +/-2.561 deg (kcal/mol, lower)", 0.375, min(qm), "ARCHIVED", 3)
    check("2.3", "QM constrained energies at +/-2.561 deg (kcal/mol, upper)", 0.385, max(qm), "ARCHIVED", 3)


def methylaminyl():
    D = ROOT / "benchmarks/nonlinear_response/data/methylaminyl"
    K, b, W = np.load(D / "K_modes.npy"), np.load(D / "b_omega_modes.npy"), np.load(D / "W_omega_modes.npy")
    a = {t: S.second_order_analysis(K, W, b, t / HARTREE_TO_EV) for t in (-0.05, 0.05)}
    lo, hi = a[0.05].principal_interval
    check("Fig. 4b", "nearest positive pole", 2.20, hi, "RECOMPUTED", 2)
    check("Fig. 4b", "nearest negative pole", -3.92, lo, "RECOMPUTED", 2)
    check("Fig. 4b", "first-order multiplier", 6.83, isr.first_order_response(K, b, 0.05 / HARTREE_TO_EV).multiplier, "RECOMPUTED", 2)
    for t, mg in ((-0.05, 0.0204), (0.05, 0.0070)):
        pr = a[t].production_root()
        check("Fig. 4b / S8", f"selected root pole margin ({t:+.2f} eV)", mg, pr.pole_margin, "RECOMPUTED", 4)
        check("S8", f"real roots enumerated ({t:+.2f} eV)", 6, len(a[t].roots), "RECOMPUTED", tol=0)
    check("S6", "ISR-1 harmonic energy (kcal/mol)", 3.937, isr.first_order_response(K, b, 0.05 / HARTREE_TO_EV).energy * HARTREE_TO_KCAL_MOL, "RECOMPUTED", 3)
    g = {float(r["target_eV"]): r for r in rows("source_data/Figure4/fig3_methylaminyl_guard.csv")}
    check("2.4", "ISR-1 closure, -0.05 eV (meV)", 0.35, abs(float(g[-0.05]["isr1_closure_meV"])), "ARCHIVED", 2)
    check("2.4", "ISR-1 closure, +0.05 eV (meV)", 1.84, abs(float(g[0.05]["isr1_closure_meV"])), "ARCHIVED", 2)
    check("2.4", "ISR-2 closure, -0.05 eV (meV)", 11.41, abs(float(g[-0.05]["isr2_closure_meV"])), "ARCHIVED", 2)
    check("2.4", "ISR-2 closure, +0.05 eV (meV)", 44.23, abs(float(g[0.05]["isr2_closure_meV"])), "ARCHIVED", 2)
    check("2.4", "constrained-QM / ISR-1 QM energy, -0.05 eV (%)", 42.5, 100 * float(g[-0.05]["benchmark_qm_kcal"]) / float(g[-0.05]["isr1_qm_kcal"]), "ARCHIVED", 1)
    check("2.4", "constrained-QM saving vs ISR-1 QM, +0.05 eV (%)", 10.2, 100 * (1 - float(g[0.05]["benchmark_qm_kcal"]) / float(g[0.05]["isr1_qm_kcal"])), "ARCHIVED", 1)
    pr_rows = rows("source_data/Figure4/fig3_pole_rule.csv")
    flags, failed, noroot = [], [], 0
    for r in pr_rows:
        try:
            v = diagnostics.pole_locality_rule(float(r["pole_margin"]), float(r["condition_number"]), float(r["q2_over_q1"]))
        except ValueError:
            noroot += 1
            continue
        flags.append(v.unsafe)
        failed.append(r["outcome"].lower() != "pass")
    cc = diagnostics.confusion_counts(flags, failed)
    check("2.4 / S9", "pole rule TP/FN/FP/TN", "6/3/1/5", f"{cc['TP']}/{cc['FN']}/{cc['FP']}/{cc['TN']}", "RE-DERIVED")
    check("2.4 / S9", "paths without a quadratic root", 1, noroot, "RE-DERIVED", tol=0)


def cohorts():
    rr = rows("benchmarks/molecular_response/data/stage28/figure_data/phaseB_challenges.csv")
    inv = {r["molecule"] for r in rr if r["final_class"] == "SETUP_INVALID"}
    val = [r for r in rr if r["molecule"] not in inv]
    check("2.2", "seeded cohort certified / total", "31/48", f"{sum(r['final_class'] == 'FULL' for r in rr)}/{len(rr)}", "RE-DERIVED")
    check("2.2", "certified / valid-state challenges", "31/36", f"{sum(r['final_class'] == 'FULL' for r in val)}/{len(val)}", "RE-DERIVED")
    check("2.2", "scalar certified (valid)", 18, sum(r["final_class"] == "FULL" for r in val if r["kind"] == "scalar"), "RE-DERIVED", tol=0)
    check("2.2", "paired certified (valid)", 13, sum(r["final_class"] == "FULL" for r in val if r["kind"] != "scalar"), "RE-DERIVED", tol=0)
    lo, hi = diagnostics.wilson_interval(31, 48)
    check("S5", "Wilson 95 % interval for 31/48 (%)", "50-77", f"{round(100 * lo)}-{round(100 * hi)}", "RECOMPUTED")
    by = {}
    for r in rows("benchmarks/molecular_response/data/audit/cco_denominator_detail.csv"):
        by.setdefault(r["challenge"], []).append(r)
    cco = sum(any(x["method"].startswith("CCO") and x["full_certified"] == "True" for x in v) for v in by.values())
    isr_ok = sum(any(x["method"].startswith(("ISR", "reduced")) and x["full_certified"] == "True" for x in v) for v in by.values())
    check("2.2 / S8", "constrained optimizer vs ISR successes (of 9)", "8/7", f"{cco}/{isr_ok}", "RE-DERIVED")
    f2 = [r for r in rows("source_data/ExtendedData03/FIGURE_2_SOURCE_DATA.csv") if r["figure"] == "F2a"]
    check("2.3 / ED3", "compliance vs gradient primary successes (of 4)", "4/2", f"{sum(int(r['ISR_success']) for r in f2)}/{sum(int(r['gradient_success']) for r in f2)}", "RE-DERIVED")
    cost = sum(float(r["allocated_core_h"]) for r in rows("source_data/ExtendedData05/FIGURE_5_SOURCE_DATA.csv") if r["figure"] == "F5a" and r["component"].startswith("Stage 32"))
    check("S14", "Stage-32 campaign allocated core-hours", 2.9534, cost, "ARCHIVED", 4)


def heterocycle():
    spec = importlib.util.spec_from_file_location("l21", ROOT / "benchmarks/heterocycle_energetics/l21_dependency_audit.py")
    mod = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(mod)
    a = mod.run_audit()
    p, d, f = a["parent_calibration"], a["development_increments"], a["frozen_forecasts"]
    check("2.5", "parent sensitivity s_B (kJ/mol/deg), from Stage-27 ladder", -5.303, p["s_B_recomputed_from_stage27_ladder"], "RECOMPUTED", 3)
    check("S9", "L21 - P5 angle increment (deg)", 1.0693, d["L21_minus_P5_increment_deg"], "RECOMPUTED", 4)
    check("S9", "L21 energetic excess (kJ/mol)", -3.596, d["L21_energetic_excess_common_mode_kJ"], "ARCHIVED", 3)
    check("S9", "T02 upper angle bound = L21 observed (deg)", 1.6908, d["L21_dtheta_par_P4_record"], "RECOMPUTED", 4)
    check("2.5", "frozen A_pred compound 1 = s_B x frozen angle (kJ/mol)", -16.49, f["T01"]["A_pred_recomputed_sB_x_frozen_dtheta"], "RECOMPUTED", 2)
    check("2.5", "frozen A_pred compound 3 (kJ/mol)", -9.76, f["T03"]["A_pred_recomputed_sB_x_frozen_dtheta"], "RECOMPUTED", 2)
    check("2.5", "frozen A_pred upper bound compound 2 (kJ/mol)", -8.97, f["T02"]["A_pred_upper_equals_sB_x_upper"], "RECOMPUTED", 2)
    check("S9", "T03 alternative gamma with L21 common mode", 0.433, f["T03"]["gamma_with_common_mode_recomputed"], "RECOMPUTED", 3)
    q = a["frozen_forecast_vs_qm"]
    check("S9", "frozen forecast error compound 1 (%)", 4.0, q["T01"]["point_relative_error_pct"], "RECOMPUTED", 1)
    check("S9", "frozen forecast error compound 3 (%)", 2.9, q["T03"]["point_relative_error_pct"], "RECOMPUTED", 1)
    check("S9", "compound 2 frozen interval contains QM", "True", str(q["T02"]["interval_contains_QM"]), "RECOMPUTED")
    dec = {(r["system"], r["functional"]): r for r in rows("source_data/Figure5/fig5_decomposition.csv")}
    for sys_, fn, g in (("T01", "B3LYP", 0.750), ("T01", "PBE0", 0.732), ("T02", "B3LYP", 0.565), ("T02", "PBE0", 0.533), ("T03", "B3LYP", 0.430), ("L21", "B3LYP", 0.540)):
        r = dec[(sys_, fn)]
        A, N = float(r["A"]), float(r["N"])
        check("2.5 / S12", f"geometric share gamma {sys_} {fn}", g, A / N, "RECOMPUTED", 3, source="fig5_decomposition.csv (A, N archived)")
    for sys_, A in (("T01", -17.18), ("T02", -7.59), ("T03", -10.05)):
        check("2.5", f"counterfactual QM A {sys_} (kJ/mol)", A, float(dec[(sys_, "B3LYP")]["A"]), "ARCHIVED", 2)
    sl = {r["system"]: r for r in rows("source_data/Figure5/fig5_slope_transfer.csv")}
    for s_, e in (("T01", 3.1), ("T02", 4.6), ("T03", 2.6)):
        pa, qa = float(sl[s_]["A_pred_kJmol"]), float(sl[s_]["A_B3LYP_kJmol"])
        check("Fig. 5a", f"conditional transfer error {s_} (%)", e, 100 * abs(pa - qa) / abs(qa), "RECOMPUTED", 1)
    land = rows("source_data/Figure5/fig5_tier2_landscape.csv")
    tri = [r for r in land if r["family"] == "1,2,4-triazine"]
    pyr = [r for r in land if r["family"] == "pyrimidine" and r["id"] != "Q07"]
    check("2.5", "triazines reaching tau", "5/6", f"{sum(float(r['N_kJmol']) <= float(r['tau_kJmol']) for r in tri)}/{len(tri)}", "RE-DERIVED")
    check("2.5", "pyrimidines reaching target", "0/6", f"{sum(float(r['N_kJmol']) <= float(r['tau_kJmol']) for r in pyr)}/{len(pyr)}", "RE-DERIVED")
    g = json.loads((ROOT / "benchmarks/heterocycle_energetics/archive_records/stage27/run/STAGE27_RESULTS.json").read_text())["gate_A"]["calc_kJmol"]
    check("S27", "calc. PA difference cpp - thq (kJ/mol)", -9.53, g["cpp"]["PA298"] - g["thq"]["PA298"], "ARCHIVED", 2)
    check("S27", "calc. GB difference cpp - lut (kJ/mol)", -1.78, g["cpp"]["GB298"] - g["lut"]["GB298"], "ARCHIVED", 2)


def ksi():
    Dk = ROOT / "benchmarks/ksi_electrostatics/collective_isr"
    H, gF = np.load(Dk / "inputs/mobile_hessian.npy"), np.load(Dk / "inputs/field_gradient.npy")
    x, G0 = np.load(Dk / "inputs/reference.npy"), np.load(Dk / "inputs/reference_gradient.npy")
    mob = json.loads((Dk / "inputs/boundaries.json").read_text())["mobile_atoms_zero_based"]
    model = json.loads((Dk / "inputs/model.json").read_text())
    probe = [3 * j + c for j, a in enumerate(mob) if model["mapping"][a]["fragment"] == "probe" for c in range(3)]
    bond = np.array([C.distance_gradient(x, i, j, mob) for i, j in [(47, 53), (6, 12), (19, 25), (32, 38), (42, 46)]])
    sol = {n: C.constrained_response(H, gF, c) for n, c in (("unrestricted", None), ("probe", C.fixed_coordinate_rows(probe, 147)), ("bond", bond))}
    for n, v in (("unrestricted", 13240), ("probe", 6974), ("bond", 4930)):
        check("S19", f"KSI compliance {n} ((MV/cm)^2/Eh)", v, sol[n].compliance, "RECOMPUTED", 0)
    E = {(n, t): isr.energy_with_reference_gradient(H, sol[n].displacement(t), G0[mob].ravel()) * HARTREE_TO_KCAL_MOL for n in sol for t in (-5, 5)}
    check("Abstract / 2.6", "probe-fixation penalty, harmonic", 1.90, (E[("probe", -5)] + E[("probe", 5)]) / (E[("unrestricted", -5)] + E[("unrestricted", 5)]), "RECOMPUTED", 2)
    tv = {r["label"]: r for r in rows("benchmarks/ksi_electrostatics/collective_isr/endpoints/tables/tv_final_summary.csv")}
    dft = lambda lab: float(tv[lab]["actual_energy_kcal_mol"])  # noqa: E731
    check("Abstract / 2.6", "probe-fixation penalty, DFT at predicted geometries", 1.89,
          (dft("tv_probe_frozen_-5") + dft("tv_probe_frozen_+5")) / (dft("tv_unrestricted_-5") + dft("tv_unrestricted_+5")), "ARCHIVED", 2)
    check("2.6", "probe-fixed DFT field, -5 target (MV/cm)", -4.78, float(tv["tv_probe_frozen_-5"]["actual_delta_field_MVcm"]), "ARCHIVED", 2)
    check("2.6", "probe-fixed DFT field, +5 target (MV/cm)", 5.07, float(tv["tv_probe_frozen_+5"]["actual_delta_field_MVcm"]), "ARCHIVED", 2)
    check("2.6", "probe-fixed DFT energy, -5 target (kcal/mol)", 1.16, dft("tv_probe_frozen_-5"), "ARCHIVED", 2)
    check("2.6", "probe-fixed DFT energy, +5 target (kcal/mol)", 1.11, dft("tv_probe_frozen_+5"), "ARCHIVED", 2)
    met = sum(criteria.ksi_endpoint_verdict(float(r["target_MVcm"]), float(r["actual_delta_field_MVcm"]), float(r["predicted_energy_kcal_mol"]),
                                            float(r["actual_energy_kcal_mol"])).met for r in tv.values())
    check("2.6", "endpoints meeting field and energy criteria", "6/8", f"{met}/{len(tv)}", "RE-DERIVED")
    B = ROOT / "benchmarks/ksi_electrostatics/ksi_release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark"
    SO = B / "second_order"
    tags = {-.05: "study_sm0_050", -.03: "study_sm0_030", 0.0: "study_sp0_000", .03: "study_sp0_030", .05: "study_sp0_050", .1: "endpoint_sp0_100", .2: "endpoint_sp0_200"}
    Dd = {s: {r["seed"]: r["Ftot_CO_average"] for r in json.loads((SO / "raw" / f"{t}.json").read_text())["rows"] if r["density"] == 40} for s, t in tags.items()}
    seeds = sorted(set.intersection(*[set(v) for v in Dd.values()]))
    A = {s: np.array([v[k] for k in seeds]) for s, v in Dd.items()}
    kR = float(directional.richardson_first_derivative(A[.03], A[-.03], .03, A[.05], A[-.05], .05).mean())
    k2 = float(directional.central_second_derivative(A[.05], A[0.0], A[-.05], .05).mean())
    k1 = json.loads((B / "FROZEN_PREDICTIONS.json").read_text())["positions"]["CO_average"]["Ftot"]["k"]
    check("S20", "first-order slope k (MV/cm/A)", 78.5, k1, "ARCHIVED", 1)
    check("S20", "second-order k (MV/cm/A)", 78.36, kR, "RECOMPUTED", 2)
    check("S20", "curvature k2 (MV/cm/A^2)", -210.7, k2, "RECOMPUTED", 1)
    errs = {}
    for s in (0.1, 0.2):
        dftv = float(np.mean(A[s] - A[0.0]))
        check("S20 / Table S29", f"DFT endpoint dF at {s} A (MV/cm)", {0.1: 6.74, 0.2: 11.84}[s], dftv, "RECOMPUTED", 2)
        for mdl, pred in (("ISR-1", directional.taylor_change(k1, s)), ("ISR-2", directional.taylor_change(kR, s, k2))):
            errs[(mdl, s)] = pred - dftv
            check("2.6 / Fig. 6f", f"{mdl} relative error at {s} A (%)", {("ISR-1", 0.1): 16.5, ("ISR-1", 0.2): 32.6, ("ISR-2", 0.1): 0.7, ("ISR-2", 0.2): 3.3}[(mdl, s)],
                  100 * abs(pred - dftv) / abs(dftv), "RECOMPUTED", 1)
    check("S20", "MAE ISR-1 (MV/cm)", 2.48, np.mean([abs(errs[("ISR-1", s)]) for s in (0.1, 0.2)]), "RECOMPUTED", 2)
    mae2 = np.mean([abs(errs[("ISR-2", s)]) for s in (0.1, 0.2)])
    check("S20", "MAE ISR-2 (MV/cm)", 0.21, mae2, "RECOMPUTED", 2, manuscript_printed=0.22, correction="MC-1",
          source="full precision 0.2148 MV/cm; correctly rounded 0.21; SI S20.2 prints 0.22 (docs/MANUSCRIPT_CORRECTION_LOG.md, MC-1)")
    pub = [r for r in csv.DictReader(open(B / "PUBLISHED_TABLE_S5.csv")) if "Table S5" in r["location"]]
    d0 = json.loads((B / "FINAL_VALIDATION.json").read_text())["reference"]["O16_OL_model_A"]
    interp = directional.quadratic_interval_change([float(r["translation_s_A"]) for r in pub], [float(r["F_total_MVcm"]) for r in pub], d0, d0 + 0.1, origin=float(pub[0]["O16_OL_A"]))
    check("2.6", "Wu & Boxer (2016) interpolated shift over matched interval (MV/cm)", 6.77, interp, "RECOMPUTED", 2)
    check("2.6", "reconstructed Tyr16-probe O...O distance (A)", 2.552, d0, "ARCHIVED", 3)


def main():
    for f in (triazine, methylaminyl, cohorts, heterocycle, ksi):
        f()
    n_ok = sum(c["pass"] for c in CHECKS)
    out = {"n_checks": len(CHECKS), "n_pass": n_ok, "n_fail": len(CHECKS) - n_ok,
           "n_manuscript_corrections": sum(bool(c["correction"]) for c in CHECKS),
           "by_kind": {k: sum(c["kind"] == k for c in CHECKS) for k in ("RECOMPUTED", "RE-DERIVED", "ARCHIVED")}, "checks": CHECKS}
    (ROOT / "validation/NUMERICAL_REPRODUCTION.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    md = ["# Numerical reproduction report", "",
          "Generated by `tools/reproduce_manuscript_numbers.py` from released inputs only (no quantum chemistry). Each reported",
          "number is compared with the value printed in the manuscript/SI at printed precision (±½ unit in the last digit).",
          "", "Kinds: **RECOMPUTED**: derived by the released `isr` package from archived derivative arrays or raw records;",
          "**RE-DERIVED**: counts or classifications re-derived from archived per-case values with the predefined rule;",
          "**ARCHIVED**: archived QM or endpoint values read at full precision. These cannot be recomputed without new QM, which is out of scope.",
          "", f"**Result: {n_ok} / {len(CHECKS)} checks agree** with the manuscript value at printed precision; "
          f"{sum(bool(c['correction']) for c in CHECKS)} of them against a *corrected* manuscript value (see `docs/MANUSCRIPT_CORRECTION_LOG.md`) "
          f"(RECOMPUTED {out['by_kind']['RECOMPUTED']}, RE-DERIVED {out['by_kind']['RE-DERIVED']}, ARCHIVED {out['by_kind']['ARCHIVED']}).", "",
          "| Section | Claim | Manuscript value | Computed | Kind | Agrees |", "|---|---|---|---|---|---|"]
    for c in CHECKS:
        comp = c["computed"] if isinstance(c["computed"], str) else f"{c['computed']:.6g}"
        shown = c["printed"] if not c["correction"] else f"{c['printed']} (corrected; printed {c['manuscript_printed']}; {c['correction']})"
        md.append(f"| {c['section']} | {c['claim']} | {shown} | {comp} | {c['kind']} | {'yes' if c['pass'] else '**NO**'} |")
    md += ["", "## Notes", "",
           "- **MC-1.** The Wu–Boxer ISR-2 MAE is 0.2148 MV cm⁻¹ at full precision, i.e. **0.21** at two decimals. SI Section S20.2",
           "  prints 0.22, which is consistent with averaging errors first rounded to 0.045 and −0.385 (mean 0.215); ",
           "  the historical rounding path is not recorded. The check compares with the corrected value 0.21; the correction is logged in `docs/MANUSCRIPT_CORRECTION_LOG.md`. The \"about 91 %\" reduction remains correct (91.35 %).",
           "- The 1.89 DFT penalty uses the mean of the ±5 MV cm⁻¹ probe-fixed and unrestricted DFT energies, as in the archived analysis.",
           "- Further numerical checks (Supplementary Tables S4, S7, S8, S28, S29 entry by entry) are in `tests/regression/`."]
    (ROOT / "validation/NUMERICAL_REPRODUCTION_REPORT.md").write_text("\n".join(md) + "\n")
    n_corr = sum(bool(c["correction"]) for c in CHECKS)
    print(f"{n_ok}/{len(CHECKS)} manuscript numbers reproduced at printed precision "
          f"({n_corr} against a corrected value recorded in docs/MANUSCRIPT_CORRECTION_LOG.md)")
    for c in CHECKS:
        if not c["pass"]:
            print("  MISMATCH", c["section"], c["claim"], c["printed"], c["computed"])
    return 0 if n_ok == len(CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
