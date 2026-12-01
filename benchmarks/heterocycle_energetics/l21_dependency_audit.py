"""Reproduce the L21 dependency audit of the frozen heterocycle forecasts from archived records.

Zero quantum chemistry and no fitting. Every number is read from the verbatim archived records in
``archive_records/`` (Stages 27, 30 and 31), the archived geometries in ``audit/`` and the Figure-5
source data, and recombined arithmetically. Frozen files are hashed, never modified.

Archive ID -> manuscript number (Supplementary Table S26, matched by canonical SMILES):
P5 = 16 (development), L21 = 21 (development), L23 = 22, T01-T06 = 1-6.

Usage:  python benchmarks/heterocycle_energetics/l21_dependency_audit.py [--out <json>]
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AR = HERE / "archive_records"
FROZEN_G1 = AR / "stage31/library/group1/PREDICTIONS.json"
FROZEN_G2 = AR / "stage31/library/group2/PREDICTIONS.json"
FROZEN_G1_SHA256 = "b28201bc6dc5186fe6b81c8e121203544764db76ec89b2080056dfdeaf65cb06"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rj(p: Path):
    return json.loads(p.read_text())


def angle(x, i, j, k):
    u, v = x[i] - x[j], x[k] - x[j]
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def read_xyz(p: Path):
    lines = p.read_text().splitlines()
    n = int(lines[0].split()[0])
    return np.array([[float(t) for t in ln.split()[1:4]] for ln in lines[2:2 + n]])


def freeze_lookup(rel: str, digest: str):
    """All archived freeze manifests that list ``rel`` and whether the listed digest equals ``digest``."""
    out = []
    for fz in sorted(glob.glob(str(AR / "stage3*/**/freeze/FREEZE_SHA256*.json"), recursive=True)):
        d = rj(Path(fz))
        if rel in d.get("files", {}):
            out.append({"manifest": str(Path(fz).relative_to(AR)), "written": d.get("written"),
                        "listed_sha256": d["files"][rel], "matches_release_copy": d["files"][rel] == digest})
    return out


def run_audit() -> dict:
    g1_bytes_sha = sha(FROZEN_G1)
    g1 = rj(FROZEN_G1)
    p2 = rj(AR / "stage30/p2/run/P2_RESULTS.json")
    p4 = rj(AR / "stage30/p4/run/P4_RESULTS.json")
    s27 = rj(AR / "stage27/run/STAGE27_RESULTS.json")
    amend1 = (AR / "stage30/p4/P4_AMENDMENT_1.md").read_text()
    const = g1["constants"]
    sB, dc_star, tau = const["s_B"], const["dc_star"], const["tau"]

    # ---- 1. parent sensitivity calibration (independent of L21): Stage-27 clamped ladder
    dd = s27["stage_B"]["deltaE_el_site_kJ"]
    d_plus = dd["theta_plus"]["N2-N1"]["b3lyp"] - dd["theta0"]["N2-N1"]["b3lyp"]
    d_minus = dd["theta_minus"]["N2-N1"]["b3lyp"] - dd["theta0"]["N2-N1"]["b3lyp"]
    sB_recomputed = (d_plus - d_minus) / (2.0 * dc_star)
    replay = rj(ROOT / "benchmarks/collective_modes/data/replay/case2.json")
    parent = {
        "s_B_frozen_kJ_per_mol_deg": sB,
        "s_B_recomputed_from_stage27_ladder": sB_recomputed,
        "relaxed_target_angle_frozen_deg": dc_star,
        "relaxed_target_angle_from_stage25_replay_deg": replay["actuator"]["dc_full_deg"],
        "tau_frozen_kJ_per_mol": tau,
        "tau_recomputed_half_ddelta_plus": 0.5 * d_plus,
        "uses_L21": False,
        "note": "Central difference of the clamped-cation N2-over-N1 selectivity at theta0 +/- 2.56143 deg (Stage 27); "
                "dc* is the Stage-25 relaxed single-angle clamp reaching the full +0.010 e Fukui target. No L21 input.",
    }

    # ---- 2. development-set empirical angle increments (parent frame, degrees)
    th0 = p4["constants"]["theta0"]
    m = re.search(r"P5 \(Stage 28: Δθ_par \+([0-9.]+)°, N_par (−?[0-9.]+)\)", amend1)
    P5_dtheta_recorded = float(m.group(1))
    P5_N_recorded = float(m.group(2).replace("−", "-"))
    prov = {r["archive_id"]: r for r in csv.DictReader(open(HERE / "audit/COMPOUND_GEOMETRY_PROVENANCE.csv"))}
    geo = {}
    for aid, fname in (("D2", "D2_P5_original_order.xyz"), ("L21", "L21_L21_original_order.xyz"),
                       ("L23", "L23_L23_original_order.xyz"), ("D1", "D1_M_original_order.xyz"), ("D0", "D0_D0_original_order.xyz")):
        mp = {int(k): v for k, v in json.loads(prov[aid]["atom_mapping_0based_graph_to_qm"]).items()}
        x = read_xyz(HERE / "audit/verified_reference_geometries" / fname)
        geo[aid] = {"geometry": f"audit/verified_reference_geometries/{fname}", "archive_source": prov[aid]["source_geometry"],
                    "theta_N1N2C3_deg": angle(x, mp[0], mp[1], mp[2])}
        geo[aid]["dtheta_par_deg"] = geo[aid]["theta_N1N2C3_deg"] - th0
    L21_obs = p4["species"]["L21"]["neutral"]["dtheta_par"]
    C = p2["candidates"]
    comp = {k: C[k]["dtheta_par"] for k in ("L01", "L02", "L06", "L12", "L13", "L16")}
    Npar = {k: C[k]["N_par"] for k in ("L01", "L02", "L06", "L12", "L13", "L16")}
    inc_L21_P5 = L21_obs - P5_dtheta_recorded
    development = {
        "theta0_parent_deg": th0,
        "P5_dtheta_par_recorded_amendment1": P5_dtheta_recorded,
        "P5_dtheta_par_from_archived_geometry": geo["D2"]["dtheta_par_deg"],
        "L21_dtheta_par_P4_record": L21_obs,
        "L21_dtheta_par_from_archived_geometry": geo["L21"]["dtheta_par_deg"],
        "L21_minus_P5_increment_deg": inc_L21_P5,
        "L23_minus_M_increment_deg": geo["L23"]["dtheta_par_deg"] - geo["D1"]["dtheta_par_deg"],
        "L02_tBu_synN4_dtheta_par": comp["L02"],
        "P2_components_dtheta_par": comp,
        "P2_components_N_par": Npar,
        "P5_N_par_recorded_amendment1": P5_N_recorded,
        "L21_additive_prediction_frozen_P4": p4["prediction_frozen"]["L21_additive"],
        "L21_N_par_observed": p4["additivity"]["N_L21_parent_frame"]["observed"],
        "L21_N_par_additive": p4["additivity"]["N_L21_parent_frame"]["additive"],
        "L21_energetic_excess_common_mode_kJ": p4["additivity"]["N_L21_parent_frame"]["epsilon"],
        "geometries": geo,
    }

    # ---- 3. frozen prospective forecasts and their L21 dependence
    cand = g1["candidates"]
    cm = round(development["L21_energetic_excess_common_mode_kJ"], 3)
    T01, T02, T03 = cand["T01"], cand["T02"], cand["T03"]
    forecasts = {
        "T01": {
            "frozen": {k: T01[k] for k in ("dtheta_par", "A_pred", "N_additive", "gamma_pred", "N_with_L21_common_mode",
                                           "gamma_with_common_mode", "predicted_class_additive", "predicted_class_with_common_mode")},
            "frozen_component_labels": T01["components"],
            "dtheta_recomputed_L21minusP5_plus_L12": inc_L21_P5 + comp["L12"],
            "dtheta_if_L02_used_instead": comp["L02"] + comp["L12"],
            "A_pred_recomputed_sB_x_frozen_dtheta": sB * T01["dtheta_par"],
            "N_additive_recomputed_L02_plus_L12": Npar["L02"] + Npar["L12"],
            "N_with_common_mode_recomputed": T01["N_additive"] + cm,
            "gamma_with_common_mode_recomputed": T01["A_pred"] / (T01["N_additive"] + cm),
            "L21_dependence": ["angle increment (L21 - P5) in dtheta_par and hence A_pred",
                               "alternative N and gamma via the L21 common-mode excess (-3.596 kJ/mol)"],
        },
        "T02": {
            "frozen": {k: T02[k] for k in ("dtheta_par_range", "rho_range", "A_pred_range", "N_range", "predicted_class", "note")},
            "lower_bound_recomputed_L01_plus_P5": comp["L01"] + P5_dtheta_recorded,
            "upper_bound_frozen_deg": T02["dtheta_par_range"][1],
            "upper_bound_equals_L21_observed_dtheta": abs(T02["dtheta_par_range"][1] - L21_obs) < 5e-5,
            "upper_bound_if_label_were_L02_plus_P5": comp["L02"] + P5_dtheta_recorded,
            "N_range_recomputed": [Npar["L02"] + P5_N_recorded, Npar["L01"] + P5_N_recorded],
            "A_pred_upper_equals_sB_x_upper": sB * T02["dtheta_par_range"][1],
            "L21_A_pred_P4": p4["species"]["L21"]["A_pred"],
            "source_label_discrepancy": (
                "The frozen predicted_class text says the bracket is 'bracketed by Me (L01) and tBu (L02) components'. "
                "The N range follows that label (L02+P5 and L01+P5), but the upper angle bound 1.6908 deg equals the "
                "observed L21 (3-tBu-P5) angle increment, not L02+P5 (1.8559 deg). The angle upper bound therefore "
                "derives from L21. The frozen file is not edited; see provenance/T02_SOURCE_LABEL_ERRATUM.md."),
            "L21_dependence": ["upper angle bound (1.6908 deg) and hence A_pred upper bound (-8.967 kJ/mol)"],
        },
        "T03": {
            "frozen": {k: T03[k] for k in ("dtheta_par", "A_pred", "N_additive", "gamma_pred", "N_with_L21_common_mode",
                                           "gamma_with_common_mode", "predicted_class_additive", "predicted_class_with_common_mode")},
            "frozen_component_labels": T03["components"],
            "dtheta_recomputed_L21minusP5_plus_L16": inc_L21_P5 + comp["L16"],
            "A_pred_recomputed_sB_x_frozen_dtheta": sB * T03["dtheta_par"],
            "N_additive_recomputed_L02_plus_L16": Npar["L02"] + Npar["L16"],
            "N_with_common_mode_recomputed": T03["N_additive"] + cm,
            "gamma_with_common_mode_recomputed": T03["A_pred"] / (T03["N_additive"] + cm),
            "L21_dependence": ["angle increment (L21 - P5)", "alternative N and gamma via the L21 common-mode excess"],
        },
        "T05": {"frozen_dtheta": cand["T05"]["dtheta_par"], "recomputed_L01_plus_L13": comp["L01"] + comp["L13"], "L21_dependence": []},
        "T06": {"frozen_dtheta": cand["T06"]["dtheta_par"], "recomputed_L06_plus_P5": comp["L06"] + P5_dtheta_recorded, "L21_dependence": []},
        "T04": {"frozen": cand["T04"], "L21_dependence": []},
        "rounding_note": ("Frozen angle sums agree with sums of full-precision archived components to <= 7e-4 deg. The archive does not "
                          "record the exact rounding of each component used when the sums were written; the frozen values are "
                          "authoritative and are not replaced."),
    }

    # ---- 4. QM-observed decompositions and conditional (post hoc) estimates
    dec = {(r["system"], r["functional"]): r for r in csv.DictReader(open(ROOT / "source_data/Figure5/fig5_decomposition.csv"))}
    slope = {r["system"]: r for r in csv.DictReader(open(ROOT / "source_data/Figure5/fig5_slope_transfer.csv"))}
    fc = {r["system"]: r for r in csv.DictReader(open(ROOT / "source_data/Figure5/fig5_frozen_forecasts.csv"))}
    observed = {}
    for s in ("L21", "T01", "T02", "T03", "T06", "Q06"):
        row = dec.get((s, "B3LYP"))
        observed[s] = {"A_QM": float(row["A"]), "C_QM": float(row["C"]), "R_QM": float(row["R"]), "N_QM": float(row["N"]),
                       "gamma_QM": float(row["gamma"]), "verdict": row["verdict"],
                       "A_conditional_sB_at_observed_angle": float(slope[s]["A_pred_kJmol"]) if s in slope else None}
    t03_alt = forecasts["T03"]["frozen"]["gamma_with_common_mode"]
    frozen_vs_qm = {}
    for s in ("T01", "T02", "T03"):
        lo, hi, qm = float(fc[s]["forecast_low_kJmol"]), float(fc[s]["forecast_high_kJmol"]), float(fc[s]["qm_kJmol"])
        frozen_vs_qm[s] = {"forecast_low": lo, "forecast_high": hi, "A_QM": qm,
                           "interval_contains_QM": min(lo, hi) <= qm <= max(lo, hi) if lo != hi else None,
                           "point_relative_error_pct": 100 * abs(lo - qm) / abs(qm) if lo == hi else None}

    # ---- 5. validation counts (frozen definitions)
    counts = {
        "triazine_E1_candidates_frozen": g1["independent_validation_counts"]["E1_candidates"],
        "triazine_controls_not_counted": g1["independent_validation_counts"]["controls_not_counted"],
        "certified_geometry_dominated": ["T01", "T02 (retained conformer pair)"],
        "not_certified": {"T03": "gamma 0.430 < 0.5", "T04": "rho < 0.5, not eligible"},
        "controls": {"T05": "target not met", "T06": "decomposition indeterminate"},
        "pyrimidines_target_met": 0, "pyrimidines_total": 6,
        "development_compounds_not_counted": ["L21 (21)", "P5 (16)"],
        "prospective_certified_over_candidates": "2 of 4 triazine E1 candidates",
    }

    # ---- 6. chronology and hashes
    unit_starts = []
    for p in glob.glob(str(AR / "stage31/run/*/units/*/result.json")):
        st = rj(Path(p)).get("start_time")
        if st:
            unit_starts.append(st)
    files = {rel: sha(AR / rel) for rel in ("stage31/library/group1/PREDICTIONS.json", "stage31/library/group2/PREDICTIONS.json",
                                            "stage30/p4/run/P4_RESULTS.json", "stage30/p2/run/P2_RESULTS.json",
                                            "stage31/STAGE31_PROTOCOL.md", "stage31/consolidation/SCIENTIFIC_AUDIT.md")}
    chronology = {
        "PREDICTIONS_frozen_field": g1["frozen"],
        "stage31_freeze_written": rj(AR / "stage31/freeze/FREEZE_SHA256.json")["written"],
        "earliest_stage31_unit_start_time": min(unit_starts) if unit_starts else None,
        "n_stage31_units_with_start_time": len(unit_starts),
        "freeze_manifests": {rel: freeze_lookup(rel, d) for rel, d in files.items()},
        "release_sha256": files,
        "PREDICTIONS_group1_sha256_expected": FROZEN_G1_SHA256,
        "PREDICTIONS_group1_byte_identical": g1_bytes_sha == FROZEN_G1_SHA256,
    }

    unresolved = {
        "status": "UNRESOLVED",
        "statement": ("SI Sections S9/S16 state that the exact historical matched-reference linkage of the L21 development "
                      "decomposition remains unresolved. This audit verifies that the L21 and P5 angle increments are reproduced "
                      "from specific archived optimized geometries, that the L21 decomposition uses the parent frame (theta0 from the "
                      "Stage-27 triazine reference) with same-composition clamped cations, and that the canonical SMILES of L21/L23 "
                      "match compounds 21/22. It does not identify, from the archived records, the single historical reference geometry "
                      "against which the development decomposition was matched, and therefore does not resolve the issue. L23 (22), "
                      "the Amendment-1 matched chemical reference, has an optimized syn-N2 conformer but no Hessian certification of all "
                      "species as minima."),
        "no_refit_or_replacement": True,
    }
    return {"parent_calibration": parent, "development_increments": development, "frozen_forecasts": forecasts,
            "qm_observed_and_conditional": observed, "frozen_forecast_vs_qm": frozen_vs_qm,
            "T03_alternative_gamma_vs_QM": {"frozen_alternative_gamma": t03_alt, "QM_gamma": observed["T03"]["gamma_QM"]},
            "validation_counts": counts, "chronology_and_hashes": chronology, "matched_reference_linkage": unresolved}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=HERE / "l21_audit/L21_DEPENDENCY_AUDIT.json")
    a = ap.parse_args()
    res = run_audit()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, default=float) + "\n")
    d = res["development_increments"]
    f = res["frozen_forecasts"]
    print(f"s_B frozen {res['parent_calibration']['s_B_frozen_kJ_per_mol_deg']} recomputed {res['parent_calibration']['s_B_recomputed_from_stage27_ladder']:.5f}")
    print(f"L21-P5 increment {d['L21_minus_P5_increment_deg']:.4f} deg; L21 excess {d['L21_energetic_excess_common_mode_kJ']:.3f} kJ/mol")
    print(f"T02 upper bound {f['T02']['upper_bound_frozen_deg']} = L21 observed: {f['T02']['upper_bound_equals_L21_observed_dtheta']}")
    print(f"T03 alternative gamma {res['T03_alternative_gamma_vs_QM']['frozen_alternative_gamma']:.3f} vs QM {res['T03_alternative_gamma_vs_QM']['QM_gamma']:.3f}")
    print(f"PREDICTIONS.json byte-identical: {res['chronology_and_hashes']['PREDICTIONS_group1_byte_identical']}")
    print(f"wrote {a.out}")
    return 0 if res["chronology_and_hashes"]["PREDICTIONS_group1_byte_identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
