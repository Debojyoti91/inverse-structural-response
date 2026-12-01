"""Regression: heterocycle energetics (main Fig. 5, Table 1, Tables S11-S13) and the L21 dependency audit."""
import csv
import importlib.util
import json

import pytest

from isr.io import sha256_file

pytestmark = pytest.mark.regression


@pytest.fixture(scope="module")
def audit(root):
    spec = importlib.util.spec_from_file_location("l21", root / "benchmarks/heterocycle_energetics/l21_dependency_audit.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.run_audit()


def test_frozen_predictions_byte_identical(root):
    ar = root / "benchmarks/heterocycle_energetics/archive_records"
    manifest = json.loads((ar / "stage31/freeze/FREEZE_SHA256.json").read_text())["files"]
    for rel in ("stage31/library/group1/PREDICTIONS.json", "stage31/library/group2/PREDICTIONS.json", "stage31/STAGE31_PROTOCOL.md"):
        assert sha256_file(ar / rel) == manifest[rel], rel


def test_parent_calibration_independent_of_L21(audit):
    p = audit["parent_calibration"]
    assert p["uses_L21"] is False
    assert p["s_B_recomputed_from_stage27_ladder"] == pytest.approx(p["s_B_frozen_kJ_per_mol_deg"], abs=5e-5)
    assert p["s_B_frozen_kJ_per_mol_deg"] == -5.3034
    assert round(p["relaxed_target_angle_from_stage25_replay_deg"], 3) == 2.561
    assert p["tau_frozen_kJ_per_mol"] == -6.66
    assert round(p["tau_recomputed_half_ddelta_plus"], 2) == -6.65    # frozen value is a documented rounding (STAGE31_PROTOCOL)


def test_L21_increment_and_excess(audit):
    d = audit["development_increments"]
    assert round(d["L21_minus_P5_increment_deg"], 4) == 1.0693
    assert d["P5_dtheta_par_from_archived_geometry"] == pytest.approx(d["P5_dtheta_par_recorded_amendment1"], abs=5e-5)
    assert d["L21_dtheta_par_from_archived_geometry"] == pytest.approx(d["L21_dtheta_par_P4_record"], abs=1e-8)
    assert round(d["L21_energetic_excess_common_mode_kJ"], 3) == -3.596


def test_forecast_dependencies(audit):
    f = audit["frozen_forecasts"]
    t1, t2, t3 = f["T01"], f["T02"], f["T03"]
    assert t1["dtheta_recomputed_L21minusP5_plus_L12"] == pytest.approx(t1["frozen"]["dtheta_par"], abs=1e-3)
    assert abs(t1["dtheta_if_L02_used_instead"] - t1["frozen"]["dtheta_par"]) > 0.1     # L02 cannot explain the frozen sum
    assert t1["A_pred_recomputed_sB_x_frozen_dtheta"] == pytest.approx(t1["frozen"]["A_pred"], abs=1e-9)
    assert t1["N_with_common_mode_recomputed"] == pytest.approx(t1["frozen"]["N_with_L21_common_mode"], abs=1e-9)
    assert t3["dtheta_recomputed_L21minusP5_plus_L16"] == pytest.approx(t3["frozen"]["dtheta_par"], abs=1e-3)
    assert t3["N_with_common_mode_recomputed"] == pytest.approx(t3["frozen"]["N_with_L21_common_mode"], abs=1e-9)
    assert t2["upper_bound_equals_L21_observed_dtheta"] is True
    assert round(t2["upper_bound_frozen_deg"], 4) == 1.6908
    assert abs(t2["upper_bound_if_label_were_L02_plus_P5"] - t2["upper_bound_frozen_deg"]) > 0.1
    assert t2["lower_bound_recomputed_L01_plus_P5"] == pytest.approx(t2["frozen"]["dtheta_par_range"][0], abs=1e-4)
    assert t2["N_range_recomputed"] == pytest.approx(t2["frozen"]["N_range"], abs=1e-3)
    assert "bracketed by Me (L01) and tBu (L02)" in t2["frozen"]["predicted_class"]   # original label preserved


def test_T03_alternative_share_and_observed(audit):
    t = audit["T03_alternative_gamma_vs_QM"]
    assert round(t["frozen_alternative_gamma"], 3) == 0.433
    assert round(t["QM_gamma"], 3) == 0.430


def test_frozen_forecast_errors_and_interval(audit):
    q = audit["frozen_forecast_vs_qm"]
    assert round(q["T01"]["point_relative_error_pct"], 1) == 4.0
    assert round(q["T03"]["point_relative_error_pct"], 1) == 2.9
    assert q["T02"]["interval_contains_QM"] is True


def test_chronology(audit):
    c = audit["chronology_and_hashes"]
    assert c["PREDICTIONS_group1_byte_identical"]
    assert c["PREDICTIONS_frozen_field"] < c["stage31_freeze_written"] < c["earliest_stage31_unit_start_time"]
    assert all(m["matches_release_copy"] for v in c["freeze_manifests"].values() for m in v)


def test_matched_reference_linkage_not_claimed_resolved(audit):
    assert audit["matched_reference_linkage"]["status"] == "UNRESOLVED"


def test_exact_decomposition_identity_and_table1(root):
    """N = A + C + R exactly; gamma = A/N; Table 1 B3LYP rows."""
    rows = list(csv.DictReader(open(root / "source_data/Figure5/fig5_decomposition.csv")))
    for r in rows:
        A, Cc, R, N = (float(r[k]) for k in ("A", "C", "R", "N"))
        assert A + Cc + R == pytest.approx(N, abs=1e-9)
        assert float(r["gamma"]) == pytest.approx(A / N, rel=1e-9)   # CSV round-trip of A and N
    b3 = {r["system"]: r for r in rows if r["functional"] == "B3LYP"}
    expect = {"T01": (-17.18, -22.91, 0.750), "T02": (-7.59, -13.42, 0.565), "T03": (-10.05, -23.37, 0.430)}
    for s, (A, N, g) in expect.items():
        assert (round(float(b3[s]["A"]), 2), round(float(b3[s]["N"]), 2), round(float(b3[s]["gamma"]), 3)) == (A, N, g)


def test_clamped_cation_reconstruction_of_A(root):
    rows = list(csv.DictReader(open(root / "benchmarks/heterocycle_energetics/audit/raw_selectivity_reconstruction.csv")))
    assert rows and all(abs(float(r["difference"])) < 1e-8 for r in rows)


def test_conditional_transfer_errors(root):
    rows = {r["system"]: r for r in csv.DictReader(open(root / "source_data/Figure5/fig5_slope_transfer.csv"))}
    errs = {s: 100 * abs(float(rows[s]["A_pred_kJmol"]) - float(rows[s]["A_B3LYP_kJmol"])) / abs(float(rows[s]["A_B3LYP_kJmol"]))
            for s in ("T01", "T02", "T03")}
    assert [round(errs[s], 1) for s in ("T01", "T02", "T03")] == [3.1, 4.6, 2.6]


def test_screening_landscape_counts(root):
    rows = list(csv.DictReader(open(root / "source_data/Figure5/fig5_tier2_landscape.csv")))
    tri = [r for r in rows if r["family"] == "1,2,4-triazine"]
    pyr = [r for r in rows if r["family"] == "pyrimidine" and r["id"] != "Q07"]
    assert len(tri) == 6 and len(pyr) == 6
    assert sum(float(r["N_kJmol"]) <= float(r["tau_kJmol"]) for r in tri) == 5     # five of six triazines reach tau
    assert sum(float(r["N_kJmol"]) <= float(r["tau_kJmol"]) for r in pyr) == 0     # no pyrimidine reaches its target


def test_compound_number_key_by_smiles(root):
    """Archive IDs map to manuscript numbers by canonical SMILES (Supplementary Table S26)."""
    key = {r["manuscript_number"]: r for r in csv.DictReader(open(root / "provenance/COMPOUND_NUMBER_KEY.csv"))}
    assert key["21"]["archive_id"] == "L21" and key["16"]["archive_id"] == "D2" and key["22"]["archive_id"] == "L23"
    assert all(r["smiles_match"] == "True" for r in key.values())
