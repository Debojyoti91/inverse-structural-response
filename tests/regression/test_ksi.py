"""Regression: KSI collective ISR (main Fig. 6b,c; Table S28) and the Wu-Boxer directional benchmark
(Fig. 6d-f; Table S29). The two studies use distinct field definitions and are tested separately."""
import csv
import json

import numpy as np
import pytest

import isr
from isr import constraints as C
from isr import criteria, directional
from isr.units import HARTREE_TO_KCAL_MOL

pytestmark = pytest.mark.regression

PRESERVED = [(47, 53), (6, 12), (19, 25), (32, 38), (42, 46)]   # C=O and four donor O-H (archived tv.py)


@pytest.fixture(scope="module")
def ksi(root):
    D = root / "benchmarks/ksi_electrostatics/collective_isr"
    mob = json.loads((D / "inputs/boundaries.json").read_text())["mobile_atoms_zero_based"]
    model = json.loads((D / "inputs/model.json").read_text())
    return {"D": D, "H": np.load(D / "inputs/mobile_hessian.npy"), "g": np.load(D / "inputs/field_gradient.npy"),
            "x": np.load(D / "inputs/reference.npy"), "G0": np.load(D / "inputs/reference_gradient.npy"), "mob": mob, "model": model,
            "pred": json.loads((D / "endpoints/predictions.json").read_text()),
            "tv": {r["label"]: r for r in csv.DictReader(open(D / "endpoints/tables/tv_final_summary.csv"))}}


def variants(k):
    n = k["H"].shape[0]
    probe = [3 * j + c for j, a in enumerate(k["mob"]) if k["model"]["mapping"][a]["fragment"] == "probe" for c in range(3)]
    bond = np.array([C.distance_gradient(k["x"], i, j, k["mob"]) for i, j in PRESERVED])
    return {"unrestricted": None, "probe_frozen": C.fixed_coordinate_rows(probe, n), "bond_preserving": bond}


def test_dimensions_and_probe_definition(ksi):
    assert ksi["H"].shape == (147, 147) and len(ksi["mob"]) == 49
    n_probe = sum(v["fragment"] == "probe" for v in ksi["model"]["mapping"])
    n_probe_mobile = sum(ksi["model"]["mapping"][a]["fragment"] == "probe" for a in ksi["mob"])
    assert n_probe == 15 and n_probe_mobile == 12        # 3 probe atoms are already boundary-fixed


def test_compliances_reproduced(ksi):
    for name, Cm in variants(ksi).items():
        sol = C.constrained_response(ksi["H"], ksi["g"], Cm)
        assert sol.compliance == pytest.approx(ksi["pred"][name]["chi_MVcm2_per_Eh"], rel=1e-11), name
    chi = {n: ksi["pred"][n]["chi_MVcm2_per_Eh"] for n in ksi["pred"]}
    assert (round(chi["unrestricted"]), round(chi["probe_frozen"]), round(chi["bond_preserving"])) == (13240, 6974, 4930)


def test_predicted_energies_and_probe_fixation_penalty(ksi):
    V = variants(ksi)
    pred = {}
    for name, Cm in V.items():
        sol = C.constrained_response(ksi["H"], ksi["g"], Cm)
        for t in ((-5, 5, -10, 10) if name == "unrestricted" else (-5, 5)):
            dq = sol.displacement(t)
            e = isr.energy_with_reference_gradient(ksi["H"], dq, ksi["G0"][ksi["mob"]].ravel()) * HARTREE_TO_KCAL_MOL
            lab = f"tv_{name}_{t:+d}"
            assert e == pytest.approx(float(ksi["tv"][lab]["predicted_energy_kcal_mol"]), rel=1e-9), lab
            pred[lab] = e
    harm = np.mean([pred["tv_probe_frozen_-5"], pred["tv_probe_frozen_+5"]]) / np.mean([pred["tv_unrestricted_-5"], pred["tv_unrestricted_+5"]])
    dft = (np.mean([float(ksi["tv"][f"tv_probe_frozen_{s}"]["actual_energy_kcal_mol"]) for s in ("-5", "+5")])
           / np.mean([float(ksi["tv"][f"tv_unrestricted_{s}"]["actual_energy_kcal_mol"]) for s in ("-5", "+5")]))
    assert round(harm, 2) == 1.90 and round(dft, 2) == 1.89


def test_eight_endpoints_six_meet_field_and_energy_criteria(ksi):
    met = []
    for lab, r in ksi["tv"].items():
        v = criteria.ksi_endpoint_verdict(float(r["target_MVcm"]), float(r["actual_delta_field_MVcm"]),
                                          float(r["predicted_energy_kcal_mol"]), float(r["actual_energy_kcal_mol"]))
        assert v.field_pass == (r["field_attainment_pass"] == "True"), lab
        assert v.energy_pass == (r["harmonic_energy_pass"] == "True"), lab
        met.append(v.met)
    assert len(met) == 8 and sum(met) == 6
    assert not any(v for lab, v in zip(ksi["tv"], met) if "bond_preserving" in lab)


def test_electronic_state_diagnostics_preserved_as_archived(ksi):
    """Original occupied-overlap gate failed at all eight endpoints; full stability passed at three only."""
    assert all(r["occupied_overlap_gate"] in ("FAIL", "False") for r in ksi["tv"].values())
    stab = {p.name.split(".")[0]: json.loads(p.read_text())["orbital_stability"] for p in (ksi["D"] / "endpoints/stability").glob("*.json")}
    assert stab == {"tv_unrestricted_-10": "PASS", "tv_unrestricted_-5": "PASS", "tv_unrestricted_+5": "PASS"}


# ---------------------------------------------------------------- Wu-Boxer directional benchmark
@pytest.fixture(scope="module")
def wb(root):
    B = root / "benchmarks/ksi_electrostatics/ksi_release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark"
    SO = B / "second_order"
    tags = {-.05: "study_sm0_050", -.03: "study_sm0_030", 0.0: "study_sp0_000", .03: "study_sp0_030", .05: "study_sp0_050",
            .1: "endpoint_sp0_100", .2: "endpoint_sp0_200"}
    D = {s: {r["seed"]: r["Ftot_CO_average"] for r in json.loads((SO / "raw" / f"{t}.json").read_text())["rows"] if r["density"] == 40}
         for s, t in tags.items()}
    seeds = sorted(set.intersection(*[set(d) for d in D.values()]))
    A = {s: np.array([d[k] for k in seeds]) for s, d in D.items()}
    return {"B": B, "A": A, "n": len(seeds), "f1": json.loads((B / "FROZEN_PREDICTIONS.json").read_text()),
            "f2": json.loads((SO / "SECOND_ORDER_FROZEN_PREDICTIONS.json").read_text()),
            "pub": [r for r in csv.DictReader(open(B / "PUBLISHED_TABLE_S5.csv")) if "Table S5" in r["location"]],
            "v1": json.loads((B / "FINAL_VALIDATION.json").read_text())}


def test_frozen_prediction_hashes(wb):
    from isr.io import sha256_file
    for f, h in ((wb["B"] / "FROZEN_PREDICTIONS.json", wb["B"] / "FROZEN_PREDICTIONS.sha256"),
                 (wb["B"] / "second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json", wb["B"] / "second_order/SECOND_ORDER_FROZEN_PREDICTIONS.sha256")):
        assert sha256_file(f) == h.read_text().split()[0]


def test_derivatives_reproduced_from_orientation_resolved_fields(wb):
    A = wb["A"]
    assert wb["n"] == 30
    KR = directional.richardson_first_derivative(A[.03], A[-.03], .03, A[.05], A[-.05], .05)
    K2 = directional.central_second_derivative(A[.05], A[0.0], A[-.05], .05)
    k, k2 = wb["f2"]["primary"]["Ftot"]["k"], wb["f2"]["primary"]["Ftot"]["k2"]
    assert KR.mean() == pytest.approx(k[0], abs=1e-9) and KR.std(ddof=1) / np.sqrt(30) == pytest.approx(k[1], abs=1e-9)
    assert K2.mean() == pytest.approx(k2[0], abs=1e-9) and K2.std(ddof=1) / np.sqrt(30) == pytest.approx(k2[1], abs=1e-9)


def test_predictions_errors_and_mae(wb, root):
    A = wb["A"]
    k1 = wb["f1"]["positions"]["CO_average"]["Ftot"]["k"]
    k, k2 = wb["f2"]["primary"]["Ftot"]["k"][0], wb["f2"]["primary"]["Ftot"]["k2"][0]
    errs = {"ISR-1": [], "ISR-2": []}
    rel = {}
    for s in (0.1, 0.2):
        dft = float(np.mean(A[s] - A[0.0]))
        for m, p in (("ISR-1", directional.taylor_change(k1, s)), ("ISR-2", directional.taylor_change(k, s, k2))):
            errs[m].append(p - dft)
            rel[(m, s)] = 100 * abs(p - dft) / abs(dft)
    assert [round(rel[("ISR-1", s)], 1) for s in (0.1, 0.2)] == [16.5, 32.6]
    assert [round(rel[("ISR-2", s)], 1) for s in (0.1, 0.2)] == [0.7, 3.3]
    mae1, mae2 = np.mean(np.abs(errs["ISR-1"])), np.mean(np.abs(errs["ISR-2"]))
    assert round(mae1, 2) == 2.48 and round(mae2, 2) == 0.21
    pe = {(r["model"], float(r["s"])): r for r in csv.DictReader(open(root / "source_data/Figure6/panel_e_endpoints.csv"))}
    assert pe[("ISR-2", 0.2)]["signed_error"] and float(pe[("ISR-2", 0.2)]["signed_error"]) == pytest.approx(errs["ISR-2"][1], abs=1e-10)


def test_published_interval_interpolation(wb):
    px = [float(r["translation_s_A"]) for r in wb["pub"]]
    py = [float(r["F_total_MVcm"]) for r in wb["pub"]]
    d0, pd0 = wb["v1"]["reference"]["O16_OL_model_A"], float(wb["pub"][0]["O16_OL_A"])
    shift = directional.quadratic_interval_change(px, py, d0, d0 + 0.1, origin=pd0)
    assert round(shift, 2) == 6.77
    assert round(float(np.mean(wb["A"][0.1] - wb["A"][0.0])), 2) == 6.74
    assert (round(pd0, 3), round(d0, 3)) == (2.48, 2.552)


def test_both_verdicts_retained(wb):
    v2 = json.loads((wb["B"] / "second_order/SECOND_ORDER_VALIDATION.json").read_text())
    assert "NOT BENCHMARKABLE" in v2["verdict_literal_prespecified_numerical_gate"]
    assert "PASS WITH QUALIFICATIONS" in v2["verdict_with_amendment3_equivalence_gate"]
    assert "FAIL" in str(wb["v1"].get("verdict"))
