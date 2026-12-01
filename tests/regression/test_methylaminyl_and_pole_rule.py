"""Regression: methylaminyl second-order branches and the predefined pole/locality rule
(main Fig. 4; Supplementary Tables S6-S9)."""
import csv
import json

import numpy as np
import pytest

import isr
from isr import diagnostics
from isr import second_order as S
from isr.units import HARTREE_TO_EV

pytestmark = pytest.mark.regression


@pytest.fixture(scope="module")
def mam(root):
    D = root / "benchmarks/nonlinear_response/data/methylaminyl"
    return {"K": np.load(D / "K_modes.npy"), "b": np.load(D / "b_omega_modes.npy"), "W": np.load(D / "W_omega_modes.npy"),
            "W6": np.load(D / "W_omega_modes_0.006.npy"), "dir": D}


@pytest.fixture(scope="module")
def analyses(mam):
    return {tag: S.second_order_analysis(mam["K"], mam["W"], mam["b"], t / HARTREE_TO_EV)
            for tag, t in (("m005", -0.05), ("p005", 0.05))}


def test_poles_and_tuning_modes(mam, analyses, root):
    a = analyses["p005"]
    lo, hi = a.principal_interval
    assert hi == pytest.approx(2.20313494, abs=5e-8)
    assert lo == pytest.approx(-3.91928241, abs=5e-8)
    poles = list(csv.DictReader(open(root / "source_data/Figure4/fig3_poles.csv")))
    assert np.allclose(sorted(a.Lambda), sorted(float(p["Lambda"]) for p in poles), rtol=1e-10)
    # W(0.006) two-scale check moves the nearest poles only slightly
    l6, _ = S.generalized_spectrum(mam["K"], mam["W6"])
    assert abs(1 / l6.max() - hi) / hi < 0.05


@pytest.mark.parametrize("tag", ["m005", "p005"])
def test_all_real_roots_and_selected_root(mam, analyses, root, tag):
    a = analyses[tag]
    assert len(a.roots) == 6
    st = json.loads((root / "benchmarks/nonlinear_response/data/stage12/stationary_roots.json").read_text())[tag]
    lam12 = np.array(sorted(r["lambda"] for r in st))
    assert np.allclose(sorted(r.multiplier for r in a.roots), lam12, rtol=1e-8)
    q = json.loads((mam["dir"] / f"targets/quadratic_{tag}.json").read_text())
    pr = a.production_root()
    assert pr.multiplier == pytest.approx(q["lambda"], rel=1e-10)
    assert np.abs(pr.displacement - np.array(q["Q_modes"])).max() < 1e-9
    assert pr.morse_index == 0
    tbl = [r for r in csv.DictReader(open(root / "source_data/Figure4/fig3_roots.csv")) if float(r["target_eV"]) == (-0.05 if tag == "m005" else 0.05)]
    sel = [r for r in tbl if r["selected"] == "True"][0]
    assert pr.pole_margin == pytest.approx(float(sel["pole_margin"]), rel=1e-8)
    assert pr.harmonic_energy == pytest.approx(float(sel["harm_E_Eh"]), rel=1e-8)
    chars = sorted(r.character for r in a.roots)
    assert chars == sorted(r["character"] for r in tbl)


def test_first_order_route(mam):
    for tag, t in (("m005", -0.05), ("p005", 0.05)):
        q1 = isr.first_order_response(mam["K"], mam["b"], t / HARTREE_TO_EV)
        stored = json.loads((mam["dir"] / f"targets/linear_{tag}.json").read_text())
        if "Q_modes" in stored:
            assert np.allclose(q1.displacement, stored["Q_modes"], atol=1e-12)
        assert q1.multiplier == pytest.approx(6.83 * np.sign(t), abs=5e-3)       # first-order multiplier beyond both poles


def test_isr2_unsafe_by_predefined_rule(root):
    guard = list(csv.DictReader(open(root / "source_data/Figure4/fig3_methylaminyl_guard.csv")))
    for g in guard:
        v = diagnostics.pole_locality_rule(float(g["pole_margin"]), float(g["condition_number"]), float(g["q2_over_q1"]))
        assert v.unsafe and "pole_margin" in v.reasons


def test_independent_cohort_pole_rule_counts(root):
    """Re-apply the predefined thresholds to the archived 16-path cohort: TP 6, FN 3, FP 1, TN 5, one no-root path."""
    rows = list(csv.DictReader(open(root / "source_data/Figure4/fig3_pole_rule.csv")))
    assert len(rows) == 16
    keys = rows[0].keys()
    flags, failed, n_noroot = [], [], 0
    for r in rows:
        try:
            pm, cn, qr = float(r["pole_margin"]), float(r["condition_number"]), float(r["q2_over_q1"])
        except (KeyError, ValueError):
            n_noroot += 1
            continue
        if not all(np.isfinite([pm, cn, qr])):
            n_noroot += 1
            continue
        flags.append(diagnostics.pole_locality_rule(pm, cn, qr).unsafe)
        failed.append(r["outcome"].lower() != "pass")
    c = diagnostics.confusion_counts(flags, failed)
    assert (c["TP"], c["FN"], c["FP"], c["TN"]) == (6, 3, 1, 5), (c, list(keys))
    assert n_noroot == 1
    replay = json.loads((root / "benchmarks/nonlinear_response/data/pole_rule/pole_rule_stage17_replay.json").read_text())
    assert replay["counts_primary"] == {"TP": 6, "FN": 3, "FP": 1, "TN": 5, "INCONCLUSIVE": 0}
