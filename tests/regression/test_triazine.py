"""Regression: full-dimensional 1,2,4-triazine ISR (main Figs. 2-3; Supplementary Tables S2, S4, S5).

Inputs are the archived Stage-23 derivative arrays (K, J, N, Cartesian Hessian). Expected values are
read from the archived source-data tables and endpoint records, never typed in as constants, except
where the manuscript text itself states a rounded value.
"""
import csv
import json

import numpy as np
import pytest

import isr
from isr import constraints as C
from isr import criteria
from isr import modes as M
from isr.units import BOHR_TO_ANGSTROM, HARTREE_TO_KCAL_MOL

pytestmark = pytest.mark.regression

DELTA = 0.010


@pytest.fixture(scope="module")
def tz(root):
    d = np.load(root / "benchmarks/molecular_response/data/triazine124/system.npz")
    sj = json.loads((root / "benchmarks/molecular_response/data/triazine124/system.json").read_text())
    return {k: d[k] for k in d.files} | {"symbols": sj["symbols"]}


def rows(path):
    return list(csv.DictReader(open(path)))


def test_normal_modes_rebuilt_from_cartesian_hessian(tz):
    nm = M.normal_modes(tz["hessian"], tz["r0"] / BOHR_TO_ANGSTROM, tz["masses"])
    assert np.allclose(nm.force_constants, tz["K"], rtol=1e-10)
    assert np.allclose(nm.wavenumbers, tz["freqs"], rtol=1e-10)
    assert M.mass_orthonormality_error(tz["N"], tz["masses"]) < 1e-12
    ov = np.abs(M.mode_overlap(nm.modes, tz["N"], tz["masses"]))
    assert np.allclose(np.diag(ov), 1.0, atol=1e-8)       # same modes up to sign


def test_compliance_energy_and_displacement(tz, root):
    s = isr.first_order_response(tz["K"], tz["J_fminus"], DELTA)
    tgt = rows(root / "source_data/Figure2/fig1_targets.csv")
    assert s.energy * HARTREE_TO_KCAL_MOL == pytest.approx(float(tgt[0]["dE_harm_kcal"]), rel=1e-12)
    assert round(s.energy * HARTREE_TO_KCAL_MOL, 3) == 0.302                 # main text
    dx = (tz["N"] @ s.displacement).reshape(-1, 3) * BOHR_TO_ANGSTROM
    geo = [r for r in rows(root / "source_data/Figure2/fig1_geometry.csv") if float(r["target_e"]) == DELTA]
    ref = np.array([[float(r["dx_A"]), float(r["dy_A"]), float(r["dz_A"])] for r in geo])
    assert np.allclose(dx, ref, atol=1e-12)
    assert np.linalg.norm(dx, axis=1).max() == pytest.approx(0.0187, abs=5e-5)  # largest atomic displacement
    assert np.abs(dx[:, 2]).max() < 1e-10                                         # planar response


def test_mode_decomposition_and_symmetry(tz, root):
    K, J, N, m = tz["K"], tz["J_fminus"], tz["N"], tz["masses"]
    share = isr.mode_compliance_shares(K, J)
    src = rows(root / "source_data/Figure3/fig2_modes.csv")
    assert np.allclose(share, [float(r["compliance_share"]) for r in src], rtol=1e-9, atol=1e-20)
    _, reflect = M.plane_reflection(tz["r0"])
    parity = C.symmetry_parity(N, M.mass_vector(m), reflect)
    assert np.allclose(parity, [float(r["plane_parity"]) for r in src], atol=1e-9)
    odd = parity < -0.99
    assert odd.sum() == 6
    assert np.argsort(K)[:2].tolist() == [0, 1] and odd[0] and odd[1]           # two softest modes are forbidden
    assert share[odd].sum() < 1e-18                                            # ~1e-19: numerical noise (SI S1)
    top6 = np.sort(share)[::-1][:6].sum()
    assert top6 == pytest.approx(0.900302908651, abs=1e-12)                    # 90.0 % (90.03 %)
    k3 = int(np.argmin(np.abs(tz["freqs"] - 634.9)))
    assert share[k3] == pytest.approx(0.287, abs=5e-4)                         # 634.9 cm^-1 mode: 28.7 %
    chi_even, _ = C.symmetry_restricted_response(K, J, parity, keep=+1)
    assert chi_even == pytest.approx(isr.compliance(K, J), rel=1e-15)


def test_ring_angle_counter_rotation_and_retention(tz, root):
    K, J, N = tz["K"], tz["J_fminus"], tz["N"]
    R0b = tz["r0"] / BOHR_TO_ANGSTROM
    u = N.T @ C.angle_gradient(R0b, 0, 1, 2)               # N1-N2-C3 (vertex N2)
    v = N.T @ C.angle_gradient(R0b, 5, 0, 1)               # C6-N1-N2 (vertex N1)
    s = isr.first_order_response(K, J, DELTA)
    assert np.degrees(u @ s.displacement) == pytest.approx(2.038, abs=5e-4)
    assert np.degrees(v @ s.displacement) == pytest.approx(-1.70, abs=5e-3)
    modes = rows(root / "source_data/Figure3/fig2_modes.csv")
    assert np.allclose(np.degrees(u * s.displacement), [float(r["dtheta_N1N2C3_deg"]) for r in modes], atol=1e-8)
    r = C.coordinate_retention(K, J, u)
    screen = json.loads((root / "benchmarks/heterocycle_energetics/archive_records/stage25/run/ACTUATOR_SCREEN.json").read_text())
    assert r.retention == pytest.approx(screen["triazine124"]["top_single"][0]["retention"], rel=1e-12)
    assert round(100 * r.retention, 1) == 79.6
    c_full = r.clamp_for_full_target(DELTA)
    assert np.degrees(c_full) == pytest.approx(2.561, abs=5e-4)
    ladder = {x["route"]: x for x in rows(root / "source_data/Figure3/fig2_energy_ladder.csv")}
    e_clamp = r.energy_at_clamp(c_full) * HARTREE_TO_KCAL_MOL
    assert e_clamp == pytest.approx(float(ladder["angle clamp, others relaxed (harmonic prediction)"]["energy_kcal"]), rel=1e-7)
    c_isr = r.coordinate_in_full_response(DELTA)
    assert r.energy_at_clamp(c_isr) * HARTREE_TO_KCAL_MOL == pytest.approx(
        float(ladder["angle clamp at ISR-1 value (harmonic prediction)"]["energy_kcal"]), rel=1e-7)


def test_unweighted_step_ratio(tz, root):
    """The comparison step is the minimum Cartesian-norm vibrational displacement with J.Q = Delta,
    i.e. the same constrained minimisation with the Euclidean metric N^T N in place of K."""
    N, K, J = tz["N"], tz["K"], tz["J_fminus"]
    qe = isr.first_order_response(N.T @ N, J, DELTA).displacement
    e = isr.deformation_energy(K, qe) * HARTREE_TO_KCAL_MOL
    ladder = {x["route"]: x for x in rows(root / "source_data/Figure3/fig2_energy_ladder.csv")}
    assert e == pytest.approx(float(ladder["unweighted Cartesian gradient step (harmonic model only)"]["energy_kcal"]), rel=1e-10)
    e_isr = isr.first_order_response(K, J, DELTA).energy * HARTREE_TO_KCAL_MOL
    assert e / e_isr == pytest.approx(1.417, abs=5e-4)


def test_vertical_ip_cross_response(tz, root):
    s = isr.first_order_response(tz["K"], tz["J_fminus"], DELTA)
    ip_lin = tz["J_ip"] @ s.displacement * 1000          # J_ip is stored in eV per mode amplitude
    tgt = rows(root / "source_data/Figure2/fig1_targets.csv")
    assert ip_lin == pytest.approx(float(tgt[0]["ip_first_order_meV"]), rel=1e-10)
    plus, minus = float(tgt[0]["ip_change_meV"]), float(tgt[1]["ip_change_meV"])
    assert round(abs(plus - minus) / 2, 2) == 12.06       # odd part (QM)
    assert round(abs(ip_lin), 2) == 12.09                 # first-order prediction
    assert round(abs(plus + minus) / 2, 2) == 6.80        # even part


@pytest.mark.parametrize("tag,target", [("scalar_p", 0.010), ("scalar_m", -0.010)])
def test_archived_endpoint_classification_reproduced(root, tag, target):
    """QM endpoint numbers are archived; the predefined closure criteria re-derive the archived verdicts."""
    r = json.loads((root / f"benchmarks/molecular_response/data/stage23/challenges/triazine124_{tag}/s23_result.json").read_text())
    achieved = r["achieved_delta"]["fminus"]
    assert criteria.closed_shell_closure_ok(target, achieved)
    assert criteria.energy_ratio_ok(r["dE_QM_Eh"], r["dE_harm_Eh"])
    assert abs(r["energy_ratio"] - 1) < 2e-3
    assert r["category"] == "CERTIFIED"
    tgt = {float(x["target_e"]): x for x in rows(root / "source_data/Figure2/fig1_targets.csv")}
    assert achieved == pytest.approx(float(tgt[target]["qm_change_e"]), rel=1e-9)


def test_replicate_closures(root):
    rep = rows(root / "source_data/Figure2/fig1_replicates.csv")
    assert len(rep) == 6
    for x in rep:
        assert criteria.closed_shell_closure_ok(float(x["target_e"]), float(x["qm_change_e"]))
        assert abs(float(x["energy_ratio"]) - 1) < 2e-3
