"""Invalid inputs, singular/near-singular matrices, unit conversions, criteria and diagnostics."""
import numpy as np
import pytest

import isr
from isr import criteria, diagnostics, directional, units
from isr.linalg import ISRError, NotPositiveDefiniteError, SPDSolver, UncontrollableTargetError


@pytest.mark.parametrize("H", [np.diag([1.0, 0.0, 2.0]), np.diag([1.0, -0.1, 2.0]), np.array([1.0, -2.0]), np.zeros((3, 3))])
def test_non_positive_definite_rejected(H):
    with pytest.raises(NotPositiveDefiniteError):
        isr.compliance(H, np.ones(np.shape(H)[0]))


def test_near_singular_but_positive_definite_is_solved_stably(spd):
    H = spd(6, cond=1e12)
    g = np.ones(6)
    s = isr.first_order_response(H, g, 1e-3)
    assert g @ s.displacement == pytest.approx(1e-3, rel=1e-6)


def test_min_eigenvalue_policy():
    with pytest.raises(NotPositiveDefiniteError):
        SPDSolver(np.diag([1e-9, 1.0]), min_eigenvalue=1e-7)


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_non_finite_inputs_rejected(bad):
    H = np.eye(3)
    with pytest.raises(ISRError):
        isr.compliance(H, [1.0, bad, 0.0])
    Hb = np.eye(3)
    Hb[1, 1] = bad
    with pytest.raises(ISRError):
        isr.compliance(Hb, [1.0, 0.0, 0.0])
    with pytest.raises(ISRError):
        isr.first_order_response(H, [1.0, 0.0, 0.0], bad)


def test_asymmetric_hessian_rejected_and_tiny_asymmetry_symmetrised():
    A = np.array([[2.0, 0.5], [0.0, 1.0]])
    with pytest.raises(ISRError):
        isr.compliance(A, [1.0, 1.0])
    B = np.array([[2.0, 0.5], [0.5 + 1e-12, 1.0]])
    assert isr.compliance(B, [1.0, 1.0]) == pytest.approx(isr.compliance(0.5 * (B + B.T), [1.0, 1.0]))


def test_dimension_mismatch_and_zero_gradient():
    with pytest.raises(ISRError):
        isr.compliance(np.eye(3), np.ones(4))
    with pytest.raises(UncontrollableTargetError):
        isr.compliance(np.eye(3), np.zeros(3))
    with pytest.raises(ISRError):
        isr.compliance(np.ones((2, 3)), np.ones(2))


def test_unit_conversions_round_trip():
    assert units.hartree_to_kcal_mol(1.0) == pytest.approx(627.509474)
    assert units.kcal_mol_to_hartree(units.hartree_to_kcal_mol(0.3)) == pytest.approx(0.3)
    assert units.ev_to_hartree(units.hartree_to_ev(0.05)) == pytest.approx(0.05)
    assert units.hartree_to_kj_mol(1.0) / units.hartree_to_kcal_mol(1.0) == pytest.approx(units.KCAL_TO_KJ, rel=1e-6)
    assert units.angstrom_to_bohr(units.bohr_to_angstrom(1.7)) == pytest.approx(1.7)
    assert units.bohr_to_angstrom(1.0, codata2018=True) / units.bohr_to_angstrom(1.0) == pytest.approx(1.0, abs=1e-10)
    assert units.mv_per_cm_to_au_field(units.au_field_to_mv_per_cm(0.01)) == pytest.approx(0.01)
    # the archived k_B T(298.15 K) constant differs from CODATA k_B by 2e-6 relative; both are kept (docs/CONVENTIONS.md)
    assert units.kT_hartree(298.15) * units.HARTREE_TO_KCAL_MOL == pytest.approx(units.KT298_KCAL_MOL, rel=5e-6)


def test_compliance_unit_bookkeeping():
    """chi carries property^2 / energy: converting the energy unit of H rescales chi inversely."""
    H = np.diag([0.1, 0.4])
    g = np.array([0.02, 0.01])
    chi_au = isr.compliance(H, g)
    chi_kcal = isr.compliance(H * units.HARTREE_TO_KCAL_MOL, g)
    assert chi_au == pytest.approx(chi_kcal * units.HARTREE_TO_KCAL_MOL)
    # the minimum energy is unit-consistent
    e1 = isr.minimum_energy(0.01, chi_au) * units.HARTREE_TO_KCAL_MOL
    assert e1 == pytest.approx(isr.minimum_energy(0.01, chi_kcal))


def test_closure_and_ksi_criteria():
    assert criteria.closed_shell_closure_ok(0.010, 0.010055)
    assert not criteria.closed_shell_closure_ok(0.010, 0.0109)
    assert criteria.radical_outcome(0.0015) == "pass"
    assert criteria.radical_outcome(-0.005) == "partial"
    assert criteria.radical_outcome(0.0442) == "fail"
    v = criteria.ksi_endpoint_verdict(-5.0, -3.2366, 1.5904, 2.2783)
    assert not v.field_pass and not v.energy_pass and v.field_tolerance == 1.0
    assert criteria.ksi_endpoint_verdict(10.0, 10.33, 2.37, 2.55).field_tolerance == pytest.approx(1.0)
    assert criteria.relative_error_pct(1.0, 0.0) is None


def test_pole_rule_and_confusion_counts():
    assert diagnostics.pole_locality_rule(0.05, 10, 1.0).reasons == ("pole_margin",)
    assert not diagnostics.pole_locality_rule(0.5, 999, 1.5).unsafe
    assert diagnostics.pole_locality_rule(0.5, 1001, 1.6).reasons == ("condition_number", "displacement_ratio")
    with pytest.raises(ValueError):
        diagnostics.pole_locality_rule(np.nan, 1, 1)
    c = diagnostics.confusion_counts([1, 1, 0, 0], [1, 0, 1, 0])
    assert (c["TP"], c["FP"], c["FN"], c["TN"]) == (1, 1, 1, 1)


def test_wilson_interval_31_of_48():
    lo, hi = diagnostics.wilson_interval(31, 48)
    assert round(lo * 100) == 50 and round(hi * 100) == 77      # SI Section S5: 50-77 %


def test_directional_inverse_roots():
    k, k2 = 78.36, -210.7
    for t in (2.0, 6.0):
        s1 = directional.inverse_displacement_first_order(k, t)
        s2 = directional.inverse_displacement_second_order(k, k2, t)
        assert directional.taylor_change(k, s1) == pytest.approx(t)
        assert directional.taylor_change(k, s2, k2) == pytest.approx(t)
        assert s2 > s1  # negative curvature requires a larger translation
    with pytest.raises(ValueError):
        directional.inverse_displacement_second_order(k, k2, 100.0)
