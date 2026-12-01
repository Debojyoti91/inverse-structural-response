"""Analytical tests of the first-order scalar inverse map (Eqs. (3)-(6))."""
import numpy as np
import pytest
from scipy.optimize import minimize

import isr
from isr.first_order import minimum_norm_step


def test_target_attainment_and_energy(spd, rng):
    H = spd(7)
    g = rng.standard_normal(7)
    for dP in (0.37, -1.2, 1e-6):
        s = isr.first_order_response(H, g, dP)
        assert g @ s.displacement == pytest.approx(dP, rel=1e-12, abs=1e-18)
        assert s.energy == pytest.approx(0.5 * s.displacement @ H @ s.displacement, rel=1e-12)
        assert s.energy == pytest.approx(dP ** 2 / (2 * s.compliance), rel=1e-12)
        assert s.compliance == pytest.approx(g @ np.linalg.solve(H, g), rel=1e-12)
        assert s.multiplier == pytest.approx(dP / s.compliance)


def test_minimum_energy_against_numerical_constrained_optimizer(spd, rng):
    H = spd(5, cond=30)
    g = rng.standard_normal(5)
    dP = 0.8
    ref = minimize(lambda q: 0.5 * q @ H @ q, np.zeros(5), jac=lambda q: H @ q, method="SLSQP",
                   constraints=[{"type": "eq", "fun": lambda q: g @ q - dP, "jac": lambda q: g}],
                   options={"ftol": 1e-14, "maxiter": 500})
    s = isr.first_order_response(H, g, dP)
    assert np.allclose(s.displacement, ref.x, atol=1e-7)
    assert s.energy == pytest.approx(ref.fun, rel=1e-8)


def test_any_other_feasible_displacement_costs_more(spd, rng):
    H = spd(6)
    g = rng.standard_normal(6)
    s = isr.first_order_response(H, g, 1.0)
    for _ in range(50):
        z = rng.standard_normal(6)
        z -= g * (g @ z) / (g @ g)          # stay on the constraint surface
        q = s.displacement + z
        assert 0.5 * q @ H @ q >= s.energy - 1e-12


def test_compliance_positive_and_scaling(spd, rng):
    H = spd(8)
    g = rng.standard_normal(8)
    chi = isr.compliance(H, g)
    assert chi > 0
    assert isr.compliance(H, 3 * g) == pytest.approx(9 * chi)
    assert isr.compliance(2 * H, g) == pytest.approx(chi / 2)


def test_diagonal_mode_representation_equals_dense(rng):
    K = rng.uniform(0.1, 3.0, 9)
    J = rng.standard_normal(9)
    assert isr.compliance(K, J) == pytest.approx(isr.compliance(np.diag(K), J), rel=1e-13)
    shares = isr.mode_compliance_shares(K, J)
    assert shares.sum() == pytest.approx(1.0)
    assert np.all(shares >= 0)
    assert np.allclose(shares, J ** 2 / K / isr.compliance(K, J))


def test_invariance_under_coordinate_transformation(spd, rng):
    """chi and E_min are scalars: unchanged by any invertible linear change of coordinates q = A y."""
    H = spd(6)
    g = rng.standard_normal(6)
    A = rng.standard_normal((6, 6)) + 3 * np.eye(6)
    Hy, gy = A.T @ H @ A, A.T @ g
    sy = isr.first_order_response(Hy, gy, 0.5)
    sq = isr.first_order_response(H, g, 0.5)
    assert sy.compliance == pytest.approx(sq.compliance, rel=1e-9)
    assert np.allclose(A @ sy.displacement, sq.displacement, atol=1e-10)


def test_unweighted_step_is_never_cheaper(spd, rng):
    H = spd(10, cond=1e3)
    g = rng.standard_normal(10)
    s = isr.first_order_response(H, g, 0.2)
    q_mn = minimum_norm_step(g, 0.2)
    assert g @ q_mn == pytest.approx(0.2)
    assert isr.deformation_energy(H, q_mn) >= s.energy


def test_conjugate_source_correspondence(spd, rng):
    """A source lambda coupled to P gives q = lambda H^-1 g and dP = lambda chi; eliminating lambda gives q*."""
    H = spd(5)
    g = rng.standard_normal(5)
    lam = 0.3
    q = lam * np.linalg.solve(H, g)
    dP = g @ q
    assert dP == pytest.approx(lam * isr.compliance(H, g))
    assert np.allclose(q, isr.first_order_response(H, g, dP).displacement)


def test_reference_gradient_energy_term(spd, rng):
    H = spd(4)
    q = rng.standard_normal(4)
    G0 = rng.standard_normal(4) * 1e-3
    assert isr.energy_with_reference_gradient(H, q, G0) == pytest.approx(0.5 * q @ H @ q + G0 @ q)
