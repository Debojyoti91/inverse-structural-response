"""Multiple-property constraints, selective paired control and rank-deficient gradients (Eqs. (14)-(16))."""
import numpy as np
import pytest
from scipy.optimize import minimize

import isr
from isr.linalg import UncontrollableTargetError


def test_joint_targets_attained_with_minimum_energy(spd, rng):
    n, m = 9, 3
    H = spd(n)
    G = rng.standard_normal((n, m))
    dP = np.array([0.1, -0.05, 0.02])
    s = isr.multi_property_response(H, G, dP)
    assert np.allclose(G.T @ s.displacement, dP, atol=1e-12)
    assert s.energy == pytest.approx(0.5 * s.displacement @ H @ s.displacement, rel=1e-12)
    X = G.T @ np.linalg.solve(H, G)
    assert s.energy == pytest.approx(0.5 * dP @ np.linalg.solve(X, dP), rel=1e-12)
    ref = minimize(lambda q: 0.5 * q @ H @ q, np.zeros(n), jac=lambda q: H @ q, method="SLSQP",
                   constraints=[{"type": "eq", "fun": lambda q: G.T @ q - dP}], options={"ftol": 1e-15, "maxiter": 1000})
    assert np.allclose(s.displacement, ref.x, atol=1e-6)


def test_single_property_limit(spd, rng):
    H = spd(5)
    g = rng.standard_normal(5)
    s = isr.multi_property_response(H, g[:, None], [0.3])
    assert np.allclose(s.displacement, isr.first_order_response(H, g, 0.3).displacement)


def test_selective_cost_factor_eq16(spd, rng):
    """Changing P1 by d while holding P2 fixed costs (d^2 / 2 chi_1) / (1 - cos^2)."""
    H = spd(7)
    g1, g2 = rng.standard_normal(7), rng.standard_normal(7)
    d = 0.2
    s = isr.multi_property_response(H, np.column_stack([g1, g2]), [d, 0.0])
    assert g2 @ s.displacement == pytest.approx(0.0, abs=1e-13)
    single = isr.first_order_response(H, g1, d).energy
    assert s.energy / single == pytest.approx(isr.selective_cost_factor(H, g1, g2), rel=1e-10)
    assert isr.selective_cost_factor(H, g1, g2) >= 1.0


def test_orthogonal_gradients_are_independent(spd, rng):
    H = spd(6)
    g1 = rng.standard_normal(6)
    # construct g2 orthogonal to g1 in the H^-1 metric
    v = rng.standard_normal(6)
    Hi_g1 = np.linalg.solve(H, g1)
    g2 = v - g1 * (v @ Hi_g1) / (g1 @ Hi_g1)
    assert isr.gradient_cosine(H, g1, g2) == pytest.approx(0.0, abs=1e-12)
    assert isr.selective_cost_factor(H, g1, g2) == pytest.approx(1.0)


def test_cost_diverges_as_gradients_become_collinear(spd, rng):
    H = spd(5)
    g1 = rng.standard_normal(5)
    e = rng.standard_normal(5)
    factors = [isr.selective_cost_factor(H, g1, g1 + eps * e) for eps in (1e-1, 1e-2, 1e-3)]
    assert factors[0] < factors[1] < factors[2]
    assert isr.selective_cost_factor(H, g1, 2 * g1) == float("inf")


def test_rank_deficient_gradients_compatible_target(spd, rng):
    H = spd(6)
    g = rng.standard_normal(6)
    G = np.column_stack([g, 2 * g])          # exactly collinear
    s = isr.multi_property_response(H, G, [0.1, 0.2])  # consistent: in the range of X
    assert s.rank == 1
    assert np.allclose(G.T @ s.displacement, [0.1, 0.2], atol=1e-12)
    assert np.allclose(s.displacement, isr.first_order_response(H, g, 0.1).displacement)


def test_rank_deficient_gradients_incompatible_target_raises(spd, rng):
    H = spd(6)
    g = rng.standard_normal(6)
    with pytest.raises(UncontrollableTargetError):
        isr.multi_property_response(H, np.column_stack([g, 2 * g]), [0.1, 0.0])
