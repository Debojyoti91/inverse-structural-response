"""Second-order stationary roots, response poles, constrained-Hessian classification and bounds."""
import numpy as np
import pytest
from scipy.optimize import minimize

import isr
from isr import second_order as S


def problem(rng, n=5):
    K = rng.uniform(0.2, 2.0, n)
    A = rng.standard_normal((n, n))
    W = 0.3 * (A + A.T)
    b = rng.standard_normal(n)
    return K, W, b


def test_generalized_spectrum_diagonal_and_dense_agree(rng):
    K, W, _ = problem(rng)
    l1, V1 = S.generalized_spectrum(K, W)
    l2, V2 = S.generalized_spectrum(np.diag(K), W)
    assert np.allclose(l1, l2)
    for V in (V1, V2):
        assert np.allclose(V.T @ np.diag(K) @ V, np.eye(len(K)), atol=1e-12)
        assert np.allclose(W @ V, np.diag(K) @ V * l1, atol=1e-10)


def test_every_root_is_stationary_and_satisfies_constraint(rng):
    K, W, b = problem(rng)
    a = S.second_order_analysis(K, W, b, 0.3)
    assert a.roots
    for r in a.roots:
        q, lam = r.displacement, r.multiplier
        assert abs(r.constraint_residual) < 1e-9
        assert np.allclose((np.diag(K) - lam * W) @ q, lam * b, atol=1e-8 * max(1, np.abs(q).max()))


def test_poles_are_inverse_generalized_eigenvalues(rng):
    K, W, b = problem(rng)
    a = S.second_order_analysis(K, W, b, 0.1)
    assert np.allclose(np.sort(a.poles), np.sort(1 / a.Lambda))
    lo, hi = a.principal_interval
    assert lo < 0 < hi


def test_first_order_limit_when_curvature_vanishes(rng):
    K = rng.uniform(0.2, 2.0, 4)
    b = rng.standard_normal(4)
    a = S.second_order_analysis(K, np.zeros((4, 4)), b, 0.25, n_grid=2001)
    assert len(a.roots) == 1
    r = a.production_root()
    assert np.allclose(r.displacement, isr.first_order_response(K, b, 0.25).displacement, atol=1e-10)
    assert r.morse_index == 0


def test_small_target_production_root_approaches_first_order(rng):
    K, W, b = problem(rng)
    t = 1e-4
    r = S.second_order_analysis(K, W, b, t).production_root()
    q1 = isr.first_order_response(K, b, t).displacement
    assert np.linalg.norm(r.displacement - q1) / np.linalg.norm(q1) < 1e-2


def test_production_root_is_a_constrained_local_minimum(rng):
    """The lowest-energy principal-branch root agrees with a direct nonlinear constrained minimisation."""
    K, W, b = problem(rng, 4)
    t = 0.2
    a = S.second_order_analysis(K, W, b, t)
    r = a.production_root()
    assert r.morse_index == 0
    q1 = isr.first_order_response(K, b, t).displacement
    ref = minimize(lambda q: 0.5 * q @ (K * q), q1, jac=lambda q: K * q, method="SLSQP",
                   constraints=[{"type": "eq", "fun": lambda q: b @ q + 0.5 * q @ W @ q - t, "jac": lambda q: b + W @ q}],
                   options={"ftol": 1e-15, "maxiter": 2000})
    assert ref.fun == pytest.approx(r.harmonic_energy, rel=1e-6)


def test_saddle_roots_classified(rng):
    found_saddle = False
    for _ in range(20):
        K, W, b = problem(rng, 4)
        a = S.second_order_analysis(K, 3 * W, b, 0.5, n_grid=4001)
        for r in a.roots:
            H_t = r.morse_index
            if H_t > 0:
                found_saddle = True
    assert found_saddle


def test_pole_margin_and_conditioning_near_singular_branch():
    """A root squeezed against a pole has small pole margin and large condition number."""
    K = np.array([1.0, 1.0])
    W = np.diag([0.0, 2.0])                  # Lambda = 0, 2 -> pole at lambda = 0.5
    b = np.array([1e-3, 1.0])                # nearly all coupling in the curved mode
    a = S.second_order_analysis(K, W, b, 50.0, n_grid=4001)
    near = min(a.roots, key=lambda r: r.pole_margin)
    assert near.pole_margin < 0.1
    assert near.condition_number > 10


def test_no_real_root_case():
    """Strong negative curvature with a large positive target admits no real stationary point on any branch."""
    K = np.array([1.0])
    W = np.array([[-4.0]])
    b = np.array([1.0])
    # dP(q) = q - 2 q^2 has maximum 1/8: target 1 is unreachable
    a = S.second_order_analysis(K, W, b, 1.0, n_grid=4001)
    assert a.roots == [] and a.production_root() is None


def test_quadratic_term_bound(rng):
    K, W, b = problem(rng)
    a = S.second_order_analysis(K, W, b, 0.2)
    for r in a.roots:
        quad = 0.5 * r.displacement @ W @ r.displacement
        assert abs(quad) <= S.quadratic_term_bound(a.Lambda, r.harmonic_energy) * (1 + 1e-10)
