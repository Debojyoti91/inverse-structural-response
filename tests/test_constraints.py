"""Structural constraints, relaxed-coordinate compliance and coordinate retention (Eq. (7))."""
import numpy as np
import pytest
from scipy.optimize import minimize

import isr
from isr import constraints as C


def slsqp(H, cons, n):
    r = minimize(lambda q: 0.5 * q @ H @ q, np.zeros(n), jac=lambda q: H @ q, method="SLSQP",
                 constraints=cons, options={"ftol": 1e-15, "maxiter": 1000})
    assert r.success
    return r.x


def test_linear_constraints_match_numerical_optimum(spd, rng):
    n = 8
    H = spd(n)
    g = rng.standard_normal(n)
    Cm = rng.standard_normal((3, n))
    sol = C.constrained_response(H, g, Cm)
    q = sol.displacement(0.5)
    assert np.allclose(Cm @ q, 0, atol=1e-12)
    assert g @ q == pytest.approx(0.5)
    ref = slsqp(H, [{"type": "eq", "fun": lambda q: g @ q - 0.5}, {"type": "eq", "fun": lambda q: Cm @ q}], n)
    assert np.allclose(q, ref, atol=1e-6)


def test_constraints_never_increase_compliance(spd, rng):
    H = spd(10)
    g = rng.standard_normal(10)
    chi = isr.compliance(H, g)
    prev = chi
    for k in range(1, 6):
        chi_k = C.constrained_response(H, g, rng.standard_normal((k, 10)) if k else None).compliance
        assert chi_k <= chi + 1e-12
    # nested constraints decrease monotonically
    Cm = rng.standard_normal((5, 10))
    for k in range(1, 6):
        chi_k = C.constrained_response(H, g, Cm[:k]).compliance
        assert chi_k <= prev + 1e-12
        prev = chi_k


def test_fixed_coordinates_equal_submatrix_solution(spd, rng):
    """Fixing displacement components exactly equals solving on the remaining block (probe-fixed KSI construction)."""
    n = 9
    H = spd(n)
    g = rng.standard_normal(n)
    fixed = [0, 1, 2, 7]
    free = [i for i in range(n) if i not in fixed]
    sol = C.constrained_response(H, g, C.fixed_coordinate_rows(fixed, n))
    assert sol.compliance == pytest.approx(isr.compliance(H[np.ix_(free, free)], g[free]), rel=1e-12)
    assert np.allclose(sol.unit_response[fixed], 0, atol=1e-14)


def test_rank_deficient_constraint_rows_are_handled(spd, rng):
    H = spd(6)
    g = rng.standard_normal(6)
    c = rng.standard_normal(6)
    a = C.constrained_response(H, g, np.vstack([c, 2 * c, -c])).compliance
    b = C.constrained_response(H, g, c[None, :]).compliance
    assert a == pytest.approx(b, rel=1e-12)


def test_retention_relaxed_clamp_relations(spd, rng):
    n = 7
    H = spd(n)
    g = rng.standard_normal(n)
    u = rng.standard_normal(n)
    r = C.coordinate_retention(H, g, u)
    assert 0 <= r.retention <= 1
    target = 0.01
    full = isr.first_order_response(H, g, target)
    # coordinate value in the full response
    c_full = u @ full.displacement
    assert r.coordinate_in_full_response(target) == pytest.approx(c_full)
    # clamping at that value and relaxing retains the fraction r of the target
    assert r.property_change_at_clamp(c_full) == pytest.approx(r.retention * target)
    # the relaxed clamp displacement is the constrained minimum for fixed c
    c = r.clamp_for_full_target(target)
    q = r.relaxed_displacement(H, u, c)
    assert u @ q == pytest.approx(c)
    ref = slsqp(H, [{"type": "eq", "fun": lambda q: u @ q - c}], n)
    assert np.allclose(q, ref, atol=1e-6)
    assert g @ q == pytest.approx(target)
    # energy of reaching the full target through the clamp is E_min / r
    assert r.energy_at_clamp(c) == pytest.approx(full.energy / r.retention)


def test_retention_is_one_when_coordinate_is_the_isr_direction(spd, rng):
    H = spd(5)
    g = rng.standard_normal(5)
    assert C.coordinate_retention(H, g, g).retention == pytest.approx(1.0)   # u = g clamps the property itself


def test_analytic_angle_gradient_matches_finite_difference(rng):
    x = rng.standard_normal((4, 3))
    a = C.angle_gradient(x, 0, 1, 2)
    num = np.zeros(12)
    h = 1e-6
    for i in range(12):
        xp, xm = x.ravel().copy(), x.ravel().copy()
        xp[i] += h
        xm[i] -= h
        num[i] = (C.angle_value(xp.reshape(4, 3), 0, 1, 2) - C.angle_value(xm.reshape(4, 3), 0, 1, 2)) / (2 * h)
    assert np.allclose(a, num, atol=1e-8)


def test_distance_gradient(rng):
    x = rng.standard_normal((3, 3))
    d = C.distance_gradient(x, 0, 2)
    e = (x[0] - x[2]) / np.linalg.norm(x[0] - x[2])
    assert np.allclose(d.reshape(3, 3)[0], e) and np.allclose(d.reshape(3, 3)[2], -e)
    assert C.distance_gradient(x, 0, 2, active_atoms=[0, 2]).shape == (6,)


def test_ranking_by_retention(spd, rng):
    H = spd(6)
    g = rng.standard_normal(6)
    rows = {"a": rng.standard_normal(6), "b": g + 0.01 * rng.standard_normal(6), "c": rng.standard_normal(6)}
    ranked = C.rank_coordinates_by_retention(H, g, rows)
    assert ranked[0][0] == "b"
    assert [v for _, v in ranked] == sorted([v for _, v in ranked], reverse=True)
