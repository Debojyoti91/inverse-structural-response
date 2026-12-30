"""Unit tests for the v2 modules (synthetic data only; no archived inputs)."""
import numpy as np
import pytest

import isr
from isr import matrix_free as MF
from isr import observables as OB
from isr import selectivity as S
from isr import spectroscopy as SP
from isr import transfer as T
from isr.linalg import ISRError


def spd(rng, n, cond=50.0):
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    return (Q * np.geomspace(1, cond, n)) @ Q.T


def test_penalty_identity_and_invariance(rng):
    H = spd(rng, 10)
    a, b = rng.standard_normal(10), rng.standard_normal(10)
    c = S.energy_metric_cosine(H, a, b)
    E1 = isr.first_order_response(H, a, 0.2).energy
    E2 = isr.multi_property_response(H, np.column_stack([a, b]), [0.2, 0.0]).energy
    assert E2 / E1 == pytest.approx(1 / (1 - c * c), rel=1e-10)
    assert S.selectivity_penalty(3.0 * H, 5 * a, -2 * b) == pytest.approx(S.selectivity_penalty(H, a, b), rel=1e-12)
    assert S.retained_susceptibility_fraction(H, a, b) == pytest.approx(1 - c * c)
    assert S.selectivity_penalty_from_cosine(1.0) == float("inf")
    with pytest.raises(ISRError):
        S.selectivity_penalty_from_cosine(1.5)


def test_residual_gradient_and_induced_change(rng):
    H = spd(rng, 8)
    a, b = rng.standard_normal(8), rng.standard_normal(8)
    r = S.residual_gradient(H, a, b)
    assert abs(r @ np.linalg.solve(H, b)) < 1e-10
    q = isr.first_order_response(H, a, 0.1).displacement
    assert S.induced_change(H, a, b, 0.1) == pytest.approx(b @ q, rel=1e-10)


def test_cross_term_mode_contributions_sum():
    K = np.array([1.0, 2.0, 4.0])
    Ja, Jb = np.array([1.0, -1.0, 2.0]), np.array([0.5, 1.0, -1.0])
    assert S.cross_term_mode_contributions(K, Ja, Jb).sum() == pytest.approx(np.sum(Ja * Jb / K))


def test_frontier_identity():
    d = S.frontier_decomposition(dH=0.00848, dL=0.10848, dI=0.0)
    assert d["identity_residual"] == pytest.approx(0.0, abs=1e-15)
    assert d["dM"] == pytest.approx(0.05848)


def test_tangent_basis_and_kkt(rng):
    n = 9
    A = rng.standard_normal((2, n))
    T_ = S.tangent_basis(A)
    assert T_.shape == (n, n - 2)
    assert np.abs(A @ T_).max() < 1e-12
    assert np.allclose(T_.T @ T_, np.eye(n - 2), atol=1e-12)
    lam = np.array([0.3, -0.7])
    k = S.kkt_projected_gradient(A.T @ lam, A)
    assert np.allclose(k["multipliers"], lam) and k["max"] < 1e-12
    with pytest.raises(ISRError):
        S.tangent_basis(np.vstack([A[0], 2 * A[0]]))


def test_classification_rule():
    u = 2e-4
    assert S.classify_constrained_stationary_point([7e-4, 1.0], u).classification == S.LOCAL_MINIMUM
    r = S.classify_constrained_stationary_point([-5.62e-3, 2.3e-3, 1.0], u)
    assert r.classification == S.SADDLE and r.negative_count == 1
    assert S.classify_constrained_stationary_point([5e-4, 1.0], u).classification == S.UNRESOLVED
    assert S.classify_constrained_stationary_point([1.0, 2.0], u, gates_passed=False).classification == S.UNRESOLVED
    assert S.curvature_resolution(1e-6, 1e-6, 1e-6, 1e-6) == S.RESOLUTION_FLOOR


def test_lagrangian_terms_sum_to_rayleigh(rng):
    HE, HG, HI = spd(rng, 6), spd(rng, 6) - 3 * np.eye(6), spd(rng, 6)
    B = S.projected_lagrangian_hessian(HE, [HG, HI], [0.05, -0.12])
    w, V = np.linalg.eigh(B)
    t = S.lagrangian_curvature_terms(V[:, 0], HE, [HG, HI], [0.05, -0.12])
    assert t["total"] == pytest.approx(w[0], rel=1e-12)


def test_spectral_asymmetry_bound(rng):
    M = rng.standard_normal((5, 5))
    assert S.spectral_asymmetry_bound(M + M.T) == pytest.approx(0.0, abs=1e-14)
    assert S.spectral_asymmetry_bound(M, [M], [2.0]) == pytest.approx(3 * np.linalg.norm(0.5 * (M - M.T), 2))


def test_cg_matches_dense_and_snapshots(rng):
    H = spd(rng, 30, cond=200)
    g = rng.standard_normal(30)
    res = MF.conjugate_gradient(lambda v: H @ v, g, levels=(1e-2, 1e-6, 1e-10), maxiter=300)
    assert res.converged and set(res.snapshots) == {1e-2, 1e-6, 1e-10}
    assert np.allclose(res.solution, np.linalg.solve(H, g), rtol=1e-8, atol=1e-10)
    its = [res.snapshots[l].iteration for l in (1e-2, 1e-6, 1e-10)]
    assert its == sorted(its) and res.n_products == res.iterations
    resj = MF.conjugate_gradient(lambda v: H @ v, g, levels=(1e-10,), preconditioner=np.diag(H), maxiter=300)
    assert np.allclose(resj.solution, res.solution, rtol=1e-7, atol=1e-9)
    with pytest.raises(ISRError):
        MF.conjugate_gradient(lambda v: -v, g)


def test_fd_hvp_exact_for_quadratic(rng):
    H = spd(rng, 6)
    grad = lambda x: H @ x
    v = rng.standard_normal(6)
    assert np.allclose(MF.finite_difference_hvp(grad, np.zeros(6), v), H @ v, rtol=1e-10)
    assert np.allclose(MF.dense_finite_difference_hessian(grad, rng.standard_normal(6)), H, rtol=1e-9)


def test_normalisation_and_force_imbalance(rng):
    H = spd(rng, 8)
    g = rng.standard_normal(8)
    u = np.linalg.solve(H, g) + 1e-3 * rng.standard_normal(8)
    q = MF.normalize_to_target(u, g, 0.05)
    assert g @ q == pytest.approx(0.05)
    rho = H @ u - g
    assert np.allclose(MF.force_imbalance(lambda x: H @ x, u, g, 0.05), 0.05 * rho / (g @ u))


def test_secant_closure_linear_and_nonlinear():
    step = np.array([1.0, 0.0])
    r = MF.secant_closure(lambda s: 0.8 * s[0] + 0.05 * s[0] ** 2, step, 1.0, 2e-3)
    assert r["converged"] and r["closures"] <= 4


def test_rigid_body_projector_removes_translation(rng):
    x = rng.standard_normal((5, 3))
    P = MF.rigid_body_projector(x)
    t = np.tile([1.0, 0, 0], 5)
    assert np.abs(P @ t).max() < 1e-12
    assert np.linalg.matrix_rank(P) == 15 - 6


def test_transfer_eq5(rng):
    H = spd(rng, 12)
    a, b = rng.standard_normal(12), rng.standard_normal(12)
    t = T.transfer_terms(H, a, b)
    q = isr.first_order_response(H, a, 1.0).displacement
    assert b @ q == pytest.approx(t["recovered_fraction"], rel=1e-10)
    assert T.recovered_fraction(H, a, a) == pytest.approx(1.0)
    assert t["rescaling_penalty"] == pytest.approx(1 / t["cosine_H"] ** 2)
    assert T.slope_fraction(a, b, q) == pytest.approx(b @ q / (a @ q))


def test_poisson_sticks_single_mode():
    sticks, act = SP.poisson_sticks([0.2], [0.5], nmax=6, emax=2.0)
    I = np.array([s[1] for s in sticks])
    assert I[0] == pytest.approx(np.exp(-0.5)) and I[1] / I[0] == pytest.approx(0.5)
    # untruncated first moment -> lambda = S hbar omega
    assert SP.stick_first_moment(sticks) == pytest.approx(0.5 * 0.2, rel=1e-3)


def test_mode_relaxation_units():
    K = np.array([0.01])
    J = np.array([0.1])
    r = SP.mode_relaxation(K, J)
    assert r["lambda_ev"][0] == pytest.approx(0.1 ** 2 / 0.01 / (2 * SP.HARTREE_TO_EV))
    assert r["huang_rhys"][0] == pytest.approx(r["lambda_ev"][0] / r["hbar_omega_ev"][0])


def test_trace_first_moment_symmetric_band():
    E = np.linspace(0, 1, 2001)
    y = np.exp(-((E - 0.3) / 0.02) ** 2)
    assert SP.trace_first_moment(E, y, 0.0, 0.0, 1.0) == pytest.approx(0.3, rel=1e-6)


def test_observables(rng):
    assert OB.bond_axis_field(0.01, 0.0, [0, 0, 0], [0, 0, 2.0], to_mv_per_cm=False) == pytest.approx(0.005)
    H = spd(rng, 7)
    g = rng.standard_normal(7)
    assert OB.shortest_cartesian_strain_ratio(H, g) >= 1.0 - 1e-12
    assert OB.shortest_cartesian_strain_ratio(np.eye(7), g) == pytest.approx(1.0)
    assert OB.thermal_property_rms(4.0, 1.0) == pytest.approx(2.0)
