"""Coordinate transformations, normal modes, translation/rotation projection and symmetry selection."""
import numpy as np
import pytest

import isr
from isr import constraints as C
from isr import modes as M


def water_like():
    x = np.array([[0.0, 0.0, 0.0], [1.8, 0.0, 0.0], [-0.45, 1.75, 0.0]])
    m = np.array([16.0, 1.0, 1.0])
    return x, m


def pair_potential_hessian(x, k=0.5):
    """Hessian of sum_ij k/2 (|xi-xj| - r0)^2 at r = r0 (rotationally invariant by construction)."""
    n = len(x)
    H = np.zeros((3 * n, 3 * n))
    for i in range(n):
        for j in range(i + 1, n):
            e = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j])
            B = k * np.outer(e, e)
            for a, b, s in ((i, i, 1), (j, j, 1), (i, j, -1), (j, i, -1)):
                H[3 * a:3 * a + 3, 3 * b:3 * b + 3] += s * B
    return H


def test_translation_rotation_basis_dimensions():
    x, m = water_like()
    assert M.translation_rotation_basis(x, m).shape == (9, 6)
    lin = np.array([[0, 0, 0], [0, 0, 1.2], [0, 0, 2.4]], float)
    assert M.translation_rotation_basis(lin, np.ones(3)).shape == (9, 5)


def test_normal_modes_mass_orthonormal_and_vibrational():
    x, m = water_like()
    nm = M.normal_modes(pair_potential_hessian(x), x, m)
    assert nm.modes.shape == (9, 3)
    assert M.mass_orthonormality_error(nm.modes, m) < 1e-12
    T = M.translation_rotation_basis(x, m)
    assert np.abs(T.T @ nm.mass_weighted).max() < 1e-10   # no rigid-body content
    assert np.all(nm.force_constants > 0)


def test_mode_space_round_trip_and_gradient_transformation(rng):
    x, m = water_like()
    nm = M.normal_modes(pair_potential_hessian(x), x, m)
    Q = rng.standard_normal(3)
    dx = nm.to_cartesian(Q)
    assert np.allclose(nm.from_cartesian(dx), Q)
    g = rng.standard_normal(9)
    # property change is coordinate-independent: g.dx == J.Q
    assert g @ dx == pytest.approx(nm.to_mode_space(g) @ Q)


def test_mode_space_and_projected_cartesian_compliance_agree(rng):
    """chi from (K, J) equals chi from the projected mass-weighted Hessian restricted to vibrations."""
    x, m = water_like()
    H = pair_potential_hessian(x)
    nm = M.normal_modes(H, x, m)
    g = rng.standard_normal(9)
    J = nm.to_mode_space(g)
    L = nm.mass_weighted
    Hm = (H / np.sqrt(np.repeat(m, 3))[:, None]) / np.sqrt(np.repeat(m, 3))[None, :]
    gm = g / np.sqrt(np.repeat(m, 3))
    assert isr.compliance(nm.force_constants, J) == pytest.approx(isr.compliance(L.T @ Hm @ L, L.T @ gm), rel=1e-10)


def test_wavenumber_conversion():
    from isr.units import wavenumber_from_force_constant
    assert wavenumber_from_force_constant(1.0) == pytest.approx(5140.487143715828)
    assert wavenumber_from_force_constant(-1.0) < 0


def test_symmetry_forbidden_modes_carry_no_compliance(rng):
    """For an invariant observable, couplings to antisymmetric modes vanish and the ISR displacement
    stays in the symmetric subspace (exact first-order selection rule)."""
    n_even, n_odd = 4, 3
    K = rng.uniform(0.05, 1.0, n_even + n_odd)
    parity = np.array([1] * n_even + [-1] * n_odd, float)
    J = np.where(parity > 0, rng.standard_normal(n_even + n_odd), 0.0)
    K[n_even:] = 1e-3  # make the forbidden modes the softest
    shares = isr.mode_compliance_shares(K, J)
    assert shares[parity < 0].sum() == 0.0
    s = isr.first_order_response(K, J, 0.1)
    assert np.all(s.displacement[parity < 0] == 0.0)
    chi_r, u_r = C.symmetry_restricted_response(K, J, parity, keep=+1)
    assert chi_r == pytest.approx(s.compliance)
    assert np.allclose(u_r * 0.1, s.displacement)


def test_plane_reflection_parity_of_planar_modes():
    x = np.array([[0, 0, 0], [1.5, 0, 0], [0, 1.5, 0], [1.4, 1.6, 0]], float)
    m = np.array([12.0, 14.0, 16.0, 1.0])
    _, reflect = M.plane_reflection(x)
    H = pair_potential_hessian(x)
    H[2::3, 2::3] += np.diag([0.11, 0.23, 0.37, 0.53])   # distinct out-of-plane stiffness; commutes with the reflection
    nm = M.normal_modes(H, x, m)
    par = C.symmetry_parity(nm.modes, M.mass_vector(m), reflect)
    assert np.all(np.abs(np.abs(par) - 1) < 1e-8)
