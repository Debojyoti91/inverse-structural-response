"""Electronic compatibility, selectivity penalties and constrained-stationarity tests.

Selectivity penalty (manuscript Eq. 4)
--------------------------------------
For two property gradients ``g_A`` and ``g_B`` with response matrix ``S = G^T H^-1 G``, the least
strain for a change ``d_A`` with ``B`` held at its reference value is ``d_A^2 / (2 (S_AA - S_AB^2/S_BB))``.
Dividing by the unrestricted minimum ``d_A^2 / (2 S_AA)`` gives

    Pi = 1 / (1 - c_AB^2),      c_AB = S_AB / sqrt(S_AA S_BB)            (energy-metric cosine, Eq. 2)

The same squared overlap ``r = c^2`` sets the cost ``1/r`` of driving a change through a restrained
coordinate (Eq. 3). ``Pi`` is invariant to positive rescaling of either gradient and of ``H``.

Constrained stationary points (supplementary text, "Curvature at a stationary geometry")
---------------------------------------------------------------------------------------
At a structure satisfying ``P_j(x*) = p_j`` and ``grad E = sum_j lambda_j grad P_j``, second-order
stability on the constraint surface is governed by the projected Hessian of the Lagrangian

    B = Z^T (Hess E - sum_j lambda_j Hess P_j) Z

with ``Z`` an orthonormal basis of internal displacements tangent to all constraints. The archived
selectivity campaign (paired_selectivity_constrained_minima, ``fc_hessian.py``) assembled ``B`` by
finite differences along an orthonormal tangent basis and classified the structure as a local
minimum when the lowest eigenvalue exceeded ``3 u`` and as a saddle when it fell below ``-3 u``,
with ``u`` the largest of five numerical-resolution estimates and a floor of 2e-5 hartree/bohr^2.
This module reproduces that algebra; it performs no electronic-structure calculation.

Sign convention: ``L = E - sum_j lambda_j P_j`` (the archived convention). A constraint therefore
contributes ``-lambda_j * (v^T Hess P_j v)`` to the curvature along a unit tangent vector ``v``.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .linalg import ISRError, as_finite_array
from .multiproperty import compliance_matrix

#: Archived classification factor and resolution floor (fc_common.H["unc_factor"], H["unc_floor"]).
CLASSIFICATION_FACTOR = 3.0
RESOLUTION_FLOOR = 2.0e-5  # hartree/bohr^2

LOCAL_MINIMUM = "VERIFIED_CONSTRAINED_LOCAL_MINIMUM"
SADDLE = "CONSTRAINED_SADDLE_POINT"
UNRESOLVED = "NUMERICALLY_UNRESOLVED"


# --------------------------------------------------------------------------- penalties and overlaps
def energy_metric_cosine(H, g_a, g_b) -> float:
    """Signed cosine ``c(a, b) = a^T H^-1 b / sqrt((a^T H^-1 a)(b^T H^-1 b))`` (manuscript Eq. 2 / Eq. S4)."""
    S = compliance_matrix(H, np.column_stack([as_finite_array(g_a, "g_a", 1), as_finite_array(g_b, "g_b", 1)]))
    if S[0, 0] <= 0 or S[1, 1] <= 0:
        raise ISRError("zero single-property susceptibility")
    return float(S[0, 1] / np.sqrt(S[0, 0] * S[1, 1]))


def selectivity_penalty_from_cosine(c: float) -> float:
    """``Pi = 1/(1 - c^2)``; ``inf`` when ``|c| = 1`` (the change is unattainable at fixed B to first order)."""
    c = float(c)
    if not np.isfinite(c) or abs(c) > 1.0 + 1e-12:
        raise ISRError(f"cosine must lie in [-1, 1], got {c}")
    d = 1.0 - c * c
    return float("inf") if d <= 0 else 1.0 / d


def selectivity_penalty(H, g_changed, g_held) -> float:
    """Strain ratio for changing one property while holding another fixed (Eq. 4)."""
    return selectivity_penalty_from_cosine(energy_metric_cosine(H, g_changed, g_held))


def retained_susceptibility_fraction(H, g_changed, g_held) -> float:
    """``1 - c^2``: fraction of the single-property susceptibility left when the second property is held."""
    c = energy_metric_cosine(H, g_changed, g_held)
    return 1.0 - c * c


def induced_change(H, g_changed, g_held, d_changed: float) -> float:
    """Change in the held property ``d_A S_AB / S_AA`` produced by the least-strain displacement for ``d_A`` alone."""
    S = compliance_matrix(H, np.column_stack([g_changed, g_held]))
    return float(d_changed * S[0, 1] / S[0, 0])


def residual_gradient(H, g_changed, g_held) -> np.ndarray:
    """Gradient available to the primary response when the second property is fixed: ``g_A - (S_AB/S_BB) g_B``."""
    S = compliance_matrix(H, np.column_stack([g_changed, g_held]))
    return np.asarray(g_changed, float) - (S[0, 1] / S[1, 1]) * np.asarray(g_held, float)


def cross_term_mode_contributions(K, J_a, J_b) -> np.ndarray:
    """Signed normal-mode contributions ``J_a,i J_b,i / K_i`` to the cross term ``S_AB`` (cancellations retained)."""
    K = as_finite_array(K, "K", 1)
    if np.any(K <= 0):
        raise ISRError("non-positive force constant")
    return as_finite_array(J_a, "J_a", 1) * as_finite_array(J_b, "J_b", 1) / K


def cartesian_cosine(g_a, g_b) -> float:
    """Unweighted Euclidean cosine of two gradients (used only as a comparison with the energy metric)."""
    a = as_finite_array(g_a, "g_a", 1)
    b = as_finite_array(g_b, "g_b", 1)
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def strain_ratio_excess(predicted: float, observed: float) -> float:
    """Relative excess ``predicted/observed - 1`` (the 1.5 % and 8.4 % entries of table S2B)."""
    return float(predicted) / float(observed) - 1.0


def frontier_decomposition(dH: float, dL: float, dI: float) -> dict:
    """Decompose frontier-level changes (supplementary text, "Frontier levels and selective displacements").

    ``G = eps_L - eps_H``, ``M = (eps_H + eps_L)/2``, ``D = I + eps_H``; for any two geometries
    ``dG = 2 (dI + dM - dD)``. Inputs and outputs share one energy unit.
    """
    dG = dL - dH
    dM = 0.5 * (dH + dL)
    dD = dI + dH
    return {"dG": dG, "dM": dM, "dD": dD, "identity_residual": dG - 2.0 * (dI + dM - dD)}


# --------------------------------------------------------------------------- constrained stationarity
def tangent_basis(A, Z=None, rank_rtol: float = 1e-8) -> np.ndarray:
    """Orthonormal tangent directions to the constraints.

    ``A`` holds constraint gradients as rows (in the coordinates of ``Z`` if given, else Cartesian).
    If ``Z`` (orthonormal columns spanning the allowed internal space) is supplied, the result is
    ``Z @ T`` with ``T`` the right null space of ``A @ Z``; this is the archived construction.
    """
    A = as_finite_array(A, "A", (1, 2))
    if A.ndim == 1:
        A = A[None, :]
    Az = A @ Z if Z is not None else A
    _, s, vt = np.linalg.svd(Az, full_matrices=True)
    m = A.shape[0]
    if s.size < m or np.sum(s > rank_rtol * s[0]) < m:
        raise ISRError("constraint Jacobian is rank deficient on the allowed space")
    T = vt[m:].T
    return Z @ T if Z is not None else T


def projected_lagrangian_hessian(HE, property_hessians, multipliers, symmetrize: bool = True) -> np.ndarray:
    """``B = HE - sum_j lambda_j HP_j`` for matrices already expressed in a tangent basis."""
    HE = as_finite_array(HE, "HE", 2)
    if len(property_hessians) != len(multipliers):
        raise ISRError("one multiplier per property Hessian is required")
    B = HE.copy()
    for Hp, lam in zip(property_hessians, multipliers):
        B = B - float(lam) * as_finite_array(Hp, "property Hessian", 2)
    return 0.5 * (B + B.T) if symmetrize else B


def lagrangian_curvature_terms(v, HE, property_hessians, multipliers) -> dict:
    """Directional contributions along a unit tangent vector ``v`` (table S2F).

    Returns the energy curvature, each property curvature, each signed contribution
    ``-lambda_j v^T HP_j v`` and their sum.
    """
    v = as_finite_array(v, "v", 1)
    kE = float(v @ as_finite_array(HE, "HE", 2) @ v)
    kP = [float(v @ as_finite_array(Hp, "HP", 2) @ v) for Hp in property_hessians]
    contrib = [-float(l) * k for l, k in zip(multipliers, kP)]
    return {"energy": kE, "property_curvatures": kP, "contributions": contrib, "total": kE + sum(contrib)}


def spectral_asymmetry_bound(HE_raw, HP_raw=(), multipliers=()) -> float:
    """``||(HE - HE^T)/2||_2 + sum_j |lambda_j| ||(HP_j - HP_j^T)/2||_2`` for gradient-based FD blocks."""
    HE_raw = as_finite_array(HE_raw, "HE_raw", 2)
    b = float(np.linalg.norm(0.5 * (HE_raw - HE_raw.T), 2))
    for Hp, lam in zip(HP_raw, multipliers):
        Hp = as_finite_array(Hp, "HP_raw", 2)
        b += abs(float(lam)) * float(np.linalg.norm(0.5 * (Hp - Hp.T), 2))
    return b


def curvature_resolution(step_spread: float, assembled_vs_direct: float, gradient_vs_value: float,
                         asymmetry_bound: float, floor: float = RESOLUTION_FLOOR) -> float:
    """Numerical resolution ``u`` of the lowest constrained curvature (largest of the five archived estimates)."""
    return float(max(step_spread, assembled_vs_direct, gradient_vs_value, asymmetry_bound, floor))


@dataclass(frozen=True)
class StationaryPointClass:
    classification: str
    lowest_curvature: float
    resolution: float
    negative_count: int
    margin_in_resolution_units: float
    eigenvalues: np.ndarray = field(repr=False)


def classify_constrained_stationary_point(B_or_eigenvalues, resolution: float,
                                          factor: float = CLASSIFICATION_FACTOR, gates_passed: bool = True,
                                          negative_threshold: float | None = None) -> StationaryPointClass:
    """Apply the archived ``3 u`` rule to the projected Lagrangian spectrum.

    ``B_or_eigenvalues`` is either the projected matrix or its eigenvalues. ``gates_passed`` carries
    the archived numerical gates (stencil, asymmetry, Jacobian rank, tangency); if any failed the
    result is ``NUMERICALLY_UNRESOLVED`` irrespective of the spectrum. ``negative_count`` counts
    eigenvalues below ``-factor * resolution`` (or below ``negative_threshold`` if given).
    """
    a = as_finite_array(B_or_eigenvalues, "B", (1, 2))
    w = np.linalg.eigvalsh(0.5 * (a + a.T)) if a.ndim == 2 else np.sort(a)
    u = float(resolution)
    if u <= 0:
        raise ISRError("resolution must be positive")
    lo = float(w[0])
    thr = -factor * u if negative_threshold is None else float(negative_threshold)
    neg = int(np.sum(w < thr))
    if not gates_passed:
        cls = UNRESOLVED
    elif lo > factor * u:
        cls = LOCAL_MINIMUM
    elif lo < -factor * u:
        cls = SADDLE
    else:
        cls = UNRESOLVED
    return StationaryPointClass(cls, lo, u, neg, abs(lo) / u, w)


def kkt_projected_gradient(grad_E, A, Z=None) -> dict:
    """Least-squares multipliers and the residual Lagrangian gradient at a candidate stationary point.

    ``grad_E`` and the rows of ``A`` are Cartesian gradients; ``Z`` (optional) restricts them to the
    allowed internal space as in the archived re-check (``gz = Z^T grad_E``, ``Az = A Z``).
    """
    gE = as_finite_array(grad_E, "grad_E", 1)
    A = as_finite_array(A, "A", (1, 2))
    if A.ndim == 1:
        A = A[None, :]
    gz = Z.T @ gE if Z is not None else gE
    Az = A @ Z if Z is not None else A
    lam = np.linalg.lstsq(Az.T, gz, rcond=None)[0]
    gl = gz - Az.T @ lam
    return {"multipliers": lam, "residual": gl, "rms": float(np.sqrt(np.mean(gl ** 2))), "max": float(np.max(np.abs(gl)))}


def stationarity_gap_estimate(tangent_gradient, B) -> float:
    """Second-order energy that a residual tangential gradient could still release: ``g^T B^-1 g / 2`` (B > 0)."""
    g = as_finite_array(tangent_gradient, "tangent_gradient", 1)
    B = as_finite_array(B, "B", 2)
    if np.linalg.eigvalsh(0.5 * (B + B.T)).min() <= 0:
        return float("nan")
    return 0.5 * float(g @ np.linalg.solve(B, g))


def strain_ratio_bound_at_saddle(paired_strain: float, single_strain_at_minimum: float) -> float:
    """Upper bound on the minimum paired/single strain ratio from a feasible (saddle) paired structure."""
    if single_strain_at_minimum <= 0:
        raise ISRError("denominator strain must be positive")
    return float(paired_strain) / float(single_strain_at_minimum)
