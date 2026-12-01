"""First-order scalar inverse structural response (main-text Eqs. (3)-(7)).

For a positive-definite Hessian ``H`` on the active vibrational subspace and the gradient ``g`` of
an electronic property ``P`` at a stationary reference, the minimum of the harmonic energy
``E(q) = q^T H q / 2`` subject to the linearised constraint ``g^T q = dP`` is

    chi    = g^T H^-1 g                    (property-specific compliance, Eq. (5))
    q*     = H^-1 g dP / chi               (Eq. (4))
    E_min  = dP^2 / (2 chi)                (Eq. (5))

The Lagrange multiplier of the constraint is ``lambda = dP / chi``; equivalently a formal
conjugate source ``lambda`` coupled to ``P`` generates ``q = lambda H^-1 g`` and ``dP = lambda chi``.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .linalg import ISRError, UncontrollableTargetError, as_finite_array, as_solver

#: Compliance values at or below this are treated as an uncontrollable property (KSI convention).
CHI_FLOOR = 1e-15


@dataclass(frozen=True)
class FirstOrderSolution:
    """Result of a first-order scalar inverse calculation (all in the units of the inputs)."""

    displacement: np.ndarray
    compliance: float
    target: float
    energy: float
    multiplier: float
    unit_response: np.ndarray

    @property
    def predicted_change(self) -> float:
        """Linear property change ``g^T q`` (equals ``target`` by construction)."""
        return float(self.compliance * self.multiplier)


def compliance(H, g) -> float:
    """Property-specific compliance ``chi = g^T H^-1 g`` (> 0 for positive-definite ``H``)."""
    solver = as_solver(H)
    g = as_finite_array(g, "g", 1)
    chi = float(g @ solver.solve(g))
    if chi <= CHI_FLOOR:
        raise UncontrollableTargetError(f"compliance {chi:.3e} <= {CHI_FLOOR:.0e}: property is not coupled to the active coordinates")
    return chi


def unit_response(H, g) -> tuple[float, np.ndarray]:
    """Return ``(chi, u)`` with ``u = H^-1 g / chi``, the displacement per unit property change."""
    solver = as_solver(H)
    g = as_finite_array(g, "g", 1)
    v = solver.solve(g)
    chi = float(g @ v)
    if chi <= CHI_FLOOR:
        raise UncontrollableTargetError(f"compliance {chi:.3e} <= {CHI_FLOOR:.0e}")
    return chi, v / chi


def first_order_response(H, g, target: float) -> FirstOrderSolution:
    """Minimum-harmonic-energy displacement realising the linear property change ``target``."""
    if not np.isfinite(target):
        raise ISRError("target must be finite")
    chi, u = unit_response(H, g)
    q = target * u
    return FirstOrderSolution(displacement=q, compliance=chi, target=float(target),
                              energy=target * target / (2.0 * chi), multiplier=target / chi, unit_response=u)


def deformation_energy(H, q) -> float:
    """Harmonic deformation energy ``q^T H q / 2``."""
    return 0.5 * as_solver(H).quad(as_finite_array(q, "q", 1))


def minimum_energy(target: float, chi: float) -> float:
    """``dP^2 / (2 chi)``."""
    if not chi > 0:
        raise ISRError("compliance must be positive")
    return target * target / (2.0 * chi)


def energy_with_reference_gradient(H, q, reference_gradient) -> float:
    """``q^T H q / 2 + G0^T q``: harmonic energy including a residual reference gradient ``G0``.

    The KSI cluster reference was converged to a finite gradient (max 6.6e-6 Eh/bohr); its
    predicted energies include this small linear term (Methods 4.13).
    """
    q = as_finite_array(q, "q", 1)
    return deformation_energy(H, q) + float(as_finite_array(reference_gradient, "reference_gradient", 1) @ q)


def mode_compliance_shares(K, J) -> np.ndarray:
    """Normal-mode decomposition of compliance (Eq. (6)): ``share_i = (J_i^2 / K_i) / chi``.

    ``K`` are mass-weighted normal-mode force constants and ``J`` the property gradient in the same
    mode coordinates. Shares are non-negative and sum to one.
    """
    K = as_finite_array(K, "K", 1)
    J = as_finite_array(J, "J", 1)
    if K.shape != J.shape:
        raise ISRError("K and J must have the same length")
    if np.any(K <= 0):
        raise ISRError("normal-mode force constants must be positive")
    c = J * J / K
    chi = c.sum()
    if chi <= CHI_FLOOR:
        raise UncontrollableTargetError("zero compliance")
    return c / chi


def minimum_norm_step(g, target: float) -> np.ndarray:
    """Unweighted reference step ``g dP / |g|^2`` (meets the same linear target, ignores stiffness)."""
    g = as_finite_array(g, "g", 1)
    n2 = float(g @ g)
    if n2 == 0:
        raise UncontrollableTargetError("zero gradient")
    return g * target / n2
