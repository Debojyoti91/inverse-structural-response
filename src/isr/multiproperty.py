"""Simultaneous electronic targets and selective paired-property control (Methods Eqs. (14)-(16)).

For ``m`` properties with gradient matrix ``G`` (shape ``(n, m)``, one column per property) and
requested changes ``dP`` (length ``m``), minimising ``q^T H q / 2`` subject to ``G^T q = dP`` gives

    X     = G^T H^-1 G                     (compliance matrix, a Gram matrix in the H^-1 metric)
    q*    = H^-1 G X^-1 dP                 (Eq. (14))
    E_min = dP^T X^-1 dP / 2               (Eq. (15))

Changing property 1 while holding property 2 at its reference value raises the single-property
cost by ``1 / (1 - cos^2)``, with ``cos = X_12 / sqrt(X_11 X_22)`` (Eq. (16)). At exact rank
deficiency of ``X`` only target vectors in the range of ``X`` are reachable in the linear model;
such requests are solved in the range and rejected otherwise.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .linalg import ISRError, UncontrollableTargetError, as_finite_array, as_solver


@dataclass(frozen=True)
class MultiPropertySolution:
    displacement: np.ndarray
    compliance_matrix: np.ndarray
    targets: np.ndarray
    energy: float
    multipliers: np.ndarray
    rank: int
    condition_number: float


def compliance_matrix(H, G) -> np.ndarray:
    solver = as_solver(H)
    G = as_finite_array(G, "G", 2)
    if G.shape[0] != solver.n:
        raise ISRError("G must have shape (n, m) with n the Hessian dimension")
    X = G.T @ solver.solve(G)
    return 0.5 * (X + X.T)


def gradient_cosine(H, g1, g2) -> float:
    """Cosine of two property gradients in the ``H^-1`` metric."""
    X = compliance_matrix(H, np.column_stack([g1, g2]))
    if X[0, 0] <= 0 or X[1, 1] <= 0:
        raise UncontrollableTargetError("zero single-property compliance")
    return float(X[0, 1] / np.sqrt(X[0, 0] * X[1, 1]))


def selective_cost_factor(H, g_changed, g_held) -> float:
    """Eq. (16): energetic penalty factor ``1 / (1 - cos^2)`` for changing one property while holding another."""
    c = gradient_cosine(H, g_changed, g_held)
    d = 1.0 - c * c
    if d <= 0:
        return float("inf")
    return 1.0 / d


def multi_property_response(H, G, targets, rank_rtol: float = 1e-10, range_tol: float = 1e-8) -> MultiPropertySolution:
    """Minimum-energy displacement meeting several linearised property targets simultaneously.

    Parameters
    ----------
    rank_rtol : relative eigenvalue threshold of ``X`` defining numerical rank.
    range_tol : maximum relative residual ``|X X^+ dP - dP| / |dP|`` accepted for rank-deficient ``X``.
    """
    solver = as_solver(H)
    G = as_finite_array(G, "G", 2)
    dP = as_finite_array(targets, "targets", 1)
    if G.shape[1] != dP.size:
        raise ISRError("number of targets must equal the number of gradient columns")
    X = compliance_matrix(solver, G)
    w, V = np.linalg.eigh(X)
    if w.max() <= 0:
        raise UncontrollableTargetError("zero compliance matrix")
    keep = w > w.max() * rank_rtol
    rank = int(keep.sum())
    cond = float(w.max() / w[keep].min()) if rank == dP.size else float("inf")
    mu = V[:, keep] @ ((V[:, keep].T @ dP) / w[keep])  # pseudo-inverse solve in the range of X
    if rank < dP.size:
        resid = X @ mu - dP
        nrm = np.linalg.norm(dP)
        if nrm > 0 and np.linalg.norm(resid) > range_tol * nrm:
            raise UncontrollableTargetError(
                f"compliance matrix has rank {rank} < {dP.size} and the requested target vector is outside its range")
    q = solver.solve(G @ mu)
    return MultiPropertySolution(displacement=q, compliance_matrix=X, targets=dP, energy=0.5 * float(dP @ mu),
                                 multipliers=mu, rank=rank, condition_number=cond)
