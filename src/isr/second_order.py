"""Second-order inverse response: generalized curvature spectrum, poles and stationary roots.

With the property expanded to second order, ``dP(q) = b^T q + q^T W q / 2`` (``W`` the property
Hessian in the same coordinates as the energy Hessian ``K``), the stationary points of
``q^T K q / 2`` on the constraint ``dP(q) = target`` satisfy (main-text Eqs. (8)-(10))

    (K - lambda W) q = lambda b,        q(lambda) = lambda (K - lambda W)^-1 b.

In the K-orthonormal generalized eigenbasis ``W v_i = Lambda_i K v_i`` (``v_i^T K v_i = 1``) with
``c = V^T b``, the branch is ``q(lambda) = V [lambda c / (1 - lambda Lambda)]`` and the constraint reads

    F(lambda) = sum_i c_i^2 lambda / (1 - lambda Lambda_i)
              + 1/2 sum_i Lambda_i [c_i lambda / (1 - lambda Lambda_i)]^2 - target = 0.

Poles occur at ``lambda = 1 / Lambda_i``. All real roots are bracketed on 40,001 points in every
interval between consecutive poles and in both outer intervals, then refined by Brent's method,
exactly as in the archived analysis (Methods 4.4). Each root is classified by the inertia of
``K - lambda W`` on the tangent space of the constraint (Morse index 0 = local minimum).

The production root (Methods 4.4) is the real stationary point on the principal branch (the
pole-free interval containing ``lambda = 0``) with the lowest harmonic energy.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq

from .linalg import ISRError, NotPositiveDefiniteError, as_finite_array

N_GRID = 40001


def generalized_spectrum(K, W):
    """Solve ``W v = Lambda K v`` with ``v^T K v = 1``; returns ``(Lambda ascending, V)``.

    ``K`` may be a 1-D array of mode force constants (the archived convention) or a full
    positive-definite matrix.
    """
    K = as_finite_array(K, "K", (1, 2))
    W = as_finite_array(W, "W", 2)
    if K.ndim == 1:
        if np.any(K <= 0):
            raise NotPositiveDefiniteError("non-positive force constants")
        s = 1.0 / np.sqrt(K)
        M = (s[:, None] * W) * s[None, :]
        lam, U = np.linalg.eigh(0.5 * (M + M.T))
        return lam, s[:, None] * U
    try:
        Lc = np.linalg.cholesky(0.5 * (K + K.T))
    except np.linalg.LinAlgError as exc:
        raise NotPositiveDefiniteError("K is not positive definite") from exc
    Li = np.linalg.solve(Lc, np.eye(K.shape[0]))
    M = Li @ (0.5 * (W + W.T)) @ Li.T
    lam, U = np.linalg.eigh(0.5 * (M + M.T))
    return lam, Li.T @ U


def response_poles(Lam, tol: float = 1e-14) -> np.ndarray:
    """Singular multipliers ``1 / Lambda_i`` (sorted), skipping ``|Lambda_i| <= tol``."""
    Lam = as_finite_array(Lam, "Lambda", 1)
    return np.sort(1.0 / Lam[np.abs(Lam) > tol])


def constraint_function(lam: float, c, Lam, target: float) -> float:
    den = 1.0 - lam * Lam
    return float(np.sum(c * c * lam / den) + 0.5 * np.sum(Lam * (c * lam / den) ** 2) - target)


def enumerate_real_roots(c, Lam, target: float, n_grid: int = N_GRID):
    """All real roots of ``F(lambda)`` bracketed between poles (archived algorithm). Returns ``(roots, poles)``."""
    c = as_finite_array(c, "c", 1)
    Lam = as_finite_array(Lam, "Lambda", 1)
    poles = response_poles(Lam)
    edges = [-np.inf] + list(poles) + [np.inf]
    roots = []
    for a, b in zip(edges[:-1], edges[1:]):
        if np.isinf(a) and np.isinf(b):
            xs = np.concatenate([-np.logspace(7, -12, n_grid), [0.0], np.logspace(-12, 7, n_grid)])
        elif np.isinf(a):
            xs = b - np.logspace(-12, 7, n_grid)
        elif np.isinf(b):
            xs = a + np.logspace(-12, 7, n_grid)
        else:
            u = np.linspace(0, 1, n_grid)[1:-1]
            t = 0.5 * (1 - np.cos(np.pi * u))
            xs = a + (b - a) * t
        xs = np.sort(xs)
        fs = np.array([constraint_function(x, c, Lam, target) for x in xs])
        for i in np.where(np.sign(fs[:-1]) * np.sign(fs[1:]) < 0)[0]:
            roots.append(brentq(constraint_function, xs[i], xs[i + 1], args=(c, Lam, target),
                                xtol=1e-14, rtol=1e-14, maxiter=500))
    return np.array(sorted(roots)), poles


@dataclass(frozen=True)
class StationaryRoot:
    multiplier: float
    displacement: np.ndarray
    harmonic_energy: float
    pole_margin: float
    condition_number: float
    morse_index: int
    constraint_residual: float
    on_principal_branch: bool

    @property
    def character(self) -> str:
        return "LOCAL_MINIMUM" if self.morse_index == 0 else f"SADDLE_INDEX_{self.morse_index}"


def branch_displacement(lam: float, V, c, Lam) -> np.ndarray:
    return V @ (lam * c / (1.0 - lam * Lam))


def constrained_hessian_inertia(K, W, b, q, lam: float) -> int:
    """Number of negative eigenvalues of ``K - lambda W`` on the tangent space of the constraint at ``q``."""
    Kd = np.diag(K) if np.ndim(K) == 1 else np.asarray(K, float)
    grad = np.asarray(b, float) + np.asarray(W, float) @ q
    basis = np.linalg.svd(grad[None, :])[2][1:].T
    return int(np.sum(np.linalg.eigvalsh(basis.T @ (Kd - lam * np.asarray(W, float)) @ basis) < 0))


@dataclass
class SecondOrderAnalysis:
    Lambda: np.ndarray
    V: np.ndarray
    c: np.ndarray
    poles: np.ndarray
    target: float
    roots: list = field(default_factory=list)

    @property
    def principal_interval(self) -> tuple[float, float]:
        neg = self.poles[self.poles < 0]
        pos = self.poles[self.poles > 0]
        return (float(neg.max()) if neg.size else -np.inf, float(pos.min()) if pos.size else np.inf)

    def production_root(self) -> StationaryRoot | None:
        """Lowest-harmonic-energy real root on the principal branch (``None`` if there is none)."""
        cands = [r for r in self.roots if r.on_principal_branch]
        return min(cands, key=lambda r: r.harmonic_energy) if cands else None

    def lowest_energy_root(self) -> StationaryRoot | None:
        return min(self.roots, key=lambda r: r.harmonic_energy) if self.roots else None


def second_order_analysis(K, W, b, target: float, n_grid: int = N_GRID) -> SecondOrderAnalysis:
    """Enumerate and classify every real stationary root of the second-order inverse problem."""
    K = as_finite_array(K, "K", (1, 2))
    W = as_finite_array(W, "W", 2)
    b = as_finite_array(b, "b", 1)
    n = b.size
    if W.shape != (n, n) or (K.ndim == 1 and K.size != n) or (K.ndim == 2 and K.shape != (n, n)):
        raise ISRError("inconsistent dimensions of K, W and b")
    if not np.isfinite(target):
        raise ISRError("target must be finite")
    Lam, V = generalized_spectrum(K, W)
    c = V.T @ b
    roots, poles = enumerate_real_roots(c, Lam, target, n_grid)
    out = SecondOrderAnalysis(Lambda=Lam, V=V, c=c, poles=poles, target=float(target))
    Kd = np.diag(K) if K.ndim == 1 else K
    lo, hi = out.principal_interval
    for lam in roots:
        q = branch_displacement(lam, V, c, Lam)
        out.roots.append(StationaryRoot(
            multiplier=float(lam), displacement=q, harmonic_energy=float(0.5 * q @ Kd @ q),
            pole_margin=float(np.min(np.abs(1.0 - lam * Lam))),
            condition_number=float(np.linalg.cond(Kd - lam * W)),
            morse_index=constrained_hessian_inertia(K, W, b, q, lam),
            constraint_residual=float(b @ q + 0.5 * q @ W @ q - target),
            on_principal_branch=bool(lo < lam < hi)))
    return out


def quadratic_term_bound(Lam, harmonic_energy: float) -> float:
    """Rayleigh-Ritz bound on the second-order property term (Eq. (11)):
    ``|q^T W q / 2| <= max|Lambda| * q^T K q / 2``.
    """
    Lam = as_finite_array(Lam, "Lambda", 1)
    return float(np.max(np.abs(Lam)) * harmonic_energy)
