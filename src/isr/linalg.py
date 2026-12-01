"""Validated symmetric positive-definite solves used throughout the package.

Hessians may be given as a full symmetric matrix (shape ``(n, n)``) or as a 1-D array of
diagonal force constants (shape ``(n,)``), the latter being the normal-mode representation in
which the archived molecular studies stored ``K``. No explicit matrix inverse is formed:
full matrices are factorised once by Cholesky decomposition and reused.
"""
from __future__ import annotations

import numpy as np
from scipy import linalg as sla


class ISRError(ValueError):
    """Base class for invalid ISR inputs or ill-posed inverse problems."""


class NotPositiveDefiniteError(ISRError):
    """The Hessian is not positive definite on the active subspace."""


class UncontrollableTargetError(ISRError):
    """The requested property change is not reachable in the linear model (zero compliance or
    a target vector outside the range of the compliance matrix)."""


def as_finite_array(a, name: str, ndim: int | tuple[int, ...] | None = None) -> np.ndarray:
    arr = np.asarray(a, dtype=float)
    if ndim is not None:
        allowed = (ndim,) if isinstance(ndim, int) else ndim
        if arr.ndim not in allowed:
            raise ISRError(f"{name} must have ndim in {allowed}, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ISRError(f"{name} contains NaN or infinite values")
    return arr


class SPDSolver:
    """Factorised symmetric positive-definite operator ``H``.

    Parameters
    ----------
    H : array_like, shape (n, n) or (n,)
        Hessian on the active subspace, or its diagonal in a normal-mode basis.
    symmetry_tol : float
        Maximum allowed ``max|H - H^T| / max|H|``. Within tolerance the matrix is symmetrised as
        ``(H + H^T) / 2`` (the convention of the archived KSI and molecular codes); beyond it an
        :class:`ISRError` is raised.
    min_eigenvalue : float, optional
        If given, additionally require the smallest eigenvalue to exceed this value (the KSI code
        used 1e-7 Eh/bohr^2). By default only the Cholesky factorisation decides definiteness.
    """

    def __init__(self, H, symmetry_tol: float = 1e-6, min_eigenvalue: float | None = None):
        H = as_finite_array(H, "H", (1, 2))
        self.diagonal = H.ndim == 1
        if self.diagonal:
            if H.size == 0:
                raise ISRError("empty Hessian")
            if np.any(H <= 0) or (min_eigenvalue is not None and H.min() <= min_eigenvalue):
                raise NotPositiveDefiniteError(f"non-positive force constant(s): min = {H.min():.3e}")
            self.H = H
            self.n = H.size
            return
        if H.shape[0] != H.shape[1] or H.shape[0] == 0:
            raise ISRError(f"H must be square, got {H.shape}")
        scale = np.max(np.abs(H))
        if scale == 0:
            raise NotPositiveDefiniteError("zero Hessian")
        asym = np.max(np.abs(H - H.T)) / scale
        if asym > symmetry_tol:
            raise ISRError(f"Hessian is not symmetric (relative asymmetry {asym:.2e} > {symmetry_tol:.1e})")
        H = 0.5 * (H + H.T)
        if min_eigenvalue is not None:
            w = np.linalg.eigvalsh(H)
            if w.min() <= min_eigenvalue:
                raise NotPositiveDefiniteError(f"smallest eigenvalue {w.min():.3e} <= {min_eigenvalue:.1e}")
        try:
            self._cho = sla.cho_factor(H, lower=True, check_finite=False)
        except np.linalg.LinAlgError as exc:
            raise NotPositiveDefiniteError("Hessian is not positive definite (Cholesky failed)") from exc
        self.H = H
        self.n = H.shape[0]

    def solve(self, b) -> np.ndarray:
        """Return ``H^-1 b`` for a vector or a matrix of column vectors."""
        b = as_finite_array(b, "right-hand side", (1, 2))
        if b.shape[0] != self.n:
            raise ISRError(f"dimension mismatch: H is {self.n}-dimensional, right-hand side has {b.shape[0]} rows")
        if self.diagonal:
            return b / self.H if b.ndim == 1 else b / self.H[:, None]
        return sla.cho_solve(self._cho, b, check_finite=False)

    def matvec(self, x) -> np.ndarray:
        x = np.asarray(x, dtype=float)
        return self.H * x if (self.diagonal and x.ndim == 1) else (self.H[:, None] * x if self.diagonal else self.H @ x)

    def quad(self, x) -> float:
        """``x^T H x``."""
        x = np.asarray(x, dtype=float)
        return float(x @ self.matvec(x))

    def dense(self) -> np.ndarray:
        return np.diag(self.H) if self.diagonal else self.H

    def condition_number(self) -> float:
        if self.diagonal:
            return float(self.H.max() / self.H.min())
        w = np.linalg.eigvalsh(self.H)
        return float(w.max() / w.min())


def as_solver(H, **kw) -> SPDSolver:
    return H if isinstance(H, SPDSolver) else SPDSolver(H, **kw)


def null_space_basis(C, rtol: float = 1e-10) -> np.ndarray:
    """Orthonormal basis ``N`` of the null space of the constraint rows ``C`` (``C N = 0``).

    Rank is decided by singular values above ``rtol * s_max`` (the archived KSI convention).
    """
    C = as_finite_array(C, "constraint matrix", (1, 2))
    if C.ndim == 1:
        C = C[None, :]
    _, s, vt = np.linalg.svd(C)
    if s.size == 0 or s[0] == 0:
        return np.eye(C.shape[1])
    rank = int(np.sum(s > s[0] * rtol))
    return vt[rank:].T
