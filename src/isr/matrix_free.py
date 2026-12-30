"""Matrix-free ISR: Hessian-vector products and conjugate gradients (supplementary Eqs. S6 and S7).

Dense ISR assembles ``H`` and solves ``H u = g``. Matrix-free ISR solves the same equation with
unpreconditioned conjugate gradients (CG), evaluating each product ``H v`` from a central difference
of energy gradients along ``v`` (Eq. S6). This is the algorithm of the archived validation campaign
(literature_and_scaling_benchmarks/scaling_benchmarks/matrix_free_qm/run_matrix_free_qm.py):

* the product is evaluated along the *unit* vector ``v/|v|`` with step ``h`` (0.005 bohr in the
  archive) and rescaled by ``|v|``;
* a projector ``P`` (rigid-body complement) is applied before and after the difference;
* CG starts from ``u = 0`` with right-hand side ``b = P g`` and records snapshots when the relative
  residual first falls below each requested stopping level (1e-2 and 1e-3 in the archive);
* an approximate solution ``u~`` is normalised to a target ``d`` as ``q = d u~ / (g^T u~)`` (Eq. S7),
  which meets the linearised target exactly while leaving a force imbalance proportional to the
  CG residual.

The gradient function is supplied by the caller. This package never calls an electronic-structure
code; in the manuscript the callable wrapped PySCF (Level 3, not executed by the release).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Iterable, Optional

import numpy as np

from .linalg import ISRError, as_finite_array

#: Archived finite-difference step for gradient-difference Hessian-vector products (bohr).
ARCHIVED_HVP_STEP_BOHR = 0.005
#: Archived CG stopping levels (relative residual).
ARCHIVED_LEVELS = (1e-2, 1e-3)


def finite_difference_hvp(gradient: Callable[[np.ndarray], np.ndarray], x0, v, h: float = ARCHIVED_HVP_STEP_BOHR,
                          projector: Optional[np.ndarray] = None) -> np.ndarray:
    """Central-difference Hessian-vector product ``H v ~ [grad(x0 + h u) - grad(x0 - h u)] / (2h) * |v|``, ``u = Pv/|v|``.

    ``gradient`` maps a flat coordinate vector to a flat gradient vector. Two gradient calls per product.
    """
    x0 = as_finite_array(x0, "x0", 1)
    v = as_finite_array(v, "v", 1)
    nv = float(np.linalg.norm(v))
    if nv == 0.0:
        return np.zeros_like(v)
    P = np.eye(v.size) if projector is None else as_finite_array(projector, "projector", 2)
    u = (P @ v) / nv
    gp = as_finite_array(gradient(x0 + h * u), "gradient(+)", 1)
    gm = as_finite_array(gradient(x0 - h * u), "gradient(-)", 1)
    return nv * (P @ ((gp - gm) / (2.0 * h)))


@dataclass
class CGSnapshot:
    level: float
    iteration: int
    solution: np.ndarray = field(repr=False)
    relative_residual: float = float("nan")


@dataclass
class CGResult:
    solution: np.ndarray
    iterations: int
    converged: bool
    history: list
    snapshots: dict
    n_products: int


def conjugate_gradient(matvec: Callable[[np.ndarray], np.ndarray], b, levels: Iterable[float] = ARCHIVED_LEVELS,
                       maxiter: Optional[int] = None, preconditioner=None, strict: bool = False) -> CGResult:
    """Unpreconditioned (default) or diagonally preconditioned CG for ``A x = b`` with SPD ``A``.

    Iteration stops when the relative residual ``|r|/|b|`` falls below ``min(levels)``; a snapshot is
    recorded the first time each level is reached. ``history`` lists ``(iteration, relative residual,
    b^T x)``. With ``preconditioner`` (an array of diagonal entries) this is the Jacobi-PCG variant of
    the archived linear-algebra prototype. ``strict=True`` uses ``|r|/|b| < level`` (the prototype's rule)
    instead of ``<=`` (the QM runner's rule).
    """
    b = as_finite_array(b, "b", 1)
    levels = sorted({float(l) for l in levels}, reverse=True)
    if not levels or min(levels) <= 0:
        raise ISRError("stopping levels must be positive")
    nb = float(np.linalg.norm(b))
    if nb == 0.0:
        raise ISRError("zero right-hand side")
    n = b.size
    maxiter = n if maxiter is None else int(maxiter)
    M = None if preconditioner is None else as_finite_array(preconditioner, "preconditioner", 1)
    x = np.zeros(n)
    r = b.copy()
    z = r / M if M is not None else r.copy()
    p = z.copy()
    rz = float(r @ z)
    hist, snaps, nprod = [], {}, 0
    converged = False
    for it in range(1, maxiter + 1):
        Ap = as_finite_array(matvec(p), "A p", 1)
        nprod += 1
        pAp = float(p @ Ap)
        if pAp <= 0:
            raise ISRError(f"non-positive curvature p^T A p = {pAp:.3e} at iteration {it}: operator is not positive definite")
        alpha = rz / pAp
        x = x + alpha * p
        r = r - alpha * Ap
        rel = float(np.linalg.norm(r) / nb)
        hist.append((it, rel, float(b @ x)))
        hit = (lambda lv: rel < lv) if strict else (lambda lv: rel <= lv)
        for lv in levels:
            if hit(lv) and lv not in snaps:
                snaps[lv] = CGSnapshot(lv, it, x.copy(), rel)
        if hit(levels[-1]):
            converged = True
            break
        z = r / M if M is not None else r
        rz_new = float(r @ z)
        p = z + (rz_new / rz) * p
        rz = rz_new
    return CGResult(x, len(hist), converged, hist, snaps, nprod)


def normalize_to_target(u_approx, g, target: float) -> np.ndarray:
    """Eq. S7: ``q = d u~ / (g^T u~)``. Requires ``g^T u~ > 0``."""
    u = as_finite_array(u_approx, "u_approx", 1)
    g = as_finite_array(g, "g", 1)
    s = float(g @ u)
    if s <= 0:
        raise ISRError("g^T u must be positive to normalise an approximate response")
    return float(target) * u / s


def force_imbalance(H_matvec: Callable[[np.ndarray], np.ndarray], u_approx, g, target: float) -> np.ndarray:
    """Residual force ``H q - d g / (g^T u~) = -d rho / (g^T u~)`` of the normalised approximate step (Eq. S7)."""
    u = as_finite_array(u_approx, "u_approx", 1)
    g = as_finite_array(g, "g", 1)
    s = float(g @ u)
    q = normalize_to_target(u, g, target)
    return as_finite_array(H_matvec(q), "H q", 1) - float(target) * g / s


def secant_closure(property_change: Callable[[np.ndarray], float], step, target: float, tol: float,
                   max_closures: int = 4) -> dict:
    """Rescale a predicted displacement until an externally evaluated property change meets ``target``.

    This is the archived validation loop (``alpha <- alpha * target / achieved``, at most four closures).
    ``property_change`` evaluates the property change at ``alpha * step`` (in the manuscript, a QM call).
    """
    step = as_finite_array(step, "step", 1)
    alpha, hist = 1.0, []
    for _ in range(max_closures + 1):
        got = float(property_change(alpha * step))
        err = got - target
        hist.append({"alpha": alpha, "achieved": got, "error": err})
        if abs(err) <= tol:
            break
        if got == 0:
            raise ISRError("zero achieved change; cannot rescale")
        alpha = alpha * target / got
    return {"alpha": alpha, "converged": abs(hist[-1]["error"]) <= tol, "closures": len(hist) - 1, "history": hist}


def rigid_body_basis(x_bohr, rtol: float = 1e-8) -> np.ndarray:
    """Orthonormal Euclidean basis of infinitesimal translations and rotations (archived ``tools/compliance.py``)."""
    x = as_finite_array(x_bohr, "x", (1, 2)).reshape(-1, 3)
    c = x - x.mean(axis=0)
    vecs = []
    for a in range(3):
        v = np.zeros_like(x)
        v[:, a] = 1.0
        vecs.append(v.ravel())
    for a in np.eye(3):
        vecs.append(np.cross(a, c).ravel())
    q, s, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
    return q[:, s > rtol * s.max()]


def rigid_body_projector(x_bohr) -> np.ndarray:
    """``P = 1 - T T^T`` removing rigid-body motion (unweighted Cartesian metric)."""
    T = rigid_body_basis(x_bohr)
    return np.eye(T.shape[0]) - T @ T.T


def projected_pseudo_inverse(H, x_bohr) -> np.ndarray:
    """Moore-Penrose inverse of ``P H P`` dropping exactly the rigid-body eigenvalues (archived dense reference)."""
    H = as_finite_array(H, "H", 2)
    T = rigid_body_basis(x_bohr)
    P = np.eye(len(H)) - T @ T.T
    Hp = P @ (0.5 * (H + H.T)) @ P
    w, V = np.linalg.eigh(Hp)
    keep = np.argsort(np.abs(w))[T.shape[1]:]
    return (V[:, keep] / w[keep]) @ V[:, keep].T


def dense_finite_difference_hessian(gradient: Callable[[np.ndarray], np.ndarray], x0, h: float = ARCHIVED_HVP_STEP_BOHR,
                                    projector: Optional[np.ndarray] = None) -> np.ndarray:
    """Dense Hessian from central gradient differences along each coordinate, symmetrised (``2 n`` gradient calls)."""
    x0 = as_finite_array(x0, "x0", 1)
    n = x0.size
    cols = [finite_difference_hvp(gradient, x0, e, h, projector) for e in np.eye(n)]
    Hm = np.column_stack(cols)
    return 0.5 * (Hm + Hm.T)
