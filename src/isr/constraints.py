"""Structural constraints, coordinate retention and relaxed-coordinate compliance.

Two kinds of structural restriction are supported:

* **Linear displacement constraints** ``C q = 0`` (e.g. fixing the Cartesian coordinates of a probe,
  or holding linearised bond lengths), solved exactly in the null space of ``C``. This is the
  construction of the KSI probe-fixed and bond-preserving predictions.
* **Single-coordinate clamps** (main-text Eq. (7); Supplementary Section S1). With ``u`` the
  gradient of an internal coordinate ``c`` in the same coordinates as ``H`` and ``g``, define
  ``a = u^T H^-1 u``, ``b = u^T H^-1 g`` and ``chi = g^T H^-1 g``. Fixing ``c`` and relaxing all other
  coordinates gives a property change ``dP = c b / a`` at energy ``c^2 / (2 a)``. The metric overlap

      r = b^2 / (a chi)

  is the fraction of the full first-order change retained when ``c`` is held at its value in the
  full ISR displacement; reaching the full target through the relaxed clamp costs ``E_min / r``.

Linear constraints are first-order (they do not enforce finite-displacement bond lengths).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .first_order import CHI_FLOOR, unit_response
from .linalg import ISRError, UncontrollableTargetError, as_finite_array, as_solver, null_space_basis


@dataclass(frozen=True)
class ConstrainedSolution:
    compliance: float
    unit_response: np.ndarray
    null_space: np.ndarray | None

    def displacement(self, target: float) -> np.ndarray:
        return target * self.unit_response

    def energy(self, target: float) -> float:
        return target * target / (2.0 * self.compliance)


def constrained_response(H, g, C=None, rtol: float = 1e-10) -> ConstrainedSolution:
    """Minimum of ``q^T H q / 2`` subject to ``g^T q = 1`` and ``C q = 0``.

    Solved in an orthonormal basis ``N`` of the null space of ``C``: ``chi_C = (N^T g)^T (N^T H N)^-1 (N^T g)``
    and ``u = N (N^T H N)^-1 N^T g / chi_C``. ``chi_C <= chi`` (constraints never increase compliance).
    """
    solver = as_solver(H)
    g = as_finite_array(g, "g", 1)
    if C is None or np.size(C) == 0:
        chi, u = unit_response(solver, g)
        return ConstrainedSolution(chi, u, None)
    C = as_finite_array(C, "C", (1, 2))
    C = C[None, :] if C.ndim == 1 else C
    if C.shape[1] != g.size:
        raise ISRError("constraint rows must have the dimension of the displacement")
    N = null_space_basis(C, rtol)
    if N.shape[1] == 0:
        raise UncontrollableTargetError("constraints remove every degree of freedom")
    Hd = solver.dense()
    chi, v = unit_response(N.T @ Hd @ N, N.T @ g)
    return ConstrainedSolution(chi, N @ v, N)


def fixed_coordinate_rows(indices, n: int) -> np.ndarray:
    """Constraint rows fixing the listed displacement components (e.g. all Cartesian components of probe atoms)."""
    idx = np.asarray(indices, dtype=int)
    if idx.size and (idx.min() < 0 or idx.max() >= n):
        raise ISRError("fixed index out of range")
    return np.eye(n)[idx]


def distance_gradient(x, i: int, j: int, active_atoms=None) -> np.ndarray:
    """Gradient of the interatomic distance |x_i - x_j| with respect to the (active) Cartesian coordinates."""
    x = as_finite_array(x, "x", 2)
    d = x[i] - x[j]
    r = float(np.linalg.norm(d))
    if r == 0:
        raise ISRError("coincident atoms")
    a = np.zeros_like(x)
    a[i] = d / r
    a[j] = -d / r
    return (a if active_atoms is None else a[np.asarray(active_atoms)]).ravel()


def angle_gradient(x, i: int, j: int, k: int) -> np.ndarray:
    """Analytic gradient (rad per length unit) of the angle i-j-k (vertex j) with respect to Cartesian x."""
    x = as_finite_array(x, "x", 2)
    u, v = x[i] - x[j], x[k] - x[j]
    lu, lv = np.linalg.norm(u), np.linalg.norm(v)
    if lu == 0 or lv == 0:
        raise ISRError("degenerate angle")
    eu, ev = u / lu, v / lv
    cos = float(np.clip(eu @ ev, -1.0, 1.0))
    sin = np.sqrt(max(1.0 - cos * cos, 0.0))
    if sin < 1e-12:
        raise ISRError("linear angle: gradient undefined")
    gi = (cos * eu - ev) / (lu * sin)
    gk = (cos * ev - eu) / (lv * sin)
    out = np.zeros_like(x)
    out[i], out[k], out[j] = gi, gk, -(gi + gk)
    return out.ravel()


def angle_value(x, i: int, j: int, k: int) -> float:
    """Angle i-j-k in radians."""
    x = as_finite_array(x, "x", 2)
    u, v = x[i] - x[j], x[k] - x[j]
    return float(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1.0, 1.0)))


@dataclass(frozen=True)
class CoordinateRetention:
    """Relaxed single-coordinate clamp quantities (Eq. (7); Supplementary Section S1)."""

    a: float          # u^T H^-1 u   (relaxed compliance of the coordinate itself)
    b: float          # u^T H^-1 g
    chi: float        # g^T H^-1 g
    retention: float  # r = b^2 / (a chi)

    def coordinate_in_full_response(self, target: float) -> float:
        """Coordinate change produced by the full ISR displacement for ``target``: ``b target / chi``."""
        return self.b * target / self.chi

    def clamp_for_full_target(self, target: float) -> float:
        """Clamp value whose relaxed response reaches the full target: ``target a / b``."""
        return target * self.a / self.b

    def property_change_at_clamp(self, c: float) -> float:
        """Linear property change when the coordinate is clamped at ``c`` and everything else relaxes."""
        return c * self.b / self.a

    def energy_at_clamp(self, c: float) -> float:
        """Harmonic energy of the relaxed clamp at ``c``: ``c^2 / (2 a)``."""
        return c * c / (2.0 * self.a)

    def relaxed_displacement(self, H, u, c: float) -> np.ndarray:
        """Relaxed displacement for a clamp at ``c``: ``H^-1 u c / a``."""
        return as_solver(H).solve(as_finite_array(u, "u", 1)) * c / self.a


def coordinate_retention(H, g, u) -> CoordinateRetention:
    """Relaxed-compliance quantities for clamping the coordinate with gradient ``u``."""
    solver = as_solver(H)
    g = as_finite_array(g, "g", 1)
    u = as_finite_array(u, "u", 1)
    if u.shape != g.shape:
        raise ISRError("u and g must have the same dimension")
    Hu, Hg = solver.solve(u), solver.solve(g)
    a, b, chi = float(u @ Hu), float(u @ Hg), float(g @ Hg)
    if a <= CHI_FLOOR or chi <= CHI_FLOOR:
        raise UncontrollableTargetError("zero coordinate or property compliance")
    return CoordinateRetention(a=a, b=b, chi=chi, retention=b * b / (a * chi))


def rank_coordinates_by_retention(H, g, rows: dict) -> list[tuple[str, float]]:
    """Rank candidate control coordinates (name -> gradient row) by retention ``r``, highest first."""
    out = [(name, coordinate_retention(H, g, u).retention) for name, u in rows.items()]
    return sorted(out, key=lambda t: -t[1])


def normalized_gradient_score(g, u, H_diag_inv=None) -> float:
    """Comparator score ``|u . g| / |u|`` (optionally metric-weighted), used for the gradient-ranked clamps."""
    g = as_finite_array(g, "g", 1)
    u = as_finite_array(u, "u", 1)
    if H_diag_inv is not None:
        w = as_finite_array(H_diag_inv, "H_diag_inv", 1)
        return float(abs(u @ (w * g)) / np.sqrt(u @ (w * u)))
    return float(abs(u @ g) / np.linalg.norm(u))


def symmetry_parity(modes, masses_per_component, reflect) -> np.ndarray:
    """Mass-weighted overlap of each Cartesian mode with its image under a symmetry operation.

    ``modes`` has shape (3N, m) (columns mass-orthonormal Cartesian normal modes, ``N^T M N = I``),
    ``masses_per_component`` has shape (3N,), and ``reflect`` maps a (3N,) Cartesian vector to its
    image. Values near +1 / -1 identify symmetric / antisymmetric modes.
    """
    modes = as_finite_array(modes, "modes", 2)
    M = as_finite_array(masses_per_component, "masses", 1)
    return np.array([float((modes[:, k] * M) @ reflect(modes[:, k])) for k in range(modes.shape[1])])


def symmetry_restricted_response(K, J, parity, keep: int = +1, tol: float = 0.99):
    """First-order response restricted to the modes of one parity class (diagonal mode-space ``K``).

    Returns ``(chi_restricted, unit_response)`` in mode coordinates, with zero amplitude on modes
    outside the class. When the property is invariant under the operation the antisymmetric
    couplings vanish and this equals the unrestricted response (Supplementary Section S1).
    """
    K = as_finite_array(K, "K", 1)
    J = as_finite_array(J, "J", 1)
    p = as_finite_array(parity, "parity", 1)
    sel = (p > tol) if keep > 0 else (p < -tol)
    if not np.any(sel):
        raise UncontrollableTargetError("no modes in the requested parity class")
    chi, u = unit_response(K[sel], J[sel])
    full = np.zeros_like(J)
    full[sel] = u
    return chi, full
