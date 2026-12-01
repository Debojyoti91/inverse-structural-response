"""Mass-weighted vibrational coordinates, translation/rotation projection and normal modes.

Conventions (Supplementary Section S3):

* Cartesian coordinates ``x`` (bohr), shape ``(N_atoms, 3)``; flattened vectors have length ``3 N_atoms``
  ordered ``x1, y1, z1, x2, ...``.
* Masses in amu. The archived studies used integer nominal masses (PySCF ``atom_mass_list()``
  default), e.g. C = 12, N = 14, H = 1.
* Mass-weighted coordinates ``y = M^1/2 dx``. The Cartesian normal modes ``N`` (shape ``(3 N_atoms, m)``)
  satisfy ``N^T M N = I`` and ``dx = N Q`` for mode amplitudes ``Q`` (bohr amu^1/2).
* Mode-space force constants ``K`` (Eh / (bohr^2 amu)) and property gradients ``J = N^T g`` (property / (bohr amu^1/2)).
* Translations and rotations are projected out (Eckart conditions at the reference geometry);
  ``m = 3 N_atoms - 6`` (``- 5`` for linear molecules).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .linalg import ISRError, as_finite_array
from .units import wavenumber_from_force_constant


def mass_vector(masses) -> np.ndarray:
    """Per-component masses (length 3 N_atoms) from per-atom masses."""
    m = as_finite_array(masses, "masses", 1)
    if np.any(m <= 0):
        raise ISRError("masses must be positive")
    return np.repeat(m, 3)


def translation_rotation_basis(x, masses, tol: float = 1e-8) -> np.ndarray:
    """Orthonormal basis (mass-weighted coordinates) of rigid translations and rotations at ``x``.

    Returns shape ``(3 N_atoms, k)`` with ``k = 6`` (``5`` for a linear geometry).
    """
    x = as_finite_array(x, "x", 2)
    m = as_finite_array(masses, "masses", 1)
    if x.shape != (m.size, 3):
        raise ISRError("x must have shape (N_atoms, 3) matching masses")
    sm = np.sqrt(m)
    com = (m[:, None] * x).sum(0) / m.sum()
    r = x - com
    vecs = []
    for a in range(3):
        t = np.zeros_like(x)
        t[:, a] = 1.0
        vecs.append((t * sm[:, None]).ravel())
    for a in range(3):
        e = np.zeros(3)
        e[a] = 1.0
        vecs.append((np.cross(e, r) * sm[:, None]).ravel())
    B = np.array(vecs).T
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    return U[:, s > tol * s.max()]


def vibrational_projector(x, masses) -> np.ndarray:
    """Projector ``P = I - T T^T`` onto the vibrational subspace in mass-weighted coordinates."""
    T = translation_rotation_basis(x, masses)
    return np.eye(T.shape[0]) - T @ T.T


@dataclass(frozen=True)
class NormalModes:
    force_constants: np.ndarray   # K, Eh/(bohr^2 amu), ascending
    modes: np.ndarray             # N, (3N, m), Cartesian with N^T M N = I
    mass_weighted: np.ndarray     # L, (3N, m), orthonormal, N = M^-1/2 L
    masses: np.ndarray            # per-atom

    @property
    def wavenumbers(self) -> np.ndarray:
        return wavenumber_from_force_constant(self.force_constants)

    def to_mode_space(self, cartesian_gradient) -> np.ndarray:
        """``J = N^T g`` for a Cartesian gradient ``g`` (per bohr)."""
        return self.modes.T @ as_finite_array(cartesian_gradient, "gradient", 1)

    def to_cartesian(self, Q) -> np.ndarray:
        """``dx = N Q`` (bohr), flattened."""
        return self.modes @ as_finite_array(Q, "Q", 1)

    def from_cartesian(self, dx) -> np.ndarray:
        """Mode amplitudes of a Cartesian displacement: ``Q = N^T M dx`` (exact for vibrational dx)."""
        return self.modes.T @ (mass_vector(self.masses) * as_finite_array(dx, "dx", 1))


def normal_modes(hessian_cartesian, x, masses, n_rigid: int | None = None) -> NormalModes:
    """Normal modes of a Cartesian Hessian (Eh/bohr^2) after projecting translations and rotations.

    The mass-weighted Hessian ``M^-1/2 H M^-1/2`` is symmetrised and projected with ``P``; the
    ``n_rigid`` (default 6, or 5 if linear) eigenvalues closest to zero are discarded.
    """
    H = as_finite_array(hessian_cartesian, "hessian", 2)
    m = as_finite_array(masses, "masses", 1)
    n = 3 * m.size
    if H.shape != (n, n):
        raise ISRError(f"Cartesian Hessian must be {n}x{n}")
    T = translation_rotation_basis(x, m)
    k = T.shape[1] if n_rigid is None else n_rigid
    Mi = 1.0 / np.sqrt(mass_vector(m))
    Hm = Mi[:, None] * (0.5 * (H + H.T)) * Mi[None, :]
    P = np.eye(n) - T @ T.T
    Hp = P @ Hm @ P
    w, L = np.linalg.eigh(0.5 * (Hp + Hp.T))
    rigid = np.argsort(np.abs(w))[:k]
    keep = np.setdiff1d(np.arange(n), rigid)
    keep = keep[np.argsort(w[keep])]
    L = L[:, keep]
    return NormalModes(force_constants=w[keep], modes=Mi[:, None] * L, mass_weighted=L, masses=m)


def mass_orthonormality_error(N, masses) -> float:
    """``max |N^T M N - I|`` for Cartesian modes ``N``."""
    N = as_finite_array(N, "N", 2)
    M = mass_vector(masses)
    return float(np.abs(N.T @ (M[:, None] * N) - np.eye(N.shape[1])).max())


def mode_overlap(N_a, N_b, masses) -> np.ndarray:
    """Mass-weighted overlap matrix ``N_a^T M N_b`` between two sets of Cartesian modes."""
    M = mass_vector(masses)
    return as_finite_array(N_a, "N_a", 2).T @ (M[:, None] * as_finite_array(N_b, "N_b", 2))


def plane_reflection(x, masses=None):
    """Return ``(normal, reflect)`` for the best-fit plane through ``x``; ``reflect`` acts on flattened vectors.

    The reflection maps each atom to its own mirror image, which is exact for planar reference
    geometries (e.g. 1,2,4-triazine).
    """
    x = as_finite_array(x, "x", 2)
    c = x.mean(0)
    _, _, vt = np.linalg.svd(x - c)
    nrm = vt[-1]
    R = np.eye(3) - 2.0 * np.outer(nrm, nrm)

    def reflect(v):
        return (as_finite_array(v, "v", 1).reshape(-1, 3) @ R.T).ravel()

    return nrm, reflect
