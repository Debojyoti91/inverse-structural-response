"""Classical harmonic fluctuation-response identities (Supplementary Section S1).

Within a single classical harmonic basin on a fixed electronic-state surface, the canonical
density of the active coordinates is ``p(q) ~ exp(-q^T H q / (2 k_B T))``: Gaussian with zero mean
and covariance ``Sigma = k_B T H^-1``. For a linearised observable ``dP = g^T q``:

    Var(P)                    = k_B T chi                       (chi = g^T H^-1 g)
    E[q | dP = Delta]         = Sigma g Delta / (g^T Sigma g) = H^-1 g Delta / chi = q*
    Delta A(Delta)            = -k_B T ln[p(Delta) / p(0)] = k_B T Delta^2 / (2 Var P) = Delta^2 / (2 chi)

These are analytical consequences of the harmonic model. They exclude anharmonicity, sampling
of other basins or conformers, electronic-state changes, nuclear quantum effects and direct
electronic response to external perturbations. No ensemble or molecular-dynamics variance was
evaluated in the manuscript studies.
"""
from __future__ import annotations

import numpy as np

from .first_order import unit_response
from .linalg import ISRError, as_finite_array, as_solver


def _kT(kT: float) -> float:
    if not (np.isfinite(kT) and kT > 0):
        raise ISRError("k_B T must be positive and finite (same energy unit as H)")
    return float(kT)


def displacement_covariance(H, kT: float) -> np.ndarray:
    """``k_B T H^-1`` (dense)."""
    s = as_solver(H)
    return _kT(kT) * s.solve(np.eye(s.n))


def property_variance(H, g, kT: float) -> float:
    """``Var(P) = k_B T g^T H^-1 g`` for the linearised observable."""
    chi, _ = unit_response(H, g)
    return _kT(kT) * chi


def conditional_mean_displacement(H, g, delta: float) -> np.ndarray:
    """Gaussian conditional mean ``E[q | g^T q = delta]``; identical to the first-order ISR displacement."""
    _, u = unit_response(H, g)
    return delta * u


def conditional_mean_from_covariance(Sigma, g, delta: float) -> np.ndarray:
    """Generic Gaussian conditioning ``Sigma g delta / (g^T Sigma g)`` (independent of ``H``)."""
    S = as_finite_array(Sigma, "Sigma", 2)
    g = as_finite_array(g, "g", 1)
    Sg = S @ g
    v = float(g @ Sg)
    if v <= 0:
        raise ISRError("zero property variance")
    return Sg * delta / v


def fluctuation_free_energy(delta, variance: float, kT: float):
    """Relative free-energy profile of the observable, ``k_B T delta^2 / (2 Var P)``."""
    if not variance > 0:
        raise ISRError("variance must be positive")
    d = np.asarray(delta, dtype=float)
    return _kT(kT) * d * d / (2.0 * variance)


def sample_harmonic_displacements(H, kT: float, n_samples: int, rng=None) -> np.ndarray:
    """Draw ``n_samples`` displacements from the classical harmonic canonical distribution (for testing)."""
    rng = np.random.default_rng(rng)
    S = displacement_covariance(H, kT)
    L = np.linalg.cholesky(0.5 * (S + S.T))
    return rng.standard_normal((n_samples, S.shape[0])) @ L.T
