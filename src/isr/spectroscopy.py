"""Vertical-gradient (displaced-oscillator) vibronic analysis of an ISR ionization response.

Supplementary text "From ionization gradients to intensities": with ``J_i`` the derivative of the
vertical ionization energy along mass-weighted normal coordinate ``i`` and ``K_i`` its force
constant, the cation shares the neutral curvature and acquires the linear term ``J_i Q_i``. Then

    chi_i    = J_i^2 / K_i                    mode susceptibility (eV^2/Eh for J in eV, K in Eh)
    lambda_i = chi_i / 2                      relaxation energy (converted to eV)
    S_i      = lambda_i / (hbar omega_i)      Huang-Rhys factor = I(1_i)/I(0) at 0 K

and the 0 K multimode stick spectrum is a product of Poisson progressions. The untruncated first
moment equals ``sum_i lambda_i``. A *windowed* first moment truncates the sticks at an upper
excitation energy and renormalises inside the window, which is what the butadiene comparison
reports (0.141 eV through 0.628 eV above the origin, versus 0.15422 eV for all 24 modes).

The stick construction reproduces ``fc_sticks`` of the archived benchmark
(spectroscopic_benchmarks/scripts/r03_reconstruct_polyenes.py) exactly, including its
activity threshold, quantum limit, energy limit and pruning rule. No spectrum is fitted.
"""
from __future__ import annotations

from math import factorial

import numpy as np

from .linalg import ISRError, as_finite_array

#: Constants used by the archived spectroscopy analysis (common.py of the benchmark package).
HARTREE_TO_EV = 27.211386245988
EV_TO_CM1 = 8065.543937349212
HARTREE_TO_CM1 = 219474.6313632
AMU_TO_ME = 1822.888486209

#: Archived stick-construction settings.
ACTIVE_S_MIN = 1e-4
MAX_QUANTA = 6
MAX_EXCITATION_EV = 0.8
PRUNE_RELATIVE = 1e-6


def frequencies_cm1(K_eh_bohr2_amu) -> np.ndarray:
    """Harmonic wavenumbers from mass-weighted force constants in Eh/(bohr^2 amu) (archived formula)."""
    K = as_finite_array(K_eh_bohr2_amu, "K", 1)
    return np.sign(K) * np.sqrt(np.abs(K) / AMU_TO_ME) * HARTREE_TO_CM1


def mode_relaxation(K, J_ev, freqs_cm1=None) -> dict:
    """Mode susceptibilities, relaxation energies (eV) and Huang-Rhys factors.

    ``K`` in Eh/(bohr^2 amu); ``J_ev`` in eV/(bohr amu^1/2). Frequencies default to those implied by ``K``.
    """
    K = as_finite_array(K, "K", 1)
    J = as_finite_array(J_ev, "J", 1)
    if np.any(K <= 0):
        raise ISRError("non-positive force constant")
    f = frequencies_cm1(K) if freqs_cm1 is None else as_finite_array(freqs_cm1, "freqs", 1)
    chi = J ** 2 / K                       # eV^2 / Eh
    lam = chi / (2.0 * HARTREE_TO_EV)      # eV
    hw = f / EV_TO_CM1                     # eV
    S = lam / hw
    return {"chi": chi, "share": chi / chi.sum(), "lambda_ev": lam, "lambda_total_ev": float(lam.sum()),
            "hbar_omega_ev": hw, "huang_rhys": S, "freqs_cm1": f}


def poisson_sticks(hbar_omega_ev, huang_rhys, s_min: float = ACTIVE_S_MIN, nmax: int = MAX_QUANTA,
                   emax: float = MAX_EXCITATION_EV, prune: float = PRUNE_RELATIVE):
    """0 K multimode Poisson stick spectrum (archived ``fc_sticks``).

    Returns ``(sticks, active)`` where ``sticks`` is a list of ``(excitation_eV, intensity, quanta)``
    sorted by energy, with intensities including the ``exp(-sum S)`` prefactor, and ``active`` lists
    the ``(hbar_omega, S)`` pairs with ``S > s_min``. ``quanta`` indexes the active modes.
    """
    hw = as_finite_array(hbar_omega_ev, "hbar_omega", 1)
    S = as_finite_array(huang_rhys, "S", 1)
    act = [(float(h), float(s)) for h, s in zip(hw, S) if s > s_min]
    sticks = {(): (0.0, 1.0)}
    for h, s in act:
        new = {}
        for key, (e, inten) in sticks.items():
            for n in range(nmax + 1):
                en = e + n * h
                if en > emax:
                    break
                new[key + (n,)] = (en, inten * s ** n / factorial(n))
        sticks = {k: v for k, v in new.items() if v[1] > prune}
    w0 = float(np.exp(-sum(s for _, s in act)))
    out = sorted(((e, i * w0, k) for k, (e, i) in sticks.items()), key=lambda t: t[0])
    return out, act


def stick_first_moment(sticks, upper_ev: float | None = None) -> float:
    """Intensity-weighted mean excitation of sticks with ``e <= upper_ev`` (inclusive), renormalised in the window."""
    e = np.array([s[0] for s in sticks], float)
    w = np.array([s[1] for s in sticks], float)
    m = np.ones_like(e, bool) if upper_ev is None else e <= float(upper_ev)
    if not m.any() or w[m].sum() <= 0:
        raise ISRError("no stick intensity in the window")
    return float((e[m] * w[m]).sum() / w[m].sum())


def fraction_beyond(sticks, energy_ev: float) -> float:
    """Fraction of total stick intensity strictly above ``energy_ev``."""
    e = np.array([s[0] for s in sticks], float)
    w = np.array([s[1] for s in sticks], float)
    return float(w[e > energy_ev].sum() / w.sum())


def trapezoid(x, y) -> float:
    """Trapezoidal integral (identical to the archived ``trap``)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def trace_first_moment(energy_ev, intensity, origin_ev: float, lower_ev: float, upper_ev: float,
                       background=0.0) -> float:
    """First moment of a measured band above its origin (archived r05 convention).

    ``(E - E00)`` weighted by the background-subtracted, zero-clipped intensity, trapezoidal rule,
    over the inclusive absolute mask ``lower_ev <= E <= upper_ev`` in numerator and denominator.
    """
    E = as_finite_array(energy_ev, "energy", 1)
    y = as_finite_array(intensity, "intensity", 1) - np.asarray(background, float)
    m = (E >= lower_ev) & (E <= upper_ev)
    yp = np.clip(y, 0, None)
    den = trapezoid(E[m], yp[m])
    if den <= 0:
        raise ISRError("no positive intensity in the window")
    return trapezoid(E[m], (E[m] - origin_ev) * yp[m]) / den


def energy_weighted_share(areas, energies_ev, key) -> float:
    """Share of ``area x excitation energy`` carried by ``key`` among the listed features (the 82 % / 65 % comparison)."""
    tot = sum(float(areas[k]) * float(energies_ev[k]) for k in areas)
    return float(areas[key]) * float(energies_ev[key]) / tot
