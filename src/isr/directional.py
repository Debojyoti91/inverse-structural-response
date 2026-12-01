"""Directional (one-coordinate) property expansions used in the Wu-Boxer KSI benchmark.

For a prescribed rigid translation ``s`` along one coordinate, ``dF(s) = k s + k2 s^2 / 2``.
First-order ISR (ISR-1) uses ``k`` only; second-order (ISR-2) adds the curvature ``k2``. The
derivatives are central finite differences of independently evaluated fields; the first
derivative used with curvature is the Richardson combination of two step sizes. Nothing here is
fitted to endpoint values.
"""
from __future__ import annotations

import numpy as np


def central_first_derivative(f_plus, f_minus, h: float):
    return (np.asarray(f_plus, float) - np.asarray(f_minus, float)) / (2.0 * h)


def central_second_derivative(f_plus, f_zero, f_minus, h: float):
    return (np.asarray(f_plus, float) - 2.0 * np.asarray(f_zero, float) + np.asarray(f_minus, float)) / (h * h)


def richardson_first_derivative(f_plus_small, f_minus_small, h_small: float, f_plus_big, f_minus_big, h_big: float):
    """Cancels the O(h^2) term of two central differences: ``(H^2 D(h) - h^2 D(H)) / (H^2 - h^2)``."""
    d_small = central_first_derivative(f_plus_small, f_minus_small, h_small)
    d_big = central_first_derivative(f_plus_big, f_minus_big, h_big)
    return (h_big ** 2 * d_small - h_small ** 2 * d_big) / (h_big ** 2 - h_small ** 2)


def taylor_change(k: float, s, k2: float = 0.0):
    """``k s + k2 s^2 / 2``."""
    s = np.asarray(s, float)
    return k * s + 0.5 * k2 * s * s


def inverse_displacement_first_order(k: float, target: float) -> float:
    if k == 0:
        raise ValueError("zero directional derivative")
    return target / k


def inverse_displacement_second_order(k: float, k2: float, target: float) -> float:
    """Root of ``k s + k2 s^2 / 2 = target`` continuously connected to the first-order root."""
    if k2 == 0:
        return inverse_displacement_first_order(k, target)
    disc = k * k + 2.0 * k2 * target
    if disc < 0:
        raise ValueError("no real second-order root (target beyond the turning point)")
    return (-k + np.sign(k) * np.sqrt(disc)) / k2


def quadratic_interval_change(x, y, start: float, end: float, origin: float = 0.0) -> float:
    """Change of the quadratic through points ``(x, y)`` between ``start`` and ``end`` (relative to ``origin``)."""
    p = np.polyfit(np.asarray(x, float), np.asarray(y, float), 2)
    return float(np.polyval(p, end - origin) - np.polyval(p, start - origin))
