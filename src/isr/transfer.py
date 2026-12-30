"""Gradient-transfer diagnostics (manuscript Eq. 5 and supplementary Eq. S4).

If a transferred gradient ``a`` selects the displacement for target ``d`` while a local gradient
``b`` determines the actual response (same observable, same mobile set, same Hessian), then

    b^T q*(a) / d = c(a, b) * sqrt(chi_b / chi_a)                         (Eq. 5)

with ``c`` the energy-metric (inverse-Hessian) cosine and ``chi_x = x^T H^-1 x``. Rescaling the
displacement to recover the target costs ``1 / c(a, b)^2`` times the minimum based on ``b``.

The KSI analysis compared the Cartesian cosine of the two pocket-field gradients (0.977957) with the
inverse-Hessian cosine (0.638177). The ratio ``b^T v / a^T v`` along a fixed displacement ``v``
gives the observed slope fraction (2.27923 / 4.9013 = 0.4650).
"""
from __future__ import annotations

import numpy as np

from .linalg import ISRError, as_finite_array, as_solver
from .selectivity import cartesian_cosine


def transfer_terms(H, a, b) -> dict:
    """Cosines, susceptibilities and the predicted fraction of the target recovered (Eq. 5)."""
    solver = as_solver(H)
    a = as_finite_array(a, "a", 1)
    b = as_finite_array(b, "b", 1)
    ya, yb = solver.solve(a), solver.solve(b)
    chi_a, chi_b, cross = float(a @ ya), float(b @ yb), float(b @ ya)
    if chi_a <= 0 or chi_b <= 0:
        raise ISRError("non-positive susceptibility")
    c = cross / np.sqrt(chi_a * chi_b)
    return {"chi_a": chi_a, "chi_b": chi_b, "cosine_H": c, "cosine_cartesian": cartesian_cosine(a, b),
            "angle_H_deg": float(np.degrees(np.arccos(np.clip(c, -1, 1)))),
            "angle_cartesian_deg": float(np.degrees(np.arccos(np.clip(cartesian_cosine(a, b), -1, 1)))),
            "recovered_fraction": c * np.sqrt(chi_b / chi_a),
            "rescaling_penalty": float("inf") if c == 0 else 1.0 / (c * c)}


def recovered_fraction(H, a, b) -> float:
    """``b^T q*(a) / d`` for the displacement selected with ``a`` (Eq. 5)."""
    return transfer_terms(H, a, b)["recovered_fraction"]


def slope_fraction(a, b, v) -> float:
    """Observed fraction ``(b^T v)/(a^T v)`` of a predicted slope along a fixed displacement ``v``."""
    a, b, v = (as_finite_array(t, n, 1) for t, n in ((a, "a"), (b, "b"), (v, "v")))
    den = float(a @ v)
    if den == 0:
        raise ISRError("predicted slope a^T v is zero")
    return float(b @ v) / den


def displacement_overlap(H, q1, q2) -> float:
    """Overlap of two displacements in the Hessian metric, ``q1^T H q2 / sqrt((q1^T H q1)(q2^T H q2))``."""
    solver = as_solver(H)
    q1 = as_finite_array(q1, "q1", 1)
    q2 = as_finite_array(q2, "q2", 1)
    h1, h2 = solver.matvec(q1), solver.matvec(q2)
    return float(q1 @ h2 / np.sqrt((q1 @ h1) * (q2 @ h2)))
