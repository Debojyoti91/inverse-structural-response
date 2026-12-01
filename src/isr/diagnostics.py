"""Locality, conditioning and pole diagnostics for local inverse predictions.

The pole/locality rule (Methods 4.8) was specified before the independent radical cohort was
evaluated and labels a second-order root *unsafe* if any of

    pole margin  min_i |1 - lambda Lambda_i| < 0.10
    cond(K - lambda W)                      > 1000
    |q_2| / |q_1|                           > 1.5

holds. It is a mechanism-specific warning, not a universal classifier.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .linalg import as_finite_array

POLE_MARGIN_MIN = 0.10
CONDITION_NUMBER_MAX = 1000.0
DISPLACEMENT_RATIO_MAX = 1.5


@dataclass(frozen=True)
class PoleLocalityVerdict:
    unsafe: bool
    reasons: tuple[str, ...]


def pole_locality_rule(pole_margin: float, condition_number: float, displacement_ratio: float,
                       margin_min: float = POLE_MARGIN_MIN, cond_max: float = CONDITION_NUMBER_MAX,
                       ratio_max: float = DISPLACEMENT_RATIO_MAX) -> PoleLocalityVerdict:
    """Apply the predefined pole/locality rule to one second-order path."""
    for v in (pole_margin, condition_number, displacement_ratio):
        if not np.isfinite(v):
            raise ValueError("pole/locality inputs must be finite (paths without a quadratic root are not classifiable)")
    reasons = []
    if pole_margin < margin_min:
        reasons.append("pole_margin")
    if condition_number > cond_max:
        reasons.append("condition_number")
    if displacement_ratio > ratio_max:
        reasons.append("displacement_ratio")
    return PoleLocalityVerdict(bool(reasons), tuple(reasons))


def confusion_counts(flags_unsafe, outcomes_failed) -> dict:
    """TP/FN/FP/TN with *failure* (not pass) as the positive class.

    ``outcomes_failed`` should be True for paths that did not pass (partial or fail).
    """
    f = np.asarray(flags_unsafe, bool)
    o = np.asarray(outcomes_failed, bool)
    if f.shape != o.shape:
        raise ValueError("flags and outcomes must have equal length")
    tp = int(np.sum(f & o))
    fn = int(np.sum(~f & o))
    fp = int(np.sum(f & ~o))
    tn = int(np.sum(~f & ~o))
    return {"TP": tp, "FN": fn, "FP": fp, "TN": tn,
            "sensitivity": tp / (tp + fn) if tp + fn else float("nan"),
            "specificity": tn / (tn + fp) if tn + fp else float("nan")}


def max_atomic_displacement(dx, n_atoms: int | None = None) -> float:
    """Largest per-atom Cartesian displacement norm of a flattened displacement."""
    d = as_finite_array(dx, "dx", 1).reshape(-1, 3)
    return float(np.linalg.norm(d, axis=1).max())


def rms_displacement(dx) -> float:
    d = as_finite_array(dx, "dx", 1).reshape(-1, 3)
    return float(np.sqrt(np.mean(np.sum(d * d, axis=1))))


def hessian_conditioning(H) -> dict:
    """Extreme eigenvalues and condition number of a symmetric Hessian (diagnostic only)."""
    H = as_finite_array(H, "H", (1, 2))
    w = H if H.ndim == 1 else np.linalg.eigvalsh(0.5 * (H + H.T))
    return {"min_eigenvalue": float(w.min()), "max_eigenvalue": float(w.max()),
            "condition_number": float(w.max() / w.min()) if w.min() > 0 else float("inf"),
            "positive_definite": bool(w.min() > 0)}


def wilson_interval(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion (used for cohort counts, e.g. 31/48)."""
    if n <= 0 or not 0 <= k <= n:
        raise ValueError("require 0 <= k <= n and n > 0")
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return float(centre - half), float(centre + half)
