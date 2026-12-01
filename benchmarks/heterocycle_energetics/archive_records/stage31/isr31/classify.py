"""Screening classes (Tier 2, uncertified) and continuity verdicts. Rules are the frozen ones; sigma generalises the target direction.

Tier-2 apparent class (stage30 P2 Amendment 1 section 4), with sigma = sign(tau):
  APPARENT_TARGET_MET  sigma*N >= |tau|         APPARENT_PARTIAL  sigma*N >= 1.0
  APPARENT_NONE        |N| < 1.0                APPARENT_OPPOSITE otherwise
Flag on APPARENT_TARGET_MET: E1_CANDIDATE_UNCERTIFIED if rho >= 0.5 and A_pred/N >= 0.5, else E2_CANDIDATE_UNCERTIFIED.
Stage-28 scaffold verdict (STAGE28_CRITERIA section Scaffold verdict) for the matched-frame continuity table."""
from __future__ import annotations

from .certify import sgn


def tier2_class(N, tau):
    s = sgn(tau)
    if s * N >= abs(tau):
        return "APPARENT_TARGET_MET"
    if s * N >= 1.0:
        return "APPARENT_PARTIAL"
    if abs(N) < 1.0:
        return "APPARENT_NONE"
    return "APPARENT_OPPOSITE"


def tier2_flag(cls, rho, A_pred, N):
    if cls != "APPARENT_TARGET_MET":
        return None
    return "E1_CANDIDATE_UNCERTIFIED" if (rho >= 0.5 and abs(N) > 1e-12 and A_pred / N >= 0.5) else "E2_CANDIDATE_UNCERTIFIED"


def stage28_q1(rho):
    """Stage-28 Q1 classes on rho vs M (FULL >= 0.8, PARTIAL 0.2-0.8, MARGINAL, NOT_RESOLVED, OPPOSITE)."""
    return "FULL" if rho >= 0.8 else "PARTIAL" if rho >= 0.2 else "MARGINAL" if rho > 0 else "OPPOSITE"


def stage28_q2(A, A_pred, A_resolved):
    from .certify import agree
    if not A_resolved:
        return "NOT_RESOLVED"
    if agree(A, A_pred):
        return "AGREE"
    return "SIGN_ONLY" if sgn(A) == sgn(A_pred) else "DISAGREE"


def stage28_q3(N, resolved, threshold=-6.655):
    if not resolved:
        return "NOT_RESOLVED"
    if N <= threshold:
        return "SUCCESS"
    return "PARTIAL" if N < 0 else "OPPOSITE"


def stage28_verdict(q1_intended, q2, q3, q4_robust):
    if q1_intended and q2 == "AGREE" and q3 == "SUCCESS" and q4_robust:
        return "CHEMICALLY_SUSTAINED_FUNCTIONAL_CONTROL"
    if q2 in ("AGREE", "SIGN_ONLY") and q3 != "SUCCESS":
        return "GEOMETRIC_CONTRIBUTION_ONLY"
    return "NOT_DEMONSTRATED"


def continuous_metrics(rec: dict) -> dict:
    """Continuous measurements reported alongside every threshold outcome (never replaced by them)."""
    out = {}
    if rec.get("A") is not None and rec.get("A_pred") is not None:
        out["A_minus_A_pred"] = rec["A"] - rec["A_pred"]
        out["A_rel_error"] = (rec["A"] - rec["A_pred"]) / rec["A_pred"] if abs(rec["A_pred"]) > 1e-9 else None
        out["effective_slope"] = rec["A"] / rec["dc"] if rec.get("dc") else None
    for k in ("rho", "gamma", "gamma_pbe0", "N", "N_pbe0", "rest", "C", "R"):
        if rec.get(k) is not None:
            out[k] = rec[k]
    if rec.get("dc") is not None and rec.get("dc_predicted") is not None:
        out["dc_minus_predicted"] = rec["dc"] - rec["dc_predicted"]
    return out
