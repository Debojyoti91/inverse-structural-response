"""Exact same-composition decomposition (Stage-30 MATHEMATICAL_FORMULATION section 5), generic in frame and actuator.

  A = delta_s(X; c_X) - delta_s(CF_X; c_ref)                      geometric term (actuator moved c_ref -> c_X at fixed composition)
  C = delta_s(CF_X; c_ref) - delta_s(Ref; c_ref)                  fixed-actuator chemistry
  R = [delta_rel(X) - delta_s(X; c_X)] - [delta_rel(Ref) - delta_s(Ref; c_ref)]   cation relaxation
  N = delta_rel(X) - delta_rel(Ref) = A + C + R                   (identity checked to 1e-9)

Parent frame: Ref = family parent, c_ref = c0. Matched frame: Ref = matched reference, c_ref = c(Ref).
Physical consistency checks (all must hold for a decomposition to be DETERMINATE):
  - clamps held (|c - clamp| within tolerance) in every clamped species;
  - clamped cation not below its relaxed counterpart of the same conformer family (clamp cost >= -u_num);
  - the same conformer family label in relaxed, self-clamped and counterfactual cations of each site;
  - CF neutral strain >= -u_num relative to the relaxed neutral."""
from __future__ import annotations

from . import config as K


def decompose(d_rel_X, d_s_X, d_s_CF, d_rel_ref, d_s_ref):
    A = d_s_X - d_s_CF
    C = d_s_CF - d_s_ref
    R = (d_rel_X - d_s_X) - (d_rel_ref - d_s_ref)
    N = d_rel_X - d_rel_ref
    out = {"A": A, "C": C, "R": R, "N": N, "sum_ACR": A + C + R, "identity_error": abs(A + C + R - N),
           "gamma": (A / N) if abs(N) > 1e-12 else None, "rest": N - A, "delta_rel_X": d_rel_X, "delta_s_X": d_s_X, "delta_s_CF": d_s_CF,
           "delta_rel_ref": d_rel_ref, "delta_s_ref": d_s_ref}
    if out["identity_error"] > 1e-9:
        raise ArithmeticError(f"A + C + R != N ({out['identity_error']:.3e})")
    return out


def consistency(species: dict, u_num=K.U_NUM_FLOOR, kind="angle"):
    """species: {"rel": {site: rec}, "X": {site: rec}, "CF": {site: rec}, "neutral": rec, "CF_neutral": rec}; rec has E_LE_kJ, actuator,
    clamp (or None), conformer (label). Returns (determinate, checks)."""
    tol = K.CLAMP_TOL_DEG if kind == "angle" else K.CLAMP_TOL_A
    checks = {}
    for frame in ("X", "CF"):
        for s, r in species[frame].items():
            checks[f"clamp_held_{frame}_{s}"] = r.get("clamp") is not None and abs(r["actuator"] - r["clamp"]) <= tol
    for s in species["rel"]:
        rel, X = species["rel"][s], species["X"][s]
        checks[f"clamp_cost_nonneg_{s}"] = (X["E_LE_kJ"] - rel["E_LE_kJ"]) >= -u_num
        labels = {species[f][s].get("conformer") for f in ("rel", "X", "CF")}
        checks[f"same_conformer_family_{s}"] = len(labels) == 1
    if species.get("CF_neutral") and species.get("neutral"):
        checks["cf_neutral_strain_nonneg"] = (species["CF_neutral"]["E_LE_kJ"] - species["neutral"]["E_LE_kJ"]) >= -u_num
        checks["clamp_held_CF_neutral"] = abs(species["CF_neutral"]["actuator"] - species["CF_neutral"]["clamp"]) <= tol
    return all(checks.values()), checks
