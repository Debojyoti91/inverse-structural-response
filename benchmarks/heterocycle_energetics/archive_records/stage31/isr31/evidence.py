"""Assemble the certification evidence for one candidate from role-labelled records (Stage-31 units or historical adapters alike),
then evaluate it. Roles (each a normalised record: E_LE_kJ, E_LM_kJ, actuator, clamp, state_ok, conformer, thermo, minimum):
  neutral                       kept relaxed neutral
  rel_t, rel_o                  kept relaxed cations at the target / other site (lowest distinct minimum per site)
  X_t, X_o                      self-clamped cations at c_X          (counterfactual block)
  CF_t, CF_o, CF_neutral        same composition clamped at c_ref    (counterfactual block)
  pb_t, pb_o                    PBE0 single points of the relaxed cations (may be the rel records themselves if they carry L_M)
  hess_neutral, hess_t, hess_o  L_geo Hessians of the kept species
  replica_t                     seeded +-0.05 A replica of the target-site cation
Parent quantities come from the Family (frozen constants + parent records)."""
from __future__ import annotations

from pathlib import Path

from . import config as K
from . import certify as CE
from . import decomp as D
from .io import rj


def _e(r, key="E_LE_kJ"):
    return None if r is None else r.get(key)


def parent_thermo(fam: K.Family):
    pr = fam.parent_records
    if not (pr.get("hess_other") and pr.get("hess_target")):
        return None
    h_o, h_t = (rj(K.ROOT / pr[k] / "result.json") for k in ("hess_other", "hess_target"))
    out = {"by_T": {T: (h_t["thermo"]["by_T"][T]["Gcorr_Eh"] - h_o["thermo"]["by_T"][T]["Gcorr_Eh"]) * K.HARTREE_KJ for T in h_t["thermo"]["by_T"]},
           "freqs_t": h_t["thermo"]["real_freqs_cm1"], "freqs_o": h_o["thermo"]["real_freqs_cm1"]}
    if pr.get("rel_other") and (K.ROOT / pr["rel_other"] / "result.json").exists():
        s_o, s_t = (rj(K.ROOT / pr[k] / "result.json") for k in ("rel_other", "rel_target"))
        if s_o.get("thermo") and s_t.get("thermo"):
            out["stored_298"] = (s_t["thermo"]["Gcorr_Eh"] - s_o["thermo"]["Gcorr_Eh"]) * K.HARTREE_KJ
            out["reproduction_kJ"] = [h_o.get("dGcorr298_vs_stage27_kJ"), h_t.get("dGcorr298_vs_stage27_kJ")]
    return out


def assemble(fam: K.Family, roles: dict, qrrho, frame="parent") -> dict:
    """Returns {"ev": evidence for certify.evaluate, "decomp", "decomp_pbe0", "consistency", ...}."""
    nr = roles["neutral"]
    dc = nr["actuator"] - fam.c0
    ev = {"rho": dc / fam.dc_star, "A_pred": fam.s_B * dc}
    out = {"dc": dc, "c_X": nr["actuator"]}
    rt, ro = roles.get("rel_t"), roles.get("rel_o")
    if rt and ro:
        d_rel = rt["E_LE_kJ"] - ro["E_LE_kJ"]
        ev["N"] = d_rel - fam.delta_rel_parent
        out["delta_rel"] = d_rel
        pt, po = roles.get("pb_t") or rt, roles.get("pb_o") or ro
        if _e(pt, "E_LM_kJ") is not None and _e(po, "E_LM_kJ") is not None and fam.delta_rel_parent_pbe0 is not None:
            ev["N_pbe0"] = (pt["E_LM_kJ"] - po["E_LM_kJ"]) - fam.delta_rel_parent_pbe0
    states = [r["state_ok"] for k, r in roles.items() if r is not None and k in ("neutral", "rel_t", "rel_o", "X_t", "X_o", "CF_t", "CF_o", "CF_neutral")]
    ev["states_ok"] = all(states) if states else None
    if all(roles.get(k) for k in ("X_t", "X_o", "CF_t", "CF_o")) and rt and ro:
        d = D.decompose(out["delta_rel"], roles["X_t"]["E_LE_kJ"] - roles["X_o"]["E_LE_kJ"], roles["CF_t"]["E_LE_kJ"] - roles["CF_o"]["E_LE_kJ"],
                        fam.delta_rel_parent, fam.delta_s_parent)
        sp = {"rel": {"t": rt, "o": ro}, "X": {"t": roles["X_t"], "o": roles["X_o"]}, "CF": {"t": roles["CF_t"], "o": roles["CF_o"]},
              "neutral": nr, "CF_neutral": roles.get("CF_neutral")}
        det, checks = D.consistency(sp, kind=fam.actuator_kind)
        out.update({"decomp": d, "consistency": checks})
        ev.update({"decomp": d, "decomposition_determinate": det})
        if all(_e(roles[k], "E_LM_kJ") is not None for k in ("X_t", "X_o", "CF_t", "CF_o")):
            A_pb = (roles["X_t"]["E_LM_kJ"] - roles["X_o"]["E_LM_kJ"]) - (roles["CF_t"]["E_LM_kJ"] - roles["CF_o"]["E_LM_kJ"])
            dp = {"A": A_pb}
            if "N_pbe0" in ev and fam.delta_s_parent_pbe0 is not None:
                pt, po = roles.get("pb_t") or rt, roles.get("pb_o") or ro
                d_rel_pb = pt["E_LM_kJ"] - po["E_LM_kJ"]
                dpb = D.decompose(d_rel_pb, roles["X_t"]["E_LM_kJ"] - roles["X_o"]["E_LM_kJ"], roles["CF_t"]["E_LM_kJ"] - roles["CF_o"]["E_LM_kJ"],
                                  fam.delta_rel_parent_pbe0, fam.delta_s_parent_pbe0)
                dp.update(dpb)
            ev["decomp_pbe0"] = dp
            out["decomp_pbe0"] = dp
    hn, ht, ho = roles.get("hess_neutral"), roles.get("hess_t"), roles.get("hess_o")
    ev["minima"] = {k: (h or {}).get("minimum") for k, h in (("neutral", hn), ("target_cation", ht), ("other_cation", ho))} if (hn or ht or ho) else {}
    if ht and ho and rt and ro and ev.get("N") is not None:
        pth = parent_thermo(fam)
        if pth is not None:
            gL = {T: (ht["thermo"]["by_T"][T]["Gcorr_Eh"] - ho["thermo"]["by_T"][T]["Gcorr_Eh"]) * K.HARTREE_KJ for T in ht["thermo"]["by_T"]}
            ddG = {T: (out["delta_rel"] + gL[T]) - (fam.delta_rel_parent + pth["by_T"][T]) for T in gL}
            repro = pth.get("reproduction_kJ")
            reproduces = repro is None or all(v is not None and abs(v) <= 0.05 for v in repro)
            prim = (out["delta_rel"] + gL["298.15"]) - (fam.delta_rel_parent + pth["stored_298"]) if ("stored_298" in pth and reproduces) else ddG["298.15"]
            qs = (qrrho(ht["thermo"]["real_freqs_cm1"]) - qrrho(ho["thermo"]["real_freqs_cm1"])) - (qrrho(pth["freqs_t"]) - qrrho(pth["freqs_o"]))
            ev["thermo"] = {"ddG_by_T": ddG, "ddG298_primary": prim, "qrrho298": ddG["298.15"] + qs, "parent_reproduces": reproduces}
            out["thermo"] = ev["thermo"]
    rp = roles.get("replica_t")
    if rp is not None and rt is not None:
        ev["replica_dE"] = rp["E_LE_kJ"] - rt["E_LE_kJ"]
    ev["lowest_declared_conformers"] = roles.get("lowest_declared_conformers")
    out["ev"] = ev
    out["certification"] = CE.evaluate(ev, fam)
    out["outcome_class"] = CE.outcome_class(out["certification"])
    return out
