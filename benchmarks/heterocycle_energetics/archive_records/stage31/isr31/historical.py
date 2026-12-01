"""Read-only adapters for completed Stage 27/28/30 QM records, normalised to the Stage-31 record format, plus the development registry
(InChIKeys of every molecule evaluated in Stages 26-30) used (i) to forbid development molecules in the prospective groups and (ii) to
reuse completed QM instead of repeating it. Nothing here writes outside stage31/."""
from __future__ import annotations

from pathlib import Path

from . import config as K
from .io import rj

S27 = K.ROOT / "stage27/run/sp"
S28 = K.ROOT / "stage28/phaseA/run/PHASE_A_RESULTS.json"
P2U = K.ROOT / "stage30/p2/run/units"
G0U = K.ROOT / "stage30/g0/run/units"
P4U = K.ROOT / "stage30/p4/run/units"
P0B = K.ROOT / "stage30/p0/library/BUILD_REPORT.json"


def state_ok(r: dict) -> bool:
    """P2/P4 V-state rule for a completed optimisation record (fields that are absent are not counted as failures)."""
    if r is None or r.get("status", "DONE") != "DONE":
        return False
    st = r.get("L_geo_stability") or {}
    ok = bool(st.get("internal_stable", True) and st.get("external_stable", True))
    le = r.get("L_E") or {}
    ok = ok and bool(le.get("converged", True)) and le.get("homo_lumo_gap_eV", 99) >= 1.0
    ok = ok and bool(r.get("graph_preserved", True)) and r.get("ring_planarity_A", 0.0) <= 0.10
    mp = r.get("mapping")
    if isinstance(mp, dict) and "proton_on_site" in mp:
        ok = ok and bool(mp["proton_on_site"])
    if isinstance(mp, dict) and "ok" in mp:
        ok = ok and bool(mp["ok"])
    return ok


def norm(r: dict, source: str, actuator_key="theta_N1N2C3_deg") -> dict:
    le, lm = r.get("L_E") or {}, r.get("L_M") or {}
    return {"uid": r.get("uid") or r.get("id"), "source": source, "status": r.get("status", "DONE"),
            "E_LE_kJ": le["E_Eh"] * K.HARTREE_KJ if le.get("E_Eh") is not None else None,
            "E_LM_kJ": lm["E_Eh"] * K.HARTREE_KJ if lm and lm.get("E_Eh") is not None else None,
            "E_Lgeo_kJ": r["E_Lgeo_Eh"] * K.HARTREE_KJ if r.get("E_Lgeo_Eh") is not None else None,
            "actuator": r.get(actuator_key), "clamp": r.get("clamp_deg"), "state_ok": state_ok(r), "conformer": r.get("tBu_rotamer"),
            "thermo": r.get("thermo"), "minimum": r.get("minimum"), "gap_eV": le.get("homo_lumo_gap_eV"),
            "xyz": str(Path(source) / "opt.xyz") if (Path(source) / "opt.xyz").exists() else None, "raw": r}


def stage27(id_: str) -> dict:
    return norm(rj(S27 / id_ / "result.json"), str(S27 / id_))


def stage30(uid: str, where=None) -> dict:
    for base in ([where] if where else [P4U, P2U, G0U]):
        f = Path(base) / uid / "result.json"
        if f.exists():
            return norm(rj(f), str(Path(base) / uid))
    raise FileNotFoundError(uid)


def stage28_species() -> dict:
    sp = rj(S28)["species"]
    return {k: {"uid": k, "source": str(S28), "E_LE_kJ": v["E_LE_Eh"] * K.HARTREE_KJ, "E_LM_kJ": v["E_LM_Eh"] * K.HARTREE_KJ if v.get("E_LM_Eh") else None,
                "actuator": v["theta"], "clamp": v.get("clamp_deg"), "state_ok": bool(v.get("state_ok")), "raw": v} for k, v in sp.items()}


def development_registry() -> dict:
    """InChIKey -> development id for every molecule computed in Stages 26-30 (the P0 build covers D0-D3 and L01-L24; L15, L22, L24 were
    enumerated but never computed and are listed as development-library members all the same: they were designed with Stage-30 knowledge)."""
    rep = rj(P0B)
    rows = rep["records"] if isinstance(rep, dict) and "records" in rep else rep
    out = {}
    for r in (rows.values() if isinstance(rows, dict) else rows):
        if isinstance(r, dict) and r.get("inchikey"):
            out[r["inchikey"]] = r["id"]
    return out
