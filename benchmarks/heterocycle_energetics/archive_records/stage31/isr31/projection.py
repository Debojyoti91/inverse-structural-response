"""Measured-rate projection of the proposed first validation run (zero QM) -> stage31/run/PILOT_PROJECTION.json.

Per unit: cost.unit_cost on the Tier-0 geometry (def2-SVP / aug-cc-pVDZ basis counts; in-core vs direct SCF by the measured boundary).
Scenario assumptions (central / high) are explicit below; they set how many Tier-3 blocks run, which depends on Tier-2 outcomes."""
from __future__ import annotations

import json

from . import config as K
from . import cost as C
from .io import read_xyz, rj, wj

T2N_STEPS = (3, 6)                       # re-convergence of an already converged neutral
SCEN = {"G1": {"c_blocks": (["T01", "T02", "T03", "T06"], ["T01", "T02", "T03", "T04", "T06"]), "cert": (["T01", "T03"], ["T01", "T02", "T03"])},
        "G2": {"c_blocks": (["Q01", "Q02", "Q06"], ["Q01", "Q02", "Q03", "Q05", "Q06"]), "cert": (["Q02"], ["Q01", "Q02", "Q03"])}}


def historical_isr_guidance():
    """Cost of the triazine ISR guidance actually paid in Stages 23 and 27 (setup + parent clamp ladder + parent relaxed cations)."""
    s23 = [json.loads(l) for l in (K.ROOT / "stage23/run/ledger.jsonl").read_text().splitlines()]
    setup = sum(x["alloc_core_h"] for x in s23 if x["unit"].startswith("setup_triazine124"))
    s27 = [json.loads(l) for l in (K.ROOT / "stage27/run/ledger.jsonl").read_text().splitlines()]
    ladder_ids = {"sp_tz", "sp_tzH1", "sp_tzH2", "sp_tzsH1", "sp_tzsH2", "sp_tzpH1", "sp_tzpH2", "sp_tzmH1", "sp_tzmH2"}
    ladder = sum(x["alloc_core_h"] for x in s27 if x["unit"] in ladder_ids)
    return {"isr_setup_stage23": setup, "parent_ladder_stage27": ladder, "total": setup + ladder,
            "setup_units": [x["unit"] for x in s23 if x["unit"].startswith("setup_triazine124")]}


def isr_setup_projection(sym):
    """Scale the measured Stage-23 triazine setup (same protocol) by aug basis^3.1 x stencil points (6N)."""
    g = historical_isr_guidance()
    tri = read_xyz(K.ROOT / "stage23/inputs/triazine124.xyz")[0]
    f = (C.nbf(sym, "aug") / C.nbf(tri, "aug")) ** 3.07 * (len(sym) / len(tri))
    return g["isr_setup_stage23"] * f, g["isr_setup_stage23"] * f * 1.3


def project():
    m = C.fit_model()
    out = {"model": {k: v for k, v in m.items() if k != "threads"}, "groups": {}}
    for grp, lib, fam in (("G1", "group1", "124triazine"), ("G2", "group2", "pyrimidine")):
        br = rj(K.LIB / lib / "build" / "BUILD_REPORT.json")["records"]
        rows = {}
        for cid, rec in br.items():
            if not rec["valid"]:
                continue
            sym = read_xyz(K.ROOT / rec["neutral_starts"][0]["file"])[0]
            cat = sym + ["H"]
            ns = len(rec["neutral_starts"])
            fams = len({s["rotor_label"] for s in rec["neutral_starts"]})
            r = {"heavy_atoms": rec["heavy_atoms"], "nbf_svp": C.nbf(sym, "svp"), "nbf_aug_cation": C.nbf(cat, "aug"), "aug_incore": C.incore(C.nbf(cat, "aug")),
                 "n_starts": ns, "rotor_families": fams}
            for i, case in enumerate(("central", "high")):
                t1 = ns * C.unit_cost(m, "opt_lgeo", sym, case)
                t1sp = (min(ns, 2) if i == 0 else ns) * C.unit_cost(m, "sp", sym, case) if ns > 1 else 0.0
                t2n = C.unit_cost(m, "opt_full", sym, case, steps=T2N_STEPS[i])
                seeds = fams if i == 0 else max(fams, min(ns, 3))
                t2c = 2 * seeds * C.unit_cost(m, "opt_full", cat, case)
                cblk = 4 * C.unit_cost(m, "opt_clamped", cat, case, n_sp=2) + (1 if i == 0 else 2) * C.unit_cost(m, "opt_clamped", sym, case, n_sp=2)
                cert = 2 * C.unit_cost(m, "sp", cat, case) + C.unit_cost(m, "hess", sym, case) + 2 * C.unit_cost(m, "hess", cat, case) \
                    + C.unit_cost(m, "opt_replica", cat, case)
                r[case] = {"tier1": t1 + t1sp, "tier2": t2n + t2c, "c_block": cblk, "certification": cert}
            rows[cid] = r
        g = {"candidates": rows}
        parent = "Q00" if grp == "G2" else None
        cand = [c for c in rows if c != parent]
        for i, case in enumerate(("central", "high")):
            t12 = sum(rows[c][case]["tier1"] + rows[c][case]["tier2"] for c in cand)
            cb = sum(rows[c][case]["c_block"] for c in SCEN[grp]["c_blocks"][i])
            ce = sum(rows[c][case]["certification"] for c in SCEN[grp]["cert"][i])
            ref = 0.0
            if parent:
                psym = read_xyz(K.ROOT / br[parent]["neutral_starts"][0]["file"])[0]
                pc = psym + ["H"]
                ref = isr_setup_projection(psym)[i] + C.unit_cost(m, "opt_full", psym, case, n_sp=2) \
                    + 2 * C.unit_cost(m, "opt_full", pc, case, n_sp=2) + 6 * C.unit_cost(m, "opt_clamped", pc, case, n_sp=2) + 2 * C.unit_cost(m, "hess", pc, case)
            g[case] = {"reference": ref, "tier1_tier2_exhaustive": t12, "tier3_c_blocks": cb, "tier3_certification": ce, "total": ref + t12 + cb + ce,
                       "c_block_candidates": SCEN[grp]["c_blocks"][i], "certified_candidates": SCEN[grp]["cert"][i]}
        out["groups"][grp] = g
    out["isr_guidance_cost"] = {"G1_historical_triazine": historical_isr_guidance(), "G2": "the Group-2 reference row (paid prospectively)"}
    out["totals"] = {case: sum(out["groups"][g][case]["total"] for g in ("G1", "G2")) for case in ("central", "high")}
    wj(K.RUN / "PILOT_PROJECTION.json", out)
    return {"G1": {c: out["groups"]["G1"][c] for c in ("central", "high")}, "G2": {c: out["groups"]["G2"][c] for c in ("central", "high")},
            "totals": out["totals"], "isr_guidance": out["isr_guidance_cost"]}
