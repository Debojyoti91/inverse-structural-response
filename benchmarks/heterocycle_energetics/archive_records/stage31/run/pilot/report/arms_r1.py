"""Read-only arms replay on Release-1 Tier 1-2 data + measured-rate Release-2 projection. Writes only to scratchpad.
CHEM prior/features were not frozen before QM: Hansch constants (Hansch, Leo & Taft, Chem. Rev. 1991) and a zero prior mean are used here,
labelled post hoc. Tier-3 cost c3 = frozen central projection (c-block + certification) x measured Tier-2 cost ratio of the group."""
import json
import sys
from pathlib import Path

import numpy as np

S31 = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31")
sys.path.insert(0, str(S31))
from isr31 import arms as AR  # noqa: E402

SP = Path(__file__).parent
col = json.load(open(SP / "r1_collect.json"))
acc = json.load(open(SP / "r1_account.json"))
proj = json.load(open(S31 / "run/PILOT_PROJECTION.json"))
alloc = {r["uid"]: r["alloc"] for r in acc["rows"]}
cpu = {r["uid"]: r["cpu"] for r in acc["rows"]}

HANSCH = {"Me": (-0.17, -0.07), "iPr": (-0.15, -0.04), "tBu": (-0.20, -0.10), "cPr": (-0.21, -0.07), "OMe": (-0.27, 0.12), "CF3": (0.54, 0.43), "H": (0.0, 0.0)}
FEAT = {"T01": ("tBu", 1, 1, 0), "T02": ("iPr", 1, 1, 0), "T03": ("tBu", 1, 1, 0), "T04": ("cPr", 1, 1, 0), "T05": ("Me", 1, 0, 0), "T06": ("OMe", 1, 1, 1),
        "Q01": ("Me", 0, 0, 0), "Q02": ("tBu", 0, 0, 0), "Q03": ("H", 1, 1, 0), "Q04": ("H", 1, 0, 0), "Q05": ("CF3", 0, 0, 0), "Q06": ("OMe", 0, 0, 1)}
PARENT_ANGLE = {"G2": None}
GUIDE = {"G1": 3.43, "G2": None}
EXCLUDE = {"Q07"}                                                     # matched reference: never in the counts

out = {"groups": {}}
for grp, G in col["groups"].items():
    fam = G["family"]
    tau = fam["tau"]
    C = {c: r for c, r in G["candidates"].items() if c not in EXCLUDE}
    if grp == "G1":
        ang0 = fam["c0"]                                                # parent N1-N2-C3 = the actuator itself
    else:
        from isr31.io import read_xyz
        x = np.array(read_xyz(S31 / "run/pilot/units/REF_neutral/opt.xyz")[1])
        a, b = x[1] - x[2], x[3] - x[2]
        ang0 = float(np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))))       # parent C2-N3-C4
        out["G2_parent_C2N3C4"] = ang0
    T, meas = {}, {}
    for c, r in C.items():
        t1 = sum(alloc.get(u, 0.0) for u in r["t1_units"] + r["t1sp_units"])
        t2 = sum(u["alloc"] or 0.0 for u in r["tier2_units"])
        t2cpu = sum(cpu.get(u["uid"], 0.0) for u in r["tier2_units"])
        pc = proj["groups"][grp]["candidates"][c]["central"]
        meas[c] = {"c1": t1, "c2": t2, "c2_cpu": t2cpu, "proj_tier1": pc["tier1"], "proj_tier2": pc["tier2"], "proj_c_block": pc["c_block"], "proj_cert": pc["certification"]}
    ratio2 = np.median([meas[c]["c2"] / meas[c]["proj_tier2"] for c in C])
    ratio2_max = max(meas[c]["c2"] / meas[c]["proj_tier2"] for c in C)
    for c, r in C.items():
        o = r["tier2"]
        sub, ann, small, pid = FEAT[c]
        sp_, sm_ = HANSCH[sub]
        t3 = (meas[c]["proj_c_block"] + meas[c]["proj_cert"]) * ratio2
        T[c] = {"c1": meas[c]["c1"], "c2": meas[c]["c2"], "c3": t3, "N": o["N"], "rho": o["rho"], "A_pred": o["A_pred"],
                "dangle_target_N": r["geom_angle_target_N"] - (ang0 if ang0 is not None else 0.0),
                "features": {"sigma_p": sp_, "sigma_m": sm_, "ann": ann, "ann_small": small, "pi_donor_O_S": pid},
                "target_met": o["class"] == "APPARENT_TARGET_MET", "e1": None}
    gc = GUIDE[grp] if GUIDE[grp] is not None else acc["by_phase"]["REF"]["alloc"] + acc["by_phase"]["REF_isr_setup"]["alloc"]
    cmp_ = AR.compare(T, tau, guidance_cost=gc, chem_prior_mean=np.zeros(len(AR.FEATURES)))
    # provisional variant: count the Tier-2 E1 flag (UNCERTIFIED) in place of a certified E1
    Tf = {c: {**v, "e1": C[c]["tier2"].get("flag") == "E1_CANDIDATE_UNCERTIFIED"} for c, v in T.items()}
    cmp_f = AR.compare(Tf, tau, guidance_cost=gc, chem_prior_mean=np.zeros(len(AR.FEATURES)))
    out["groups"][grp] = {"tau": tau, "guidance_cost": gc, "T": T, "measured_vs_projected": meas, "tier2_ratio_median": ratio2, "tier2_ratio_max": ratio2_max,
                          "replay": {k: v for k, v in cmp_.items()}, "replay_flag_variant": {k: v for k, v in cmp_f.items()},
                          "orders": {a: [row[3] for row in cmp_["curves"][a]] for a in ("ISR", "GEOM", "CHEM", "EXH")}}
json.dump(out, open(SP / "r1_arms.json", "w"), indent=1, default=float)
for grp, g in out["groups"].items():
    print(grp, "guidance", round(g["guidance_cost"], 3), "tier2 ratio median/max", round(g["tier2_ratio_median"], 3), round(g["tier2_ratio_max"], 3))
    print(" orders", g["orders"])
    print(" first target", {k: (round(v, 2) if v not in (None, float('inf')) else v) for k, v in g["replay"]["first_target_core_h"].items()})
    print(" first E1-flag(uncert)", {k: (round(v, 2) if v not in (None, float('inf')) else v) for k, v in g["replay_flag_variant"]["first_e1_core_h"].items()})
    print(" budget pts", json.dumps(g["replay"]["budget_points"]))
    print(" budget pts flag", json.dumps({k: {a: v[a] for a in v} for k, v in g["replay_flag_variant"]["budget_points"].items()}))
    print(" exh", round(g["replay"]["exhaustive_core_h"], 2))
    for c, m in g["measured_vs_projected"].items():
        print("  ", c, {k: round(v, 3) for k, v in m.items()}, "dangle", round(g["T"][c]["dangle_target_N"], 3), "c3", round(g["T"][c]["c3"], 2))
