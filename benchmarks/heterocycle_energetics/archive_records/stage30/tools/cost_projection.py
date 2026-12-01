"""Stage 30 cost projection (zero QM). Per-step L_geo times fitted to the measured Stage-28 Phase-A ledger (read only);
basis counts from element counts (def2-SVP: C/N/O/F 14, H 5, Si/S/Cl 18; aug-cc-pVDZ: C/N/O/F 23, H 9, Si/S/Cl 27).
Writes stage30/COST_PROJECTION.json."""
import csv, json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
L = [json.loads(l) for l in open(ROOT / "stage28/phaseA/run/ledger.jsonl")]
neu = [x for x in L if not any(t in x["unit"] for t in ("H1", "H2", "H4"))]
cat = [x for x in L if any(t in x["unit"] for t in ("H1", "H2", "H4")) and "_rep" not in x["unit"]]
def fit(rows):
    n = np.array([r["nbf"]["svp"] for r in rows], float); t = np.array([r["timing_s"]["opt"] / r["opt_steps"] for r in rows])
    b, a = np.polyfit(np.log(n / 166.0), np.log(t), 1)
    return float(np.exp(a)), float(b)
an, bn = fit(neu); ac, bc = fit(cat)
steps_n = float(np.median([x["opt_steps"] for x in neu])); steps_c = float(np.median([x["opt_steps"] for x in cat]))
hess_ratio = float(np.median([x["timing_s"]["hess"] / x["timing_s"]["opt"] for x in L if x["timing_s"]["hess"] > 0]))
sp_ratio = float(np.median([(x["timing_s"]["sp_b3lyp"] + x["timing_s"]["sp_pbe0"]) / x["timing_s"]["opt"] for x in L if x["timing_s"]["sp_pbe0"] > 0]))
THREADS, DIRECT = 4, 1.41          # direct-SCF factor measured in Stage-16 Wave 2 (production_wave2_direct_gate.json), applied to aug SPs above 326 bf
def nbf(f, h, s2, svp=True):
    hv = f - s2
    return (14 * hv + 18 * s2 + 5 * h) if svp else (23 * hv + 27 * s2 + 9 * h)
def species(heavy, h, s2, cation, starts):
    n = nbf(heavy, h + (1 if cation else 0), s2)
    a, b, st = (ac, bc, steps_c) if cation else (an, bn, steps_n)
    t_opt = a * (n / 166.0) ** b * st * starts
    aug = nbf(heavy, h + (1 if cation else 0), s2, svp=False)
    t_sp = sp_ratio * a * (n / 166.0) ** b * st * (DIRECT if aug > 326 else 1.0)
    return {"opt_ch": t_opt * THREADS / 3600, "sp_ch": t_sp * THREADS / 3600, "hess_ch": hess_ratio * t_opt / starts * THREADS / 3600,
            "nbf_svp": n, "nbf_aug": aug}
rows = list(csv.DictReader(open(ROOT / "stage30/CANDIDATE_LIBRARY_L1.csv")))
out = {"model": {"neutral_s_per_step_at_166": an, "neutral_exponent": bn, "cation_s_per_step_at_166": ac, "cation_exponent": bc,
                 "median_steps_neutral": steps_n, "median_steps_cation": steps_c, "hessian_over_opt": hess_ratio, "sp_pair_over_opt": sp_ratio,
                 "threads": THREADS, "direct_scf_factor": DIRECT, "source": "stage28/phaseA/run/ledger.jsonl (20 units, 4 threads)"}, "candidates": {}}
CATION_2START = {"L06", "L08"}                                         # rotor-bearing substituents whose cation conformer may differ
for r in rows:
    hv, h, s2, st = int(r["heavy_atoms"]), int(r["H"]), int(r["second_row"]), int(r["n_conformer_starts"])
    cs = 2 if r["id"] in CATION_2START else 1
    n0 = species(hv, h, s2, False, st); c = species(hv, h, s2, True, cs)
    one_c = c["opt_ch"] / cs
    b3 = lambda sp: sp / 2                                               # B3LYP half of the B3LYP+PBE0 SP pair
    t1 = n0["opt_ch"]                                                    # Tier 1: neutral L_geo opt (+ stability), all conformer starts
    t2 = 2 * c["opt_ch"] + b3(n0["sp_ch"]) + 2 * b3(c["sp_ch"])          # Tier 2: N1H+ and N2H+ relaxed + B3LYP/aug SPs of 3 species
    t3 = (one_c + b3(c["sp_ch"])                                         # N4H+ relaxed + SP
          + n0["hess_ch"] + 3 * c["hess_ch"] / cs                        # Hessians of the 4 relaxed species
          + 4 * b3(c["sp_ch"])                                           # PBE0 SPs of the 4 relaxed species
          + 0.9 * n0["opt_ch"] / st + 3 * 0.9 * one_c + 4 * c["sp_ch"]  # counterfactual clamp set CF_X (neutral + 3 cations) + both SPs
          + 3 * 0.9 * one_c + 3 * c["sp_ch"]                             # self-clamped cations + both SPs
          + one_c)                                                       # replica
    out["candidates"][r["id"]] = {"name": r["name"], "family": r["family"], "nbf_svp_neutral": n0["nbf_svp"], "nbf_aug_cation": c["nbf_aug"],
                                  "direct_scf_sp": c["nbf_aug"] > 326, "tier1": round(t1, 3), "tier2": round(t2, 3), "tier3": round(t3, 3)}
C = out["candidates"]
g0 = ["L02", "L03", "L04", "L05", "L09", "L12", "L13", "L14"]
core = [k for k in C if k.startswith("L") and C[k]["family"] in ("C3", "ANN", "ELEC") and k != "L15"]
ext = ["L15", "L21", "L22", "L23", "L24"]
S = lambda keys, tier: float(sum(C[k][tier] for k in keys))
t3s = sorted(C[k]["tier3"] for k in core)
out["sets"] = {"G0_probes": g0, "core_singles": core, "conditional_extension": ext}
out["phases_central"] = {"P1_G0_tier1_probes": S(g0, "tier1"), "P2_tier1_remaining_core": S([k for k in core if k not in g0], "tier1"),
                         "P2_tier2_core_exhaustive": S(core, "tier2"), "P3_tier3_three_median": 3 * float(np.median(t3s)),
                         "P3_tier3_three_most_expensive": float(sum(t3s[-3:])),
                         "P4_extension_tier1_plus_tier2": S(ext, "tier1") + S(ext, "tier2")}
ph = out["phases_central"]
out["pilot_P1_to_P3_central"] = ph["P1_G0_tier1_probes"] + ph["P2_tier1_remaining_core"] + ph["P2_tier2_core_exhaustive"] + ph["P3_tier3_three_median"]
out["pilot_P1_to_P3_high_case_tier3"] = ph["P1_G0_tier1_probes"] + ph["P2_tier1_remaining_core"] + ph["P2_tier2_core_exhaustive"] + ph["P3_tier3_three_most_expensive"]
out["uncertainty_factors"] = {"low": 0.7, "high": 1.8, "basis": "Stage-26 property packages ran 2.2x an unmeasured estimate; Stage-28 Phase A ran 0.93x its measured-rate projection; 1.8x adopted as the high factor"}
out["chemistry_only_arm_cost_per_evaluation"] = "tier1 + tier2 (a chemistry-only arm still needs the relaxed neutral for the protonation energies)"
(ROOT / "stage30/COST_PROJECTION.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out["model"], indent=1)); print(json.dumps(ph, indent=1), "P1-P3 central", round(out["pilot_P1_to_P3_central"], 2), "high-case tier3", round(out["pilot_P1_to_P3_high_case_tier3"], 2))
for k, v in C.items(): print(k, v["family"], v["nbf_svp_neutral"], v["nbf_aug_cation"], v["tier1"], v["tier2"], v["tier3"])
