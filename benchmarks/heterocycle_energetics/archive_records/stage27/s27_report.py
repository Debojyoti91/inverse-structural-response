"""Stage 27 (zero QM): assemble run/STAGE27_RESULTS.json from GATE_A, STAGE_B, PREDICTIONS_C, unit records and the ledger.
Applies no new rule: classifications are those written by s27_gates.py under STAGE27_CRITERIA.md and Amendment 1."""
import hashlib
import json
from pathlib import Path

S27 = Path(__file__).resolve().parent
RUN = S27 / "run"
ROOT = S27.parent
rj = lambda p: json.loads(Path(p).read_text())
opt = lambda p: rj(p) if Path(p).exists() else None
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

led = [json.loads(l) for l in (RUN / "ledger.jsonl").read_text().splitlines() if l.strip()]
ga, sb, pc = opt(RUN / "GATE_A.json"), opt(RUN / "STAGE_B.json"), opt(RUN / "PREDICTIONS_C.json")
red = rj(RUN / "REDUCTIONS.json")
par = rj(ROOT / "stage23/setup/triazine124/r0_state.json")["mwfn_r0"]["fminus"]

species = {}
for d in sorted((RUN / "sp").iterdir()):
    f = d / "result.json"
    if not f.exists():
        species[d.name] = {"complete": False}
        continue
    r = rj(f)
    stab = r.get("L_geo_stability") or opt(d / "stability_Lgeo.json")
    species[d.name] = {
        "complete": True, "protocol": r.get("protocol", "original"), "charge": r["spec"]["charge"], "clamp": r["spec"]["clamp"], "clamp_deg": r["clamp_deg"],
        "theta_N1N2C3_deg": r["theta_N1N2C3_deg"] if r["spec"]["stage"] != "A" else None, "opt_steps": r["opt_steps"],
        "L_geo_stability": None if stab is None else {k: stab[k] for k in ("converged", "internal_stable", "external_stable")},
        "L_E_stability_original_protocol": None if r.get("protocol") == "A1" else {k: r["L_E"].get(k) for k in ("internal_stable", "external_stable")},
        "L_E_converged": r["L_E"]["converged"], "L_E_gap_eV": r["L_E"].get("homo_lumo_gap_eV"), "L_M_done": r["L_M"] is not None,
        "mapping": r["mapping"], "imag_cm1": None if r["thermo"] is None else r["thermo"]["imag_cm1"],
        "lowest_real_cm1": None if r["thermo"] is None else r["thermo"]["lowest_real_cm1"][:3],
        "sym_number": None if r["thermo"] is None else r["thermo"]["sym_number"], "conformers": r["conformers"], "pucker_A": r["pucker"],
        "nbf": r["nbf"]}

theta = {i: species[i]["theta_N1N2C3_deg"] for i in species if species[i].get("theta_N1N2C3_deg") is not None}
clamp_err = {i: theta[i] - species[i]["clamp_deg"] for i in theta if species[i]["clamp_deg"] is not None}

# pyridine pucker comparison (criteria section 6): same family if the sp3-carbon displacement pattern keeps or mirrors its signs
def pucker_family(a, b):
    if not a or not b or len(a) != len(b):
        return None
    sa = [1 if v > 0.1 else -1 if v < -0.1 else 0 for v in a]
    sb_ = [1 if v > 0.1 else -1 if v < -0.1 else 0 for v in b]
    return "same" if sa == sb_ else "mirror (same family, opposite face)" if sa == [-s for s in sb_] else "changed"

pucker = {b: {"neutral": species[b]["pucker_A"], "cation": species[b + "H"]["pucker_A"],
              "family": pucker_family(species[b]["pucker_A"], species[b + "H"]["pucker_A"])} for b in ("cpp", "thq") if species.get(b + "H", {}).get("complete")}

# post hoc (not predeclared, no classification depends on it): harmonic reading of the strain effect from theta0 data only.
# Each relaxed cation k has its own N1-N2-C3 angle theta_k; the theta0 self-clamp penalty gives k_eff = 2 dE / (theta0 - theta_k)^2,
# and d[E_i - E_j]/dtheta at theta0 = k_i (theta0 - theta_i) - k_j (theta0 - theta_j).
post_hoc = None
if sb is not None:
    KJ = 2625.4996
    E = lambda i: rj(RUN / "sp" / i / "result.json")["L_E"]["E_Eh"] * KJ
    t0 = theta["tz"]
    cat = {k: {"theta_relaxed_deg": theta[f"tzH{k[1]}"], "theta0_minus_theta_k_deg": t0 - theta[f"tzH{k[1]}"],
               "self_clamp_penalty_kJ": E(f"tzsH{k[1]}") - E(f"tzH{k[1]}")} for k in ("N1", "N2", "N4")}
    for v in cat.values():
        d = v["theta0_minus_theta_k_deg"]
        v["k_eff_kJ_per_deg2"] = 2 * v["self_clamp_penalty_kJ"] / d ** 2
        v["k_eff_Eh_per_rad2"] = v["k_eff_kJ_per_deg2"] * (180 / 3.141592653589793) ** 2 / KJ
        v["well_determined"] = abs(d) >= 2.0
    slope = lambda i, j: cat[i]["k_eff_kJ_per_deg2"] * cat[i]["theta0_minus_theta_k_deg"] - cat[j]["k_eff_kJ_per_deg2"] * cat[j]["theta0_minus_theta_k_deg"]
    post_hoc = {"label": "POST HOC, not predeclared", "theta0_deg": t0, "cations": cat,
                "harmonic_s_B_kJ_per_deg": {f"{i}-{j}": slope(i, j) for i, j in (("N2", "N1"), ("N4", "N1"), ("N2", "N4"))},
                "measured_s_B_kJ_per_deg": {k: v["s_B_kJ_per_deg"] for k, v in sb["quantitative_control"].items()},
                "relaxed_vs_selfclamped_dE_N2_N1_kJ": {"relaxed": E("tzH2") - E("tzH1"), "self_clamped_theta0": E("tzsH2") - E("tzsH1")},
                "neutral_clamp_penalty_kJ": {"theta_plus": E("tzp") - E("tz"), "theta_minus": E("tzm") - E("tz"),
                                             "stage25_harmonic_k_act_0.6060": 0.5 * 0.6060 * 0.0447054 ** 2 * KJ}}

spent = sum(r["alloc_core_h"] for r in led)
cost = {"spent_alloc_core_h": spent, "spent_cpu_core_h": sum(r.get("cpu_core_h", 0) for r in led), "ceiling_primary": 10.0,
        "by_stage": {s: sum(r["alloc_core_h"] for r in led if r.get("stage") == s) for s in ("A", "B", "C")},
        "stability_fix_Lgeo": sum(r["alloc_core_h"] for r in led if r["unit"].startswith("stab_Lgeo_")),
        "per_unit": {r["unit"]: round(r["alloc_core_h"], 4) for r in led if r["kind"] != "meta"},
        "failed_units": [r["unit"] for r in led if r["unit"].endswith("_FAILED")]}

frozen = rj(S27 / "freeze/FREEZE_SHA256.json")
am1 = rj(S27 / "freeze/AMENDMENT_1_SHA256.json")["sha256"]
code_hash = {"s27.py": {"now": sha(S27 / "s27.py"), "amendment_1": am1["s27.py"]},
             "s27_gates.py": {"now": sha(S27 / "s27_gates.py"), "amendment_1": am1["s27_gates.py"]},
             "STAGE27_CRITERIA.md": {"now": sha(S27 / "STAGE27_CRITERIA.md"),
                                     "frozen": frozen.get("sha256", frozen).get("STAGE27_CRITERIA.md") if isinstance(frozen.get("sha256", frozen), dict) else None}}

primary_stop = opt(RUN / "PRIMARY_STOP.json")
trig = {"B_T1_gateA_fail_or_not_evaluable": ga is None or ga["gate"] != "PASS",
        "B_T2_no_resolved_ddelta": None if sb is None else bool(sb["backup_trigger_B_T2"]),
        "B_T3_budget_stop_before_stage_B_complete": primary_stop is not None and "budget" in primary_stop.get("reason", "")}
backup_required = any(bool(v) for v in trig.values())

res = {"gate_A": ga, "stage_B": sb, "predictions_C_written_not_tested": pc,
       "fukui_f_minus_parent_stage23": {"N1": par[0], "N2": par[1], "N4": par[3]},
       "theta_N1N2C3_deg": theta, "clamp_realised_minus_target_deg": clamp_err,
       "pyridine_pucker_check": pucker, "post_hoc_harmonic_analysis": post_hoc, "species": species,
       "reductions": red["applied"], "stage_C": "NOT RUN (reduction R4; Amendment 1 projection)", "mca": "NOT RUN (reduction R1)",
       "primary_stop": primary_stop, "backup_triggers": trig, "backup_required": backup_required,
       "cost": cost, "code_hashes": code_hash, "integrity": opt(RUN / "INTEGRITY.json")}
(RUN / "STAGE27_RESULTS.json").write_text(json.dumps(res, indent=1, default=float))
print(json.dumps({k: res[k] for k in ("post_hoc_harmonic_analysis", "theta_N1N2C3_deg","clamp_realised_minus_target_deg", "pyridine_pucker_check", "backup_triggers", "backup_required", "cost", "code_hashes")},
                 indent=1, default=float))
