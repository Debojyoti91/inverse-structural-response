"""Historical regression suite: reproduce completed Stage 25/27/28/30 analyses through the Stage-31 pipeline from SAVED DATA ONLY (zero QM).
  rl_cdftrsp python -B stage31/tests/test_regression.py      -> stage31/run/tests/REGRESSION.json"""
import json
import subprocess
import sys
from pathlib import Path

S31 = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31")
sys.path.insert(0, str(S31))
from isr31 import certify as CE, classify as CL, config as K, cost as C, decomp as D, evidence as EV, historical as H  # noqa: E402
from isr31.io import read_xyz, rj, wj  # noqa: E402
from isr31.qm import constraint_text  # noqa: E402

R = {}


def check(name, cond, detail=""):
    R[name] = {"pass": bool(cond), "detail": detail if isinstance(detail, (dict, list, str, int, float)) else str(detail)}
    print(("PASS " if cond else "FAIL ") + name, "" if cond else str(detail)[:400])


close = lambda a, b, tol: a is not None and b is not None and abs(a - b) <= tol
KJ = K.HARTREE_KJ
sys.path.insert(0, str(K.ROOT / "stage30/p4/code"))
import p4  # noqa: E402  (frozen; functions only)

# ---------------------------------------------------------------- R1 Stage-27 ladder -> frozen triazine family constants
d27 = lambda a, b, lvl="L_E": (H.stage27(a)["E_LE_kJ" if lvl == "L_E" else "E_LM_kJ"] - H.stage27(b)["E_LE_kJ" if lvl == "L_E" else "E_LM_kJ"])
from isr31 import isr as ISR  # noqa: E402
resp = ISR.family_response({g: (d27(f"tz{g[0]}H2", f"tz{g[0]}H1"), d27(f"tz{g[0]}H2", f"tz{g[0]}H1", "L_M")) for g in ("minus", "plus")}
                           | {"zero": (d27("tzsH2", "tzsH1"), d27("tzsH2", "tzsH1", "L_M"))}, K.TRIAZINE.dc_star)
check("R1_s_B_central_difference", close(resp["B3LYP"]["s_B"], K.TRIAZINE.s_B, 1e-4), resp["B3LYP"])
check("R1_ddelta_plus_-13.31", close(resp["B3LYP"]["ddelta_plus"], -13.31, 0.005), resp["B3LYP"]["ddelta_plus"])
check("R1_tau_is_frozen_half", close(0.5 * resp["B3LYP"]["ddelta_plus"], K.TRIAZINE.tau, 0.01), 0.5 * resp["B3LYP"]["ddelta_plus"])
check("R1_delta_rel_parent", close(d27("tzH2", "tzH1"), K.TRIAZINE.delta_rel_parent, 1e-9) and close(d27("tzH2", "tzH1", "L_M"), K.TRIAZINE.delta_rel_parent_pbe0, 1e-9))
check("R1_delta_s_parent_frozen_rounding", close(d27("tzsH2", "tzsH1"), K.TRIAZINE.delta_s_parent, 0.003), d27("tzsH2", "tzsH1"))
check("R1_reference_gate_passes_for_triazine", ISR.reference_gate(resp)["pass"], ISR.reference_gate(resp))

# ---------------------------------------------------------------- R2 Stage-25 ISR actuator re-derived through the pipeline adapter
code = (f"import json,sys; sys.path.insert(0,{str(S31)!r}); from isr31 import isr; "
        f"print(json.dumps(isr.actuator_screen('triazine124', {str(K.ROOT / 'stage23/setup')!r}, {str(S31 / 'run/tests/s23run')!r}), default=float))")
p = subprocess.run([K.PY_QM, "-B", "-c", code], capture_output=True, text=True)
try:
    act = json.loads(p.stdout.strip().splitlines()[-1])
    check("R2_actuator_is_N1N2C3", act["actuator_label"] == "Angle(N1-N2-C3)" and act["actuator_atoms"] == [0, 1, 2], act["actuator_label"])
    check("R2_retention_0.796", close(act["retention"], 0.7955813062255238, 1e-9), act["retention"])
    check("R2_dc_star_2.561", close(act["dc_star"], 2.56143, 5e-4), act["dc_star"])
except Exception as ex:  # noqa: BLE001
    check("R2_actuator_screen_ran", False, f"{ex}: {p.stderr[-800:]}")

# ---------------------------------------------------------------- R3 L21 (Stage 30 P4, Option 3) through evidence.assemble
g = lambda u: H.stage30(u, K.ROOT / "stage30/p4/run/units")
roles = {"neutral": g("T1_L21_s2"), "rel_t": g("T2_L21_N2_s1"), "rel_o": g("T2_L21_N1_s1"), "X_t": g("CS_L21_N2"), "X_o": g("CS_L21_N1"),
         "CF_t": g("CF_L21_N2"), "CF_o": g("CF_L21_N1"), "CF_neutral": g("CF_L21_neutral"), "pb_t": g("PB_L21_N2"), "pb_o": g("PB_L21_N1"),
         "hess_neutral": g("HS_L21_neutral"), "hess_t": g("HS_L21_N2"), "hess_o": g("HS_L21_N1"), "replica_t": g("RP_L21_N2"), "lowest_declared_conformers": True}
L = EV.assemble(K.TRIAZINE, roles, p4.qrrho_dG)
d, dp = L["decomp"], L["decomp_pbe0"]
frozen = rj(K.ROOT / "stage30/p4/run/P4_OPTION3_RESULTS.json")
check("R3_L21_dtheta_+1.691", close(L["dc"], 1.691, 5e-4), L["dc"])
check("R3_L21_N_-17.28", close(d["N"], -17.28, 0.005) and close(d["N"], frozen["decomposition_B3LYP"]["N_par"], 1e-9), d["N"])
check("R3_L21_A_-9.33", close(d["A"], -9.33, 0.005) and close(d["A"], frozen["decomposition_B3LYP"]["A_par"], 1e-9), d["A"])
check("R3_L21_C_-7.58", close(d["C"], -7.58, 0.005) and close(d["C"], frozen["decomposition_B3LYP"]["C_par"], 1e-9), d["C"])
check("R3_L21_R_-0.37", close(d["R"], -0.37, 0.005) and close(d["R"], frozen["decomposition_B3LYP"]["R_par"], 1e-9), d["R"])
check("R3_L21_gamma_0.540", close(d["gamma"], 0.540, 5e-4), d["gamma"])
check("R3_L21_gamma_PBE0_0.529", close(dp["gamma"], 0.529, 5e-4) and close(dp["gamma"], frozen["decomposition_PBE0"]["gamma"], 1e-9), dp["gamma"])
check("R3_L21_identity_exact", d["identity_error"] < 1e-9, d["identity_error"])
check("R3_L21_physically_consistent", all(L["consistency"].values()), L["consistency"])
check("R3_L21_E1_PASS", L["certification"]["verdict"] == "E1 (PASS)" and L["outcome_class"] == "E1" and frozen["E1_verdict"] == "E1 (PASS)",
      {"verdict": L["certification"]["verdict"], "failed": L["certification"]["failed"], "unperformed": L["certification"]["unperformed"]})
th = L["thermo"]
fv6 = frozen["criteria"]["V6"]
check("R3_L21_V6_same_as_frozen", close(th["ddG298_primary"], fv6["ddG298_stored_parent"], 1e-9) and close(th["qrrho298"], fv6["ddG298_qRRHO"], 1e-9),
      {"ddG298": th["ddG298_primary"], "qrrho": th["qrrho298"]})

# ---------------------------------------------------------------- R4 P5 (Stage 28 phase A, matched frame vs M): the frozen "failure"
sp = H.stage28_species()
s28 = rj(K.ROOT / "stage28/report/STAGE28_RESULTS.json")["phase_A"]["scaffolds"]["P5"]
dd = lambda a, b, k="E_LE_kJ": sp[a][k] - sp[b][k]
A_p5 = dd("P5sH2", "P5sH1") - dd("CF1H2", "CF1H1")
A_p5_pbe0 = dd("P5sH2", "P5sH1", "E_LM_kJ") - dd("CF1H2", "CF1H1", "E_LM_kJ")
N_p5 = dd("P5H2", "P5H1") - dd("MH2", "MH1")
N_p5_pbe0 = dd("P5H2", "P5H1", "E_LM_kJ") - dd("MH2", "MH1", "E_LM_kJ")
rho_p5 = (sp["P5"]["actuator"] - sp["M"]["actuator"]) / K.TRIAZINE.dc_star
sB28 = rj(K.ROOT / "stage28/phaseA/run/PHASE_A_RESULTS.json")["s_B_stage27"]["N2-N1"]          # Stage 28 used the unrounded Stage-27 s_B
A_pred_p5 = sB28 * (sp["P5"]["actuator"] - sp["M"]["actuator"])
resA, _ = CE.resolved(A_p5, A_p5_pbe0, 0.05)
resN, _ = CE.resolved(N_p5, N_p5_pbe0, 0.05)
q1, q2, q3 = CL.stage28_q1(rho_p5), CL.stage28_q2(A_p5, A_pred_p5, resA), CL.stage28_q3(N_p5, resN)
v = CL.stage28_verdict(rho_p5 >= 0.5, q2, q3, True)
check("R4_P5_A_-5.30", close(A_p5, s28["Q2"]["angle_contribution"]["N2-N1"]["A_b3lyp"], 1e-9) and close(A_p5, -5.30, 0.005), A_p5)
check("R4_P5_A_pred_-5.20", close(A_pred_p5, s28["Q2"]["angle_contribution"]["N2-N1"]["A_pred"], 1e-9) and close(sB28, K.TRIAZINE.s_B, 1e-4), (A_pred_p5, sB28))
check("R4_P5_N_-2.97", close(N_p5, s28["Q3"]["net"]["N2-N1"]["vs_M_b3lyp"], 1e-9), N_p5)
check("R4_P5_rho_0.38_PARTIAL", close(rho_p5, s28["Q1"]["rho"], 1e-9) and q1 == s28["Q1"]["class"], (rho_p5, q1))
check("R4_P5_Q2_AGREE_Q3_PARTIAL", q2 == "AGREE" and q3 == s28["Q3"]["class_vs_M"] == "PARTIAL", (q2, q3))
check("R4_P5_verdict_GEOMETRIC_CONTRIBUTION_ONLY", v == rj(K.ROOT / "stage28/report/STAGE28_RESULTS.json")["phase_A"]["verdicts"]["P5"] == "GEOMETRIC_CONTRIBUTION_ONLY", v)
check("R4_P5_C_R_not_identified", not any(k.startswith("Ms") and sp[k].get("E_LE_kJ") is not None for k in sp),
      "matched-frame delta_s(M; theta_M) clamp units (Ms*) were not run in Stage 28: only A and N (and their aggregate rest = N - A) are identified")

# ---------------------------------------------------------------- R5 the 19-candidate P2 screen (Tier-2 classes and uncertified flags)
P2 = rj(K.ROOT / "stage30/p2/run/P2_RESULTS.json")
G0U, P2U = K.ROOT / "stage30/g0/run/units", K.ROOT / "stage30/p2/run/units"
mism = []
for c, rec in P2["candidates"].items():
    nd = rj(K.ROOT / rec["neutral_dir"] / "result.json")
    starts = [rj(f) for f in sorted(list(G0U.glob(f"{c}_s*/result.json")) + list(P2U.glob(f"T1_{c}_s*/result.json")))]
    kept = min((s for s in starts if s.get("status") == "DONE"), key=lambda s: s["L_E"]["E_Eh"])
    th_ = kept["theta_N1N2C3_deg"]
    cats = {s: min((rj(f) for f in P2U.glob(f"T2_{c}_{s}_s*/result.json") if rj(f).get("status") == "DONE"), key=lambda r: r["L_E"]["E_Eh"]) for s in ("N1", "N2")}
    N = (cats["N2"]["L_E"]["E_Eh"] - cats["N1"]["L_E"]["E_Eh"]) * KJ - K.TRIAZINE.delta_rel_parent
    pr = ISR.predict(th_, K.TRIAZINE)
    cls = CL.tier2_class(N, K.TRIAZINE.tau)
    flag = CL.tier2_flag(cls, pr["rho"], pr["A_pred"], N)
    ok = (abs(N - rec["N_par"]) < 1e-9 and cls == rec["class"] and flag == rec.get("flag") and abs(th_ - nd["theta_N1N2C3_deg"]) < 1e-12
          and abs(pr["A_pred"] - rec["A_pred"]) < 1e-9)
    if not ok:
        mism.append({"id": c, "N": N, "N_frozen": rec["N_par"], "class": cls, "frozen": rec["class"], "flag": flag, "frozen_flag": rec.get("flag")})
check("R5_P2_19_classes_flags_N_exact", not mism and len(P2["candidates"]) == 19, mism)
flags = [CL.tier2_flag(P2["candidates"][c]["class"], P2["candidates"][c]["rho_par"], P2["candidates"][c]["A_pred"], P2["candidates"][c]["N_par"]) for c in P2["candidates"]]
check("R5_P2_E1_flag_0_E2_flag_7", flags.count("E1_CANDIDATE_UNCERTIFIED") == 0 and flags.count("E2_CANDIDATE_UNCERTIFIED") == 7, flags)

# ---------------------------------------------------------------- R6 the invalid population-sensitivity value is excluded
cv = H.stage30("CV_L21_N1_synN4", K.ROOT / "stage30/p4/run/units")
t2 = H.stage30("T2_L21_N1_s1", K.ROOT / "stage30/p4/run/units")
s1, x1 = read_xyz(K.ROOT / "stage30/p4/run/units/T2_L21_N1_s1/opt.xyz")
s2, x2 = read_xyz(K.ROOT / "stage30/p4/run/units/CV_L21_N1_synN4/opt.xyz")
mins, groups = CE.distinct_minima([{"uid": "T2_L21_N1_s1", "sym": s1, "x": x1, "E_kJ": t2["E_LE_kJ"]}, {"uid": "CV_L21_N1_synN4", "sym": s2, "x": x2, "E_kJ": cv["E_LE_kJ"]}])
G_eff, w = CE.boltzmann_G([m["E_kJ"] for m in mins])
N_pop = (g("T2_L21_N2_s1")["E_LE_kJ"] - G_eff) - K.TRIAZINE.delta_rel_parent
bogus = rj(K.ROOT / "stage30/p4/run/P4_CONF_RESULTS.json")["population_sensitivity"]["relaxed_Eel"]["N_pop"]
check("R6_one_distinct_N1H_minimum", len(mins) == 1 and groups == [["T2_L21_N1_s1", "CV_L21_N1_synN4"]] or len(mins) == 1, groups)
check("R6_population_N_equals_lowest_conformer_N", close(N_pop, -17.2787, 5e-4), N_pop)
check("R6_bogus_value_differs_by_RTln2", close(bogus - N_pop, +K.R_KJ * 298.15 * 0.6931471805599453, 1e-3), bogus)
src = "\n".join(p.read_text() for p in (S31 / "isr31").glob("*.py"))
check("R6_pipeline_never_reads_population_sensitivity", "population_sensitivity" not in src)
excl = S31 / "EXCLUSIONS.json"
check("R6_exclusion_registered", excl.exists() and any(e["field"] == "population_sensitivity" for e in rj(excl)["excluded"]))

# ---------------------------------------------------------------- R7 efficiency rule: L_geo conformer ranking == L_E ranking (Stage-30 pairs)
pairs = [("stage30/g0/run/units/L04_s1", "stage30/g0/run/units/L04_s2"), ("stage30/g0/run/units/L13_s1", "stage30/g0/run/units/L13_s2"),
         ("stage30/p2/run/units/T1_L06_s1", "stage30/p2/run/units/T1_L06_s2"), ("stage30/p2/run/units/T1_L08_s1", "stage30/p2/run/units/T1_L08_s2"),
         ("stage30/p4/run/units/T1_L21_s1", "stage30/p4/run/units/T1_L21_s2"), ("stage30/p4/run/units/T1_L23_s1", "stage30/p4/run/units/T1_L23_s2"),
         ("stage30/p2/run/units/T2_L06_N1_s1", "stage30/p2/run/units/T2_L06_N1_s2"), ("stage30/p2/run/units/T2_L06_N2_s1", "stage30/p2/run/units/T2_L06_N2_s2"),
         ("stage30/p2/run/units/T2_L08_N1_s1", "stage30/p2/run/units/T2_L08_N1_s2"), ("stage30/p2/run/units/T2_L08_N2_s1", "stage30/p2/run/units/T2_L08_N2_s2"),
         ("stage30/p4/run/units/T2_L21_N2_s1", "stage30/p4/run/units/T2_L21_N2_s2"), ("stage30/p4/run/units/T2_L23_N2_s1", "stage30/p4/run/units/T2_L23_N2_s2")]
rows = []
for a, b in pairs:
    ra, rb = rj(K.ROOT / a / "result.json"), rj(K.ROOT / b / "result.json")
    dg, de = (rb["E_Lgeo_Eh"] - ra["E_Lgeo_Eh"]) * KJ, (rb["L_E"]["E_Eh"] - ra["L_E"]["E_Eh"]) * KJ
    rows.append({"pair": Path(a).name, "dLgeo": dg, "dLE": de, "same": (dg > 0) == (de > 0) or abs(de) < 0.05})
small = [r for r in rows if abs(r["dLgeo"]) <= 5]
check("R7_Lgeo_ranking_agrees_12_of_12", all(r["same"] for r in rows), rows)
check("R7_margin_3kJ_covers_small_gap_differences", max(abs(r["dLE"] - r["dLgeo"]) for r in small) < K.CONFORMER_LE_MARGIN_KJ,
      max(abs(r["dLE"] - r["dLgeo"]) for r in small))

# ---------------------------------------------------------------- R8 cost model reproduces measured costs (zero QM)
m = C.fit_model()
ratios = []
for u, kind, nsp in (("T2_L21_N1_s1", "opt_full", 1), ("T2_L21_N2_s1", "opt_full", 1), ("CS_L21_N1", "opt_clamped", 2), ("CF_L21_N2", "opt_clamped", 2),
                     ("T1_L23_s2", "opt_full", 1), ("RP_L21_N2", "opt_replica", 1)):
    r = rj(K.ROOT / "stage30/p4/run/units" / u / "result.json")
    sym = read_xyz(K.ROOT / "stage30/p4/run/units" / u / "opt.xyz")[0]
    ratios.append(r["alloc_core_h"] / C.unit_cost(m, kind, sym, n_sp=nsp, steps=r["opt_steps"]))
for u in ("T2_L02_N1_s1", "T2_L13_N1_s1", "T2_L16_N2_s1", "T2_L01_N1_s1"):
    r = rj(K.ROOT / "stage30/p2/run/units" / u / "result.json")
    sym = read_xyz(K.ROOT / "stage30/p2/run/units" / u / "opt.xyz")[0]
    ratios.append(r["alloc_core_h"] / C.unit_cost(m, "opt_full", sym, steps=r["opt_steps"]))
import numpy as _np
check("R8_cost_model_median_10pct_each_20pct", 0.9 <= float(_np.median(ratios)) <= 1.1 and all(0.8 <= x <= 1.25 for x in ratios), [round(x, 3) for x in ratios])
check("R8_direct_scf_boundary", not C.incore(411) and C.incore(361), "411 bf direct, 361 bf in-core (measured)")

# ---------------------------------------------------------------- R9 generalised clamp text is byte-identical to the frozen G0 text for the triazine
check("R9_constraint_text_identical", constraint_text([0, 1, 2], "angle", 118.41495533453173) == f"$set\nangle 1 2 3 {118.41495533453173:.8f}\n")

wj(Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/release2/preflight/suites/REGRESSION.json"), {"n": len(R), "n_pass": sum(v["pass"] for v in R.values()), "results": R})
print(f"{sum(v['pass'] for v in R.values())}/{len(R)} PASS")
