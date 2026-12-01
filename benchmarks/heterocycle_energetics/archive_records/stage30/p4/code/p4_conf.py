"""Stage 30 P4 Amendment 4: L21 N1H+ syn-N4 conformational validation (P4_AMENDMENT_4.md). rl_cdftrsp python, -B. Writes only under stage30/p4/run.
Optimisation units run the frozen p4.run_unit with the input supplied here (new uids, so the frozen selectors and reports are unaffected).
  project              zero QM -> run/CONF_PROJECTION.json
  unit <uid>           CV_L21_N1_synN4 | CVS_L21_N1_synN4 | CVF_L21_N1_synN4 | CVH_L21_N1_synN4
  classify             zero QM: CV class and branch
  drive                CV -> branch (Amendment 4 section 4); strict reservation 44.60 (ceiling 45.10); AC power only
  report               zero QM -> run/P4_CONF_RESULTS.json"""
import json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P             # noqa: E402  (frozen)
import p4_option3 as O     # noqa: E402  (frozen; v2_agree, a_pred, qrrho helpers)

G = P.G
CEIL, STOP, LANES = 45.10, 44.60, 2
CV, CVS, CVF, CVH = "CV_L21_N1_synN4", "CVS_L21_N1_synN4", "CVF_L21_N1_synN4", "CVH_L21_N1_synN4"
UNITS = [CV, CVS, CVF, CVH]
PLAN = P.RUN / "PLAN_CONF.json"
KJ = P.HARTREE_KJ
U_NUM = 0.05
RT298 = P.R_KJ * 298.15
COMPETITIVE = RT298 * np.log(10)                                      # 5.71 kJ/mol
STEP_S = 52.3


# ---------------------------------------------------------------------- inputs
def theta_x():
    return P.kept_neutral("L21")["theta_N1N2C3_deg"]


def conf_input(uid):
    """syn-N4 neutral (T1_L21_s1) + proton on N1 by the frozen attach rule; clamp per unit."""
    sym0, xn = G.read_xyz(P.RUN / "units" / "T1_L21_s1" / "opt.xyz")
    sym, x = P.P2M.attach(list(sym0), xn, P.SITES["N1"], "H")
    clamp = {CV: None, CVS: theta_x(), CVF: P.TH0}[uid]
    return sym, x, 1, P.SITES["N1"], clamp, "opt_pbe0"


def run_hess(uid):
    out = P.RUN / "units" / uid / "result.json"
    if out.exists():
        return
    w0, c0 = time.time(), time.process_time()
    rec = {"uid": uid, "threads": P.THREADS, "kind": "hess", "charge": 1, "species_uid": CV}
    try:
        sym, x = G.read_xyz(P.RUN / "units" / CV / "opt.xyz")
        _, mf = G.mol_rks(sym, x, 1, "def2-svp", "b3lyp", 4)
        mf.kernel()
        hs = P.hessian_thermo(mf)
        big = [v for v in hs["imag_cm1"] if v > 30.0]
        rec.update({"status": "DONE", "thermo": hs, "minimum": "VERIFIED_MINIMUM" if not big else "NOT_A_MINIMUM", "imag_gt_30i": big})
    except Exception as ex:
        rec.update({"status": "FAILED_TECHNICAL", "error": f"{type(ex).__name__}: {ex}"})
    rec["wall_s"], rec["cpu_s"] = time.time() - w0, time.process_time() - c0
    rec["alloc_core_h"] = rec["wall_s"] * P.THREADS / 3600
    rec["cpu_over_wall"] = rec["cpu_s"] / max(rec["wall_s"], 1e-9)
    G.wj(out, rec)
    with (P.RUN / "ledger.jsonl").open("a") as h:
        h.write(json.dumps({k: rec[k] for k in ("uid", "status", "wall_s", "cpu_s", "threads", "alloc_core_h", "cpu_over_wall")}
                           | {"time": time.strftime("%Y-%m-%dT%H:%M:%S")}) + "\n")
    print(json.dumps({k: rec.get(k) for k in ("uid", "status", "minimum", "alloc_core_h")}))


def run(uid):
    if uid == CVH:
        return run_hess(uid)
    frozen = P.species_input
    P.species_input = lambda u: conf_input(u) if u in (CV, CVS, CVF) else frozen(u)
    P.run_unit(uid)


# ---------------------------------------------------------------------- projection (measured P4 L21 unit costs)
def base_projection(uid, case=0):
    a = lambda u: P.res(u)["alloc_core_h"]
    extra = 9 * STEP_S * 4 / 3600
    return {CV: (a("T2_L21_N1_s1") + a("PB_L21_N1"), a("T2_L21_N2_s2") + a("PB_L21_N1")),
            CVS: (a("CS_L21_N1"), a("CS_L21_N1") + extra), CVF: (a("CF_L21_N1"), a("CF_L21_N1") + extra),
            CVH: (a("HS_L21_N1"), a("HS_L21_N2"))}[uid][case]


def ratio(k):
    kind = lambda u: "hess" if u == CVH else "opt"
    v = [P.res(u)["alloc_core_h"] / base_projection(u) for u in UNITS
         if kind(u) == k and P.res(u) and P.res(u).get("status") == "DONE" and P.res(u).get("cpu_over_wall", 0) > 3.0]
    return float(np.median(v)) if v else 1.0


def projection(uid):
    return base_projection(uid) * ratio("hess" if uid == CVH else "opt")


def project():
    s = P.spent()
    u = {x: [base_projection(x, 0), base_projection(x, 1)] for x in UNITS}
    br = {"converged_or_not_competitive": [CV], "higher_competitive": [CV, CVH, CVS, CVF], "lower": [CV, CVS, CVF, CVH]}
    out = {"spent": s, "ceiling": CEIL, "stop": STOP, "headroom_to_stop": STOP - s, "units": u,
           "branches_new_spend": {b: [sum(u[x][k] for x in xs) for k in (0, 1)] for b, xs in br.items()},
           "lower_after_pair": [u[CV][k] + u[CVS][k] + u[CVF][k] for k in (0, 1)], "higher_after_hess": [u[CV][k] + u[CVH][k] for k in (0, 1)]}
    out["branches_cumulative"] = {b: [s + v for v in vs] for b, vs in out["branches_new_spend"].items()}
    G.wj(P.RUN / "CONF_PROJECTION.json", out)
    print(json.dumps(out, indent=1))
    return out


# ---------------------------------------------------------------------- classification
def classify():
    r, k = P.res(CV), P.res("T2_L21_N1_s1")
    if not r:
        return {"class": "NOT_RUN"}
    if r.get("status") != "DONE" or not P.state_ok(r):
        return {"class": "UNRESOLVED", "reason": "technical failure or state check failed", "status": r.get("status"), "state_ok": P.state_ok(r)}
    dE = (r["L_E"]["E_Eh"] - k["L_E"]["E_Eh"]) * KJ
    dLgeo = (r["E_Lgeo_Eh"] - k["E_Lgeo_Eh"]) * KJ
    rot = r["tBu_rotamer"]
    if rot == "syn-N2" and abs(dE) <= U_NUM:
        c = "CONVERGED_TO_ORIGINAL"
    elif dE < -U_NUM:
        c = "DISTINCT_LOWER"
    elif dE > U_NUM:
        c = "DISTINCT_HIGHER"
    else:
        c = "DISTINCT_DEGENERATE"
    out = {"class": c, "dE_LE_kJ": dE, "dE_Lgeo_kJ": dLgeo, "final_rotamer": rot, "dihedrals": r["N2-C3-Cq-Cme_deg"],
           "theta": r["theta_N1N2C3_deg"], "theta_original": k["theta_N1N2C3_deg"], "competitive": bool(c != "CONVERGED_TO_ORIGINAL" and dE <= COMPETITIVE),
           "competitive_threshold_kJ": COMPETITIVE}
    if r.get("L_M") and P.res("PB_L21_N1"):
        out["dE_PBE0_kJ"] = (r["L_M"]["E_Eh"] - P.res("PB_L21_N1")["L_M"]["E_Eh"]) * KJ
    return out


def dG298_cv():
    h, h0 = P.res(CVH), P.res("HS_L21_N1")
    if not (h and h.get("status") == "DONE"):
        return None
    return (P.res(CV)["L_E"]["E_Eh"] + h["thermo"]["Gcorr_Eh"] - P.res("T2_L21_N1_s1")["L_E"]["E_Eh"] - h0["thermo"]["Gcorr_Eh"]) * KJ


# ---------------------------------------------------------------------- driver
def launch(uid):
    env = {**os.environ, "OMP_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4"}
    return subprocess.Popen([sys.executable, "-B", str(Path(__file__).resolve()), "unit", uid], cwd=str(P.P4), env=env,
                            stdout=open(P.RUN / "logs" / f"{uid}.log", "w"), stderr=subprocess.STDOUT)


def wait_ac(plan):
    while not P.on_ac():
        plan["ac_waits"].append(time.strftime("%H:%M:%S"))
        G.wj(PLAN, plan)
        time.sleep(30)


def run_set(uids, plan, tag):
    """Launch `uids` together (all-or-nothing reservation), wait for all."""
    todo = [u for u in uids if not (P.RUN / "units" / u / "result.json").exists()]
    if not todo:
        return True
    wait_ac(plan)
    proj = {u: projection(u) for u in todo}
    ok = P.spent() + sum(proj.values()) <= STOP
    plan["decisions"].append({"phase": tag, "uids": todo, "time": time.strftime("%H:%M:%S"), "spent": P.spent(), "projection": proj, "launch": ok})
    G.wj(PLAN, plan)
    if not ok:
        for u in todo:
            P.mark(u, "NOT_RUN_BUDGET", projection=proj[u])
        return False
    procs = [launch(u) for u in todo]
    for p in procs:
        p.wait()
    return True


def drive():
    (P.RUN / "logs").mkdir(parents=True, exist_ok=True)
    plan = {"started": time.strftime("%Y-%m-%dT%H:%M:%S"), "amendment": "P4_AMENDMENT_4", "ceiling": CEIL, "stop": STOP, "decisions": [], "ac_waits": []}
    run_set([CV], plan, "CV")
    c = classify()
    plan["classification"] = c
    G.wj(PLAN, plan)
    if c["class"] == "DISTINCT_LOWER":
        plan["branch"] = "lower: CVS+CVF pair, then CVH"
        run_set([CVS, CVF], plan, "PAIR")
        run_set([CVH], plan, "CVH")
    elif c["class"] in ("DISTINCT_HIGHER", "DISTINCT_DEGENERATE") and c["competitive"]:
        plan["branch"] = "higher competitive: CVH, then CVS+CVF if minimum and dG298 <= 5.71"
        run_set([CVH], plan, "CVH")
        h = P.res(CVH)
        g = dG298_cv()
        plan["dG298_CV_minus_original"] = g
        if h and h.get("minimum") == "VERIFIED_MINIMUM" and g is not None and g <= COMPETITIVE:
            run_set([CVS, CVF], plan, "PAIR")
        else:
            plan["pair"] = "not launched (not a verified minimum or dG298 > 5.71)"
    else:
        plan["branch"] = f"stop ({c['class']}, competitive={c.get('competitive')})"
    plan["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    G.wj(PLAN, plan)
    (P.RUN / "CONF_DONE").write_text(plan["finished"])


# ---------------------------------------------------------------------- report (zero QM)
def ok(u):
    r = P.res(u)
    return bool(r and r.get("status") == "DONE" and P.state_ok(r))


def lowest(cands, method="L_E"):
    """(uid, E kJ/mol) of the lowest L_E candidate; PBE0 energies follow the L_E selection."""
    c = [u for u in cands if ok(u)]
    if not c:
        return None, None
    u = min(c, key=lambda v: P.res(v)["L_E"]["E_Eh"])
    return u, P.res(u)[method]["E_Eh"] * KJ if P.res(u).get(method) else None


def boltz(E):
    E = np.asarray([e for e in E if e is not None], float)
    m = E.min()
    return float(m - RT298 * np.log(np.exp(-(E - m) / RT298).sum())), [float(w) for w in np.exp(-(E - E.min()) / RT298) / np.exp(-(E - E.min()) / RT298).sum()]


def report():
    out = {"amendment": "P4_AMENDMENT_4", "historical_verdict": G.rj(P.RUN / "P4_OPTION3_RESULTS.json")["E1_verdict"], "classification": classify()}
    e = lambda u, m="L_E": P.res(u)[m]["E_Eh"] * KJ
    n2 = {"rel": "T2_L21_N2_s1", "X": "CS_L21_N2", "CF": "CF_L21_N2"}
    n1c = {"rel": ["T2_L21_N1_s1", CV], "X": ["CS_L21_N1", CVS], "CF": ["CF_L21_N1", CVF]}
    sel = {k: lowest(v)[0] for k, v in n1c.items()}
    out["N1H+_selected"] = sel
    out["N1H+_energies_LE_kJ_rel_original"] = {k: {u: (e(u) - e(v[0])) if ok(u) else (P.res(u) or {}).get("status", "NOT_RUN") for u in v} for k, v in n1c.items()}
    relaxed_changed = sel["rel"] == CV
    det = sel["rel"] is not None and sel["X"] is not None and sel["CF"] is not None
    if relaxed_changed and not (ok(CVS) and ok(CVF)):
        det = False
    # consistency: clamped selections must use the same rotamer family as the relaxed one when the relaxed one changed
    d = None
    if det:
        dr = e(n2["rel"]) - e(sel["rel"])
        sX = e(n2["X"]) - e(sel["X"])
        sCF = e(n2["CF"]) - e(sel["CF"])
        d = {"delta_rel": dr, "N_par": dr - P.DELTA_TZ, "delta_s_X": sX, "delta_s_CF": sCF, "A_par": sX - sCF, "C_par": sCF - P.DELTA_TZ_S,
             "R_par": (dr - sX) - (P.DELTA_TZ - P.DELTA_TZ_S)}
        d["sum"] = d["A_par"] + d["C_par"] + d["R_par"]
        d["gamma"] = d["A_par"] / d["N_par"]
        d["A_pred"] = O.a_pred()
        d["V2_AGREE"] = O.v2_agree(d["A_par"], d["A_pred"])
        d["V4"] = bool(d["A_par"] < 0 and d["N_par"] < 0 and d["gamma"] >= 0.5)
        d["V3_tau"] = d["N_par"] <= P.TAU
        # PBE0 with the same selection (relaxed N1 PBE0 from PB_L21_N1 for the original, from CV's L_M for syn-N4)
        rel1_pb = P.res("PB_L21_N1")["L_M"]["E_Eh"] * KJ if sel["rel"] == "T2_L21_N1_s1" else e(CV, "L_M")
        dr_pb = P.res("PB_L21_N2")["L_M"]["E_Eh"] * KJ - rel1_pb
        A_pb = (e(n2["X"], "L_M") - e(sel["X"], "L_M")) - (e(n2["CF"], "L_M") - e(sel["CF"], "L_M"))
        d["PBE0"] = {"N_par": dr_pb - P.DELTA_TZ_PBE0, "A_par": A_pb}
        d["PBE0"]["gamma"] = A_pb / d["PBE0"]["N_par"]
    out["conformer_consistent"] = d
    out["determinate"] = det
    # unchanged?
    hist = G.rj(P.RUN / "P4_OPTION3_RESULTS.json")["decomposition_B3LYP"]
    out["unchanged_vs_historical"] = bool(d and abs(d["A_par"] - hist["A_par"]) < 1e-9 and abs(d["N_par"] - hist["N_par"]) < 1e-9)
    # population sensitivity (relaxed with E_el and G298; clamps with E_el where both rotamers exist)
    pop = {}
    if ok(CV):
        Ge, w = boltz([e("T2_L21_N1_s1"), e(CV)])
        pop["relaxed_Eel"] = {"weights_[synN2,synN4]": w, "N_pop": (e(n2["rel"]) - Ge) - P.DELTA_TZ}
        g = dG298_cv()
        if g is not None:
            pop["relaxed_G298"] = {"dG298_kJ": g, "weights_[synN2,synN4]": boltz([0.0, g])[1]}
        if ok(CVS) and ok(CVF):
            GX, wX = boltz([e("CS_L21_N1"), e(CVS)])
            GF, wF = boltz([e("CF_L21_N1"), e(CVF)])
            A_pop = (e(n2["X"]) - GX) - (e(n2["CF"]) - GF)
            pop["clamps_Eel"] = {"weights_thetaX": wX, "weights_theta0": wF, "A_pop": A_pop, "gamma_pop": A_pop / pop["relaxed_Eel"]["N_pop"],
                                 "dE_CVS_minus_CS_kJ": e(CVS) - e("CS_L21_N1"), "dE_CVF_minus_CF_kJ": e(CVF) - e("CF_L21_N1")}
    out["population_sensitivity"] = pop
    # revised conclusion
    cls = out["classification"]["class"]
    if cls in ("NOT_RUN", "UNRESOLVED"):
        concl = "E1_UNRESOLVED_UNDER_CONFORMATIONAL_REASSESSMENT"
    elif not relaxed_changed:
        if d and not out["unchanged_vs_historical"] and not d["V4"]:
            concl = "NOT_E1_UNDER_CONFORMATIONAL_REASSESSMENT (clamped syn-N4 lower; gamma' < 0.5)"
        elif d and not out["unchanged_vs_historical"]:
            concl = "E1_CONCLUSION_VALIDATED (clamped syn-N4 changes A; criteria re-evaluated in conformer_consistent)"
        else:
            concl = "E1_CONCLUSION_CONFORMATIONALLY_VALIDATED (lowest N1H+ unchanged)"
    else:
        concl = lower_branch(out, d)
    out["revised_conclusion"] = concl
    led = [json.loads(l) for l in (P.RUN / "ledger.jsonl").read_text().splitlines()]
    mine = [x for x in led if x["uid"] in UNITS]
    out["cost"] = {"new_alloc_core_h": sum(x["alloc_core_h"] for x in mine), "new_cpu_core_h": sum(x["cpu_s"] for x in mine) / 3600,
                   "P4_total_alloc_core_h": sum(x["alloc_core_h"] for x in led), "P4_total_cpu_core_h": sum(x["cpu_s"] for x in led) / 3600,
                   "units": {x["uid"]: {"alloc_core_h": x["alloc_core_h"], "cpu_over_wall": x["cpu_over_wall"], "time": x["time"]} for x in mine},
                   "not_launched": {u: P.res(u)["status"] for u in UNITS if P.res(u) and P.res(u).get("status") not in ("DONE", "FAILED_TECHNICAL")}}
    out["units"] = {u: ({k: P.res(u).get(k) for k in ("status", "opt_steps", "theta_N1N2C3_deg", "tBu_rotamer", "N2-C3-Cq-Cme_deg", "ring_planarity_A", "pucker_A",
                                                      "graph_preserved", "mapping", "L_geo_stability", "minimum", "imag_gt_30i")}
                        | ({"gap_eV": P.res(u)["L_E"]["homo_lumo_gap_eV"]} if P.res(u).get("L_E") else {})
                        | ({"lowest_real_cm1": P.res(u)["thermo"]["lowest_real_cm1"]} if P.res(u).get("thermo") else {})) if P.res(u) else None for u in UNITS}
    G.wj(P.RUN / "P4_CONF_RESULTS.json", out)
    print(json.dumps({k: out[k] for k in ("classification", "N1H+_selected", "revised_conclusion", "population_sensitivity", "cost")}, indent=1, default=str))


def lower_branch(out, d):
    """DISTINCT_LOWER: re-apply V2-V7 with the new N1H+ (Amendment 4 section 5)."""
    if d is None:
        return "E1_UNRESOLVED_UNDER_CONFORMATIONAL_REASSESSMENT (clamped syn-N4 units missing)"
    failed, missing = [], []
    pb = d["PBE0"]
    res_N = abs(d["N_par"]) >= max(1.0, 3 * U_NUM) and np.sign(pb["N_par"]) == np.sign(d["N_par"]) and abs(pb["N_par"]) >= 1 and abs(d["N_par"] - pb["N_par"]) < abs(d["N_par"])
    res_A = abs(d["A_par"]) >= max(1.0, 3 * U_NUM) and np.sign(pb["A_par"]) == np.sign(d["A_par"]) and abs(pb["A_par"]) >= 1 and abs(d["A_par"] - pb["A_par"]) < abs(d["A_par"])
    if not (d["V3_tau"] and res_N):
        failed.append("V3")
    if not (d["V2_AGREE"] and res_A):
        failed.append("V2")
    if not d["V4"]:
        failed.append("V4")
    if not (abs(d["N_par"] - pb["N_par"]) <= max(1.0, 0.25 * abs(d["N_par"])) and abs(d["A_par"] - pb["A_par"]) <= max(1.0, 0.25 * abs(d["A_par"]))):
        failed.append("V5")
    h = P.res(CVH)
    if not (h and h.get("status") == "DONE"):
        missing += ["V6", "V7 (minimum)"]
    else:
        if h["minimum"] != "VERIFIED_MINIMUM":
            failed.append("V7 (minimum)")
        h2, t1, t2 = P.res("HS_L21_N2"), P.res("HP_tzH1"), P.res("HP_tzH2")
        s1, s2 = G.rj(P.S27 / "tzH1/result.json"), G.rj(P.S27 / "tzH2/result.json")
        d_el = d["delta_rel"]
        d_tz = (s2["L_E"]["E_Eh"] - s1["L_E"]["E_Eh"]) * KJ
        Ts = list(h["thermo"]["by_T"])
        ddG = {T: d_el + (h2["thermo"]["by_T"][T]["Gcorr_Eh"] - h["thermo"]["by_T"][T]["Gcorr_Eh"]) * KJ
               - (d_tz + (t2["thermo"]["by_T"][T]["Gcorr_Eh"] - t1["thermo"]["by_T"][T]["Gcorr_Eh"]) * KJ) for T in Ts}
        ddG298 = d_el + (h2["thermo"]["Gcorr_Eh"] - h["thermo"]["Gcorr_Eh"]) * KJ - (d_tz + (s2["thermo"]["Gcorr_Eh"] - s1["thermo"]["Gcorr_Eh"]) * KJ)
        q = lambda r: P.qrrho_dG(r["thermo"]["real_freqs_cm1"])
        qs = (q(h2) - q(h)) - (q(t2) - q(t1))
        N = d["N_par"]
        v6 = np.sign(ddG298) == np.sign(N) and abs(ddG298) >= 0.5 * abs(N) and all(np.sign(v) == np.sign(N) for v in ddG.values()) and np.sign(ddG["298.15"] + qs) == np.sign(N)
        out["revised_V6"] = {"ddG298": ddG298, "ddG_by_T": ddG, "qRRHO_298": ddG["298.15"] + qs, "pass": bool(v6)}
        if not v6:
            failed.append("V6")
    if not all(ok(u) for u in (CV, CVS, CVF)):
        failed.append("V7 (states)")
    out["revised_failed"], out["revised_missing"] = failed, missing
    if failed:
        return "REVISED_NOT_E1"
    return "E1_UNRESOLVED_UNDER_CONFORMATIONAL_REASSESSMENT" if missing else "REVISED_E1_PASS"


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "unit":
        run(sys.argv[2])
    else:
        {"project": project, "classify": lambda: print(json.dumps(classify(), indent=1)), "drive": drive, "report": report}[a]()
