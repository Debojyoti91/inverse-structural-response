"""Stage 30 P4 Option 3 under Amendment 3 (P4_AMENDMENT_3.md). rl_cdftrsp python, -B. Writes only under stage30/p4/run.
C, P and R units run through the frozen `p4.py unit <uid>` (unchanged). New here: parent cation Hessians (HP_tzH1/HP_tzH2), the
measured-rate projection, the go/no-go gate after block C, and the Option-3 report layer.
  project      zero QM -> run/OPTION3_PROJECTION.json
  unit HP_tz<H1|H2>   parent cation L_geo Hessian at the Stage-27 geometry (verbatim p4.hessian_thermo)
  gate         zero QM: print the post-C gate decision
  drive        C (all-or-nothing) -> gate -> P -> HP -> R; strict reservation STOP 38.60 (ceiling 39.10); no launch unless on AC power
  report       zero QM -> run/P4_OPTION3_RESULTS.json (frozen p4.report output redirected to run/P4_OPTION3_BASE.json)"""
import json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P   # noqa: E402  (frozen; functions and constants only)

G = P.G
CEIL, STOP, LANES = 39.10, 38.60, 2
C = ["CS_L21_N1", "CS_L21_N2", "CF_L21_neutral", "CF_L21_N1", "CF_L21_N2"]
PB = ["PB_L21_N1", "PB_L21_N2"]
HP = ["HP_tzH1", "HP_tzH2"]
RP = ["RP_L21_N2"]
OPT3 = C + PB + HP + RP
PLAN = P.RUN / "PLAN_OPTION3.json"
OVERHEAD_S = 10.0
STEPS = {"clamp_cation": (15, 20), "cf_neutral": (12, 18), "replica": (20, 30)}
HP_CORE_H = (0.05, 0.10)
SP_HIGH = 1.10
U_NUM_FLOOR = 0.05
GCORR_TOL_KJ = 0.05
KJ = P.HARTREE_KJ


# ---------------------------------------------------------------------- measured direct-SCF rates (completed L21 units only)
def rates():
    cat = [P.res(u) for u in ("T2_L21_N1_s1", "T2_L21_N2_s1", "T2_L21_N2_s2")]
    neu = [P.res(u) for u in ("T1_L21_s1", "T1_L21_s2")]
    med = lambda v: float(np.median(v))
    return {"cation_step_s": med([r["timing_s"]["opt"] / r["opt_steps"] for r in cat]),
            "neutral_step_s": med([r["timing_s"]["opt"] / r["opt_steps"] for r in neu]),
            "cation_stab_s": med([r["timing_s"]["stab"] for r in cat]), "neutral_stab_s": med([r["timing_s"]["stab"] for r in neu]),
            "cation_sp_s": med([r["timing_s"]["sp_b3lyp"] for r in cat]), "neutral_sp_s": med([r["timing_s"]["sp_b3lyp"] for r in neu]),
            "sources": {"cation": [r["uid"] for r in cat], "neutral": [r["uid"] for r in neu]},
            "pbe0_sp_equal_to_b3lyp": "measured PBE0/B3LYP 0.94-1.03 in Stages 27-28 (in-core); no direct-SCF PBE0 timed yet"}


def base_projection(uid, case=0):
    """Allocated core-h (4 threads) for one unit; case 0 central, 1 high."""
    r = rates()
    if uid in ("CS_L21_N1", "CS_L21_N2", "CF_L21_N1", "CF_L21_N2"):
        s = STEPS["clamp_cation"][case] * r["cation_step_s"] + r["cation_stab_s"] + 2 * r["cation_sp_s"]
    elif uid == "CF_L21_neutral":
        s = STEPS["cf_neutral"][case] * r["neutral_step_s"] + r["neutral_stab_s"] + 2 * r["neutral_sp_s"]
    elif uid in PB:
        s = r["cation_sp_s"] * (SP_HIGH if case else 1.0)
    elif uid in RP:
        s = STEPS["replica"][case] * r["cation_step_s"] + r["cation_stab_s"] + r["cation_sp_s"]
    elif uid in HP:
        return HP_CORE_H[case]
    else:
        raise ValueError(uid)
    return (s + OVERHEAD_S) * 4 / 3600


def kind(uid):
    return "hess" if uid in HP else ("sp" if uid in PB else "opt")


def ratio(k):
    v = [P.res(u)["alloc_core_h"] / base_projection(u) for u in OPT3
         if kind(u) == k and P.res(u) and P.res(u).get("status") == "DONE" and P.res(u).get("cpu_over_wall", 0) > 3.0]
    return float(np.median(v)) if v else 1.0


def projection(uid):
    return base_projection(uid) * ratio(kind(uid))


def project():
    blocks = {"C": C, "P": PB, "HP": HP, "R": RP}
    out = {"spent": P.spent(), "ceiling": CEIL, "stop": STOP, "headroom_to_stop": STOP - P.spent(), "rates": rates(), "steps_central_high": STEPS,
           "units": {u: [base_projection(u, 0), base_projection(u, 1)] for u in OPT3},
           "blocks": {b: [sum(base_projection(u, k) for u in us) for k in (0, 1)] for b, us in blocks.items()}}
    out["option3"] = [sum(out["blocks"][b][k] for b in blocks) for k in (0, 1)]
    out["cumulative"] = [out["spent"] + v for v in out["option3"]]
    out["C_block_fits_central_high"] = [out["spent"] + v <= STOP for v in out["blocks"]["C"]]
    G.wj(P.RUN / "OPTION3_PROJECTION.json", out)
    print(json.dumps({k: out[k] for k in ("spent", "blocks", "option3", "cumulative", "C_block_fits_central_high")}, indent=1))
    return out


# ---------------------------------------------------------------------- parent Hessian unit (new kind; level identical to Stage 27 / HS units)
def run_hp(uid):
    out = P.RUN / "units" / uid / "result.json"
    if out.exists():
        return
    sp = uid.split("_")[1]
    w0, c0 = time.time(), time.process_time()
    rec = {"uid": uid, "threads": P.THREADS, "kind": "hess_parent", "charge": 1}
    try:
        src = P.S27 / sp
        sym, x = G.read_xyz(src / "opt.xyz")
        _, mf = G.mol_rks(sym, x, 1, "def2-svp", "b3lyp", 4)
        e = float(mf.kernel())
        hs = P.hessian_thermo(mf)
        big = [v for v in hs["imag_cm1"] if v > 30.0]
        s27 = G.rj(src / "result.json")
        rec.update({"status": "DONE", "species": f"stage27/run/sp/{sp}", "E_Lgeo_Eh": e, "E_Lgeo_stage27_Eh": s27["E_Lgeo_Eh"], "thermo": hs,
                    "minimum": "VERIFIED_MINIMUM" if not big else "NOT_A_MINIMUM", "imag_gt_30i": big,
                    "Gcorr298_stage27_Eh": s27["thermo"]["Gcorr_Eh"], "dGcorr298_vs_stage27_kJ": (hs["Gcorr_Eh"] - s27["thermo"]["Gcorr_Eh"]) * KJ})
    except Exception as ex:
        rec.update({"status": "FAILED_TECHNICAL", "error": f"{type(ex).__name__}: {ex}"})
    rec["wall_s"], rec["cpu_s"] = time.time() - w0, time.process_time() - c0
    rec["alloc_core_h"] = rec["wall_s"] * P.THREADS / 3600
    rec["cpu_over_wall"] = rec["cpu_s"] / max(rec["wall_s"], 1e-9)
    G.wj(out, rec)
    with (P.RUN / "ledger.jsonl").open("a") as h:
        h.write(json.dumps({k: rec[k] for k in ("uid", "status", "wall_s", "cpu_s", "threads", "alloc_core_h", "cpu_over_wall")}
                           | {"time": time.strftime("%Y-%m-%dT%H:%M:%S")}) + "\n")
    print(json.dumps({k: rec.get(k) for k in ("uid", "status", "minimum", "dGcorr298_vs_stage27_kJ", "alloc_core_h")}))


# ---------------------------------------------------------------------- decomposition and gate (frozen formulas; zero QM)
def decomposition(method="L_E"):
    """Frozen formulation-section-5 decomposition from the C units (same expressions as p4.report)."""
    e = lambda u: P.res(u)[method]["E_Eh"] * KJ
    c1, c2 = P.kept_cation("L21", "N1"), P.kept_cation("L21", "N2")
    d_rel = (c2[method]["E_Eh"] - c1[method]["E_Eh"]) * KJ if (c1.get(method) and c2.get(method)) else None
    sX = e("CS_L21_N2") - e("CS_L21_N1")
    sCF = e("CF_L21_N2") - e("CF_L21_N1")
    out = {"method": method, "delta_s_X_thetaX": sX, "delta_s_CF_theta0": sCF, "A_par": sX - sCF}
    if method == "L_E":
        out.update({"C_par": sCF - P.DELTA_TZ_S, "delta_rel_L21": d_rel, "R_par": (d_rel - sX) - (P.DELTA_TZ - P.DELTA_TZ_S),
                    "N_par": d_rel - P.DELTA_TZ})
        out["sum_ACR"] = out["A_par"] + out["C_par"] + out["R_par"]
        out["C_par_unrounded_parent"] = sCF - TZ_S_EXACT()
        out["R_par_unrounded_parent"] = (d_rel - sX) - (P.DELTA_TZ - TZ_S_EXACT())
        out["strain_CF_neutral_kJ"] = e("CF_L21_neutral") - P.kept_neutral("L21")["L_E"]["E_Eh"] * KJ
        out["clamp_cost_kJ"] = {"N1": e("CS_L21_N1") - c1["L_E"]["E_Eh"] * KJ, "N2": e("CS_L21_N2") - c2["L_E"]["E_Eh"] * KJ}
    return out


def TZ_S_EXACT():
    return (G.rj(P.S27 / "tzsH2/result.json")["L_E"]["E_Eh"] - G.rj(P.S27 / "tzsH1/result.json")["L_E"]["E_Eh"]) * KJ


def tz_s_exact_pbe0():
    return (G.rj(P.S27 / "tzsH2/result.json")["L_M"]["E_Eh"] - G.rj(P.S27 / "tzsH1/result.json")["L_M"]["E_Eh"]) * KJ


def a_pred():
    return P.S_B * (P.kept_neutral("L21")["theta_N1N2C3_deg"] - P.TH0)


def v2_agree(A, Ap):
    return bool(abs(A - Ap) <= max(1.0, 0.25 * abs(Ap)) and (abs(Ap) < 1 or np.sign(A) == np.sign(Ap)))


def gate():
    recs = {u: P.res(u) for u in C}
    kept_rot = {s: P.kept_cation("L21", s)["tBu_rotamer"] for s in ("N1", "N2")} | {"neutral": P.kept_neutral("L21")["tBu_rotamer"]}
    units = {u: {"status": (r or {}).get("status"), "state_ok": P.state_ok(r), "tBu_rotamer": (r or {}).get("tBu_rotamer"),
                 "theta": (r or {}).get("theta_N1N2C3_deg"), "clamp_deg": (r or {}).get("clamp_deg")} for u, r in recs.items()}
    det = all(v["status"] == "DONE" and v["state_ok"] and v["tBu_rotamer"] == "syn-N2" for v in units.values()) and set(kept_rot.values()) == {"syn-N2"}
    out = {"units": units, "kept_relaxed_rotamers": kept_rot, "determinate": bool(det)}
    if not det:
        out.update({"decision": "STOP", "reason": "decomposition INDETERMINATE (unit missing/failed, state check failed, or tBu rotamer not syn-N2)",
                    "verdict_at_gate": "E1_NOT_DETERMINABLE"})
        return out
    d = decomposition()
    N, Ap, A = d["N_par"], a_pred(), d["A_par"]
    out.update({"decomposition": d, "A_pred": Ap, "gamma": A / N, "V4_pass": bool(A < 0 and N < 0 and A / N >= 0.5),
                "V4_threshold_A": 0.5 * N, "V2_AGREE": v2_agree(A, Ap), "V2_band": [Ap - max(1.0, 0.25 * abs(Ap)), Ap + max(1.0, 0.25 * abs(Ap))]})
    if not out["V4_pass"]:
        out.update({"decision": "STOP", "reason": "V4 geometric share fails (frozen point rule)", "verdict_at_gate": "NOT_E1"})
    else:
        out.update({"decision": "CONTINUE", "reason": "V4 passes (frozen point rule)",
                    "verdict_at_gate": "NOT_E1 (V2 DISAGREE)" if not out["V2_AGREE"] else "open"})
    return out


# ---------------------------------------------------------------------- driver
def launch(uid):
    env = {**os.environ, "OMP_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4"}
    script = Path(__file__).resolve() if uid in HP else Path(P.__file__).resolve()
    return subprocess.Popen([sys.executable, "-B", str(script), "unit", uid], cwd=str(P.P4), env=env,
                            stdout=open(P.RUN / "logs" / f"{uid}.log", "w"), stderr=subprocess.STDOUT)


def schedule(pending, ready, plan, tag):
    running = {}
    while pending or running:
        for u, p in list(running.items()):
            if p.poll() is not None:
                running.pop(u)
        progressed = False
        for u in list(pending):
            if len(running) >= LANES:
                break
            if (P.RUN / "units" / u / "result.json").exists():          # never re-run a completed unit
                pending.remove(u)
                continue
            rd = ready(u)
            if rd is None:
                P.mark(u, "NOT_APPLICABLE")
                pending.remove(u)
                progressed = True
                continue
            if not rd:
                continue
            if not P.on_ac():
                plan["ac_waits"].append(time.strftime("%H:%M:%S"))
                G.wj(PLAN, plan)
                time.sleep(30)
                break
            proj = projection(u)
            reserved = sum(projection(r) for r in running)
            ok = P.spent() + reserved + proj <= STOP
            plan["decisions"].append({"phase": tag, "uid": u, "time": time.strftime("%H:%M:%S"), "spent": P.spent(), "reserved": reserved,
                                      "projection": proj, "launch": ok})
            pending.remove(u)
            if ok:
                running[u] = launch(u)
            else:
                P.mark(u, "NOT_RUN_BUDGET", projection=proj)
            progressed = True
            G.wj(PLAN, plan)
        if not progressed:
            time.sleep(5)


def drive():
    (P.RUN / "logs").mkdir(parents=True, exist_ok=True)
    plan = {"started": time.strftime("%Y-%m-%dT%H:%M:%S"), "amendment": "P4_AMENDMENT_3", "ceiling": CEIL, "stop": STOP, "decisions": [],
            "ac_waits": [], "blocks": {}}
    need = sum(projection(u) for u in C if not P.done(u))
    fitC = P.spent() + need <= STOP
    plan["blocks"]["C"] = {"time": time.strftime("%H:%M:%S"), "spent": P.spent(), "block_projection": need, "launch": fitC}
    G.wj(PLAN, plan)
    if not fitC:
        for u in C:
            if not (P.RUN / "units" / u / "result.json").exists():
                P.mark(u, "NOT_RUN_BUDGET", block_projection=need)
    else:
        schedule(C[:3], lambda u: True, plan, "C")
        schedule(C[3:], lambda u: True if P.done("CF_L21_neutral") else None, plan, "C")
    g = gate()
    plan["gate"] = g
    G.wj(PLAN, plan)
    if g["decision"] == "CONTINUE":
        cat_ok = lambda u: True if (P.kept_cation("L21", u.split("_")[2]) is not None and P.state_ok(P.kept_cation("L21", u.split("_")[2]))) else None
        schedule(list(PB), cat_ok, plan, "P")
        schedule(list(HP), lambda u: True, plan, "HP")
        schedule(list(RP), cat_ok, plan, "R")
    plan["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    G.wj(PLAN, plan)
    (P.RUN / "OPTION3_DONE").write_text(plan["finished"])


# ---------------------------------------------------------------------- report layer (zero QM)
def frozen_base():
    """Run the frozen p4.report in-process with its P4_RESULTS.json write redirected (the Option-2 file is not overwritten)."""
    wj0 = G.wj
    target = P.RUN / "P4_OPTION3_BASE.json"
    G.wj = lambda p, obj: wj0(target if Path(p).name == "P4_RESULTS.json" else p, obj)
    try:
        P.report()
    finally:
        G.wj = wj0
    return G.rj(target)


def report():
    base = frozen_base()
    out = {"amendment": "P4_AMENDMENT_3", "ceiling": CEIL, "stop": STOP, "frozen_base": "run/P4_OPTION3_BASE.json (frozen p4.report; prints its A1 constants 15.0/14.5)"}
    L21 = base["species"]["L21"]
    N, Ap = L21["N_par"], a_pred()
    g = gate()
    out["gate"] = g
    crit, unperf, failed = {}, [], []
    crit["V1"] = base["criteria"]["V1"]
    if crit["V1"]["class"] != "SUSTAINED":
        failed.append("V1")
    # replica / u_num (V7 strict reading)
    rp = P.res("RP_L21_N2")
    rep = None
    if rp and rp.get("status") == "DONE":
        dE = rp["L_E"]["E_Eh"] * KJ - P.kept_cation("L21", "N2")["L_E"]["E_Eh"] * KJ
        rep = {"dE_kJ": dE, "abs_dE_kJ": abs(dE), "dtheta_deg": rp["theta_N1N2C3_deg"] - P.kept_cation("L21", "N2")["theta_N1N2C3_deg"],
               "tBu_rotamer": rp["tBu_rotamer"], "state_ok": P.state_ok(rp), "reproduces_le_0.05": abs(dE) <= U_NUM_FLOOR}
    u_num = max(U_NUM_FLOOR, rep["abs_dE_kJ"]) if rep else None
    u_eff = u_num if u_num is not None else U_NUM_FLOOR
    # decomposition, V2, V4
    dec = dec_pb = None
    if g["determinate"]:
        dec = decomposition()
        dec_pb = decomposition("L_M")
        A, A_pb = dec["A_par"], dec_pb["A_par"]
        res2 = {"A_abs_ge_1": abs(A) >= 1.0, "A_abs_ge_3u_num": abs(A) >= 3 * u_eff, "PBE0_same_sign": bool(np.sign(A_pb) == np.sign(A)),
                "PBE0_abs_ge_1": abs(A_pb) >= 1.0, "u_meth_lt_abs": abs(A - A_pb) < abs(A), "states_ok": True}
        crit["V2"] = {"A_par": A, "A_pred": Ap, "band": g["V2_band"], "AGREE": v2_agree(A, Ap), "A_PBE0": A_pb, "u_meth_A": abs(A - A_pb),
                      "RESOLVED_clauses": res2, "RESOLVED": all(res2.values()), "u_num_used": u_eff,
                      "u_num_status": "replica" if u_num is not None else "floor (replica not run)"}
        crit["V2"]["pass"] = bool(crit["V2"]["AGREE"] and crit["V2"]["RESOLVED"])
        crit["V4"] = {"gamma": A / N, "threshold_A": 0.5 * N, "pass": bool(A < 0 and N < 0 and A / N >= 0.5)}
        if not crit["V2"]["AGREE"] or (u_num is not None and not crit["V2"]["RESOLVED"]) or (u_num is None and not all(v for k, v in res2.items() if k != "A_abs_ge_3u_num")):
            failed.append("V2")
        elif u_num is None:
            unperf.append("V2 (RESOLVED: u_num from replica)")
        if not crit["V4"]["pass"]:
            failed.append("V4")
    else:
        crit["V2"] = {"status": "NOT_DETERMINABLE"}
        crit["V4"] = {"status": "NOT_DETERMINABLE"}
        unperf += ["V2", "V4"]
    # V3 / V5 (PBE0 relaxed cations)
    pb = [P.res(u) for u in PB]
    v3 = {"N_par": N, "meets_tau": N <= P.TAU, "u_num": u_num}
    if not v3["meets_tau"]:
        failed.append("V3 (tau)")
    if all(p and p.get("status") == "DONE" for p in pb):
        Np = (pb[1]["L_M"]["E_Eh"] - pb[0]["L_M"]["E_Eh"]) * KJ - P.DELTA_TZ_PBE0
        cl = {"abs_N_ge_1": abs(N) >= 1.0, "abs_N_ge_3u_num": abs(N) >= 3 * u_eff, "PBE0_same_sign": bool(np.sign(Np) == np.sign(N)),
              "abs_N_PBE0_ge_1": abs(Np) >= 1.0, "u_meth_lt_abs": abs(N - Np) < abs(N), "states_ok": base["criteria"]["V7"]["states_ok"]}
        v3.update({"N_PBE0": Np, "u_meth": abs(N - Np), "RESOLVED_clauses": cl, "RESOLVED": all(cl.values())})
        if u_num is None:
            if all(v for k, v in cl.items() if k != "abs_N_ge_3u_num"):
                unperf.append("V3 (RESOLVED: u_num from replica)")
            else:
                failed.append("V3 (RESOLVED)")
        elif not v3["RESOLVED"]:
            failed.append("V3 (RESOLVED)")
        v5 = {"N_PBE0": Np, "N_agree": abs(N - Np) <= max(1.0, 0.25 * abs(N))}
        if dec:
            v5.update({"A_PBE0": dec_pb["A_par"], "A_agree": abs(dec["A_par"] - dec_pb["A_par"]) <= max(1.0, 0.25 * abs(dec["A_par"]))})
            v5["pass"] = bool(v5["N_agree"] and v5["A_agree"])
            if not v5["pass"]:
                failed.append("V5")
            # PBE0 decomposition (all three terms) for the robustness table
            d_rel_pb = (pb[1]["L_M"]["E_Eh"] - pb[0]["L_M"]["E_Eh"]) * KJ
            tzs_pb = tz_s_exact_pbe0()
            dec_pb.update({"C_par": dec_pb["delta_s_CF_theta0"] - tzs_pb, "R_par": (d_rel_pb - dec_pb["delta_s_X_thetaX"]) - (P.DELTA_TZ_PBE0 - tzs_pb),
                           "N_par": Np, "gamma": dec_pb["A_par"] / Np, "parent_delta_s_PBE0": tzs_pb})
            dec_pb["sum_ACR"] = dec_pb["A_par"] + dec_pb["C_par"] + dec_pb["R_par"]
        else:
            unperf.append("V5 (A)")
            if not v5["N_agree"]:
                failed.append("V5")
        crit["V5"] = v5
    else:
        v3["RESOLVED_status"] = "NOT_EVALUATED (no PBE0)"
        crit["V5"] = {"status": "NOT_RUN"}
        unperf += ["V3 (RESOLVED)", "V5"]
    crit["V3"] = v3
    # V6 thermochemistry with recomputed parent Hessians
    crit["V6"] = v6(N)
    if crit["V6"]["status"] == "EVALUATED":
        if not crit["V6"]["pass"]:
            failed.append("V6")
    else:
        unperf.append("V6")
    # V7
    v7 = dict(base["criteria"]["V7"])
    v7["C_units_states_ok"] = all(P.state_ok(P.res(u)) for u in C) if all(P.res(u) for u in C) else None
    v7["replica"] = rep if rep else "NOT_RUN"
    if rep is None:
        unperf.append("V7 (replica)")
    elif not (rep["reproduces_le_0.05"] and rep["state_ok"]):
        failed.append("V7 (replica > 0.05 kJ/mol)")
    if not v7["states_ok"] or v7["C_units_states_ok"] is False or any(v == "NOT_A_MINIMUM" for v in v7["minima"].values()):
        failed.append("V7 (state or minimum)")
    crit["V7"] = v7
    if not g["determinate"]:
        unperf.append("decomposition INDETERMINATE")
    out["criteria"], out["decomposition_B3LYP"], out["decomposition_PBE0"] = crit, dec, dec_pb
    out["replica"], out["u_num"] = rep, u_num
    out["E1_failed_criteria"], out["unperformed_or_indeterminate"] = failed, unperf
    out["E1_verdict"] = "NOT_E1 (FAIL)" if failed else ("E1_NOT_DETERMINABLE" if unperf else "E1 (PASS)")
    out["margins"] = margins(N, Ap, dec, dec_pb, crit, u_eff)
    out["matched_frame"] = {k: base["additivity"]["N_matched_L21_minus_L23"][k] for k in ("observed", "A_pred_ref", "rest_ref_est")} | \
        {"note": "estimate only; the matched clamp set (Option 4) was not run"}
    out["outstanding_after_option3"] = outstanding()
    led = [json.loads(l) for l in (P.RUN / "ledger.jsonl").read_text().splitlines()]
    o3 = [x for x in led if x["uid"] in OPT3]
    out["cost"] = {"P4_total_alloc_core_h": sum(x["alloc_core_h"] for x in led), "P4_total_cpu_core_h": sum(x["cpu_s"] for x in led) / 3600,
                   "option3_alloc_core_h": sum(x["alloc_core_h"] for x in o3), "option3_cpu_core_h": sum(x["cpu_s"] for x in o3) / 3600,
                   "option3_units": {x["uid"]: {"alloc_core_h": x["alloc_core_h"], "cpu_over_wall": x["cpu_over_wall"], "time": x["time"]} for x in o3},
                   "projection_central": {u: base_projection(u) for u in OPT3},
                   "not_launched": {u: P.res(u)["status"] for u in OPT3 if P.res(u) and P.res(u).get("status") not in ("DONE", "FAILED_TECHNICAL")},
                   "low_cpu_over_wall": [x["uid"] for x in o3 if x["cpu_over_wall"] < 3.0]}
    G.wj(P.RUN / "P4_OPTION3_RESULTS.json", out)
    print(json.dumps({"verdict": out["E1_verdict"], "failed": failed, "unperformed": unperf, "gate": g.get("decision"),
                      "A": dec and dec["A_par"], "C": dec and dec["C_par"], "R": dec and dec["R_par"], "cost": out["cost"]["option3_alloc_core_h"]}, indent=1))


def v6(N):
    h1, h2 = P.res("HS_L21_N1"), P.res("HS_L21_N2")
    t1, t2 = P.res("HP_tzH1"), P.res("HP_tzH2")
    if not all(r and r.get("status") == "DONE" for r in (h1, h2, t1, t2)):
        return {"status": "NOT_RUN", "missing": [u for u, r in zip(("HS_L21_N1", "HS_L21_N2", "HP_tzH1", "HP_tzH2"), (h1, h2, t1, t2)) if not (r and r.get("status") == "DONE")]}
    c1, c2 = P.kept_cation("L21", "N1"), P.kept_cation("L21", "N2")
    s1, s2 = G.rj(P.S27 / "tzH1/result.json"), G.rj(P.S27 / "tzH2/result.json")
    d_el_L21 = (c2["L_E"]["E_Eh"] - c1["L_E"]["E_Eh"]) * KJ
    d_el_tz = (s2["L_E"]["E_Eh"] - s1["L_E"]["E_Eh"]) * KJ
    gL = lambda T: (h2["thermo"]["by_T"][T]["Gcorr_Eh"] - h1["thermo"]["by_T"][T]["Gcorr_Eh"]) * KJ
    gT = lambda T: (t2["thermo"]["by_T"][T]["Gcorr_Eh"] - t1["thermo"]["by_T"][T]["Gcorr_Eh"]) * KJ
    g_tz_stored = (s2["thermo"]["Gcorr_Eh"] - s1["thermo"]["Gcorr_Eh"]) * KJ
    repro = {"tzH1_dGcorr298_kJ": t1["dGcorr298_vs_stage27_kJ"], "tzH2_dGcorr298_kJ": t2["dGcorr298_vs_stage27_kJ"]}
    repro["reproduces"] = all(abs(v) <= GCORR_TOL_KJ for v in repro.values())
    Ts = list(h1["thermo"]["by_T"])
    ddG = {T: (d_el_L21 + gL(T)) - (d_el_tz + gT(T)) for T in Ts}
    ddG298_stored = (d_el_L21 + gL("298.15")) - (d_el_tz + g_tz_stored)
    q = lambda r, T=298.15: P.qrrho_dG(r["thermo"]["real_freqs_cm1"], T=T)
    qshift = {T: (q(h2, float(T)) - q(h1, float(T))) - (q(t2, float(T)) - q(t1, float(T))) for T in Ts}
    q_species = {u: q(r) for u, r in (("L21H1", h1), ("L21H2", h2), ("tzH1", t1), ("tzH2", t2))}
    sgn = np.sign(N)

    def clauses(d298):
        return {"sign_298": bool(np.sign(d298) == sgn), "magnitude_298_ge_half_N": bool(abs(d298) >= 0.5 * abs(N)),
                "sign_all_T": bool(all(np.sign(ddG[T]) == sgn for T in Ts)),
                "sign_qRRHO_298": bool(np.sign(ddG["298.15"] + qshift["298.15"]) == sgn)}
    primary = clauses(ddG298_stored if repro["reproduces"] else ddG["298.15"])
    alt = clauses(ddG["298.15"])
    ok = all(primary.values()) and (repro["reproduces"] or all(alt.values()))
    status = "EVALUATED"
    if not repro["reproduces"] and all(primary.values()) != all(alt.values()):
        status = "NOT_DETERMINABLE (parent reproduction mismatch changes the outcome)"
    return {"status": status, "pass": bool(ok), "clauses_primary": primary, "clauses_recomputed_parent": alt, "parent_reproduction": repro,
            "N_el": N, "ddG298_stored_parent": ddG298_stored, "ddG_by_T_recomputed_parent": ddG, "ddG298_qRRHO": ddG["298.15"] + qshift["298.15"],
            "qRRHO_shift_by_T": qshift, "qRRHO_by_T_descriptive_signs": {T: bool(np.sign(ddG[T] + qshift[T]) == sgn) for T in Ts},
            "qRRHO_species_kJ_298": q_species, "dGcorr_N2_minus_N1_kJ": {"L21": {T: gL(T) for T in Ts}, "tz": {T: gT(T) for T in Ts}, "tz_stored_298": g_tz_stored},
            "lowest_modes_cm1": {u: r["thermo"]["lowest_real_cm1"] for u, r in (("L21H1", h1), ("L21H2", h2), ("tzH1", t1), ("tzH2", t2))},
            "parent_minima": {u: r["minimum"] for u, r in (("tzH1", t1), ("tzH2", t2))}}


def margins(N, Ap, dec, dec_pb, crit, u):
    m = {"u_num_used": u, "N_window": {"lower_2A_pred": 2 * Ap, "upper_tau": P.TAU, "margin_to_lower": N - 2 * Ap, "margin_to_tau": P.TAU - N}}
    if dec:
        A = dec["A_par"]
        m["V4"] = {"margin_kJ (0.5N - A; >0 passes)": 0.5 * N - A, "ge_3u_num": abs(0.5 * N - A) >= 3 * u}
        lo, hi = Ap - max(1.0, 0.25 * abs(Ap)), Ap + max(1.0, 0.25 * abs(Ap))
        m["V2"] = {"distance_inside_band_kJ": min(A - lo, hi - A), "ge_3u_num": min(A - lo, hi - A) >= 3 * u,
                   "A_PBE0_inside_band": bool(lo <= dec_pb["A_par"] <= hi)}
        if dec_pb and "gamma" in dec_pb:
            m["V4"]["gamma_PBE0"] = dec_pb["gamma"]
            m["V4"]["PBE0_passes"] = bool(dec_pb["A_par"] < 0 and dec_pb["N_par"] < 0 and dec_pb["gamma"] >= 0.5)
            m["V4"]["robust"] = bool(m["V4"]["ge_3u_num"] and m["V4"]["PBE0_passes"])
        m["V2"]["robust"] = bool(m["V2"]["ge_3u_num"] and m["V2"]["A_PBE0_inside_band"])
    return m


def outstanding():
    return {"matched_frame": ["L23 Hessians (neutral, N1H+, N2H+): L23 species are gradient-converged and state-checked, not verified minima",
                              "matched clamp set (CF at theta(L23) + 2 cations; L23 self-clamps x2): Option 4"],
            "conformers": ["N1H+ syn-N4 starts for L21 (not declared; the L23 N2H+ syn-N4/syn-N2 gap was 7.66 kJ/mol)",
                           "L02 syn-N2 rotamer (component data conformer-inconsistent)", "L23 ring-methyl phase fixed at the Stage-28 M optimum"],
            "counterfactual_species": "clamped C species are constrained stationary points; no minimum check applies",
            "not_run_or_failed_option3_units": [u for u in OPT3 if not P.done(u)]}


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "unit":
        run_hp(sys.argv[2])
    else:
        {"project": project, "gate": lambda: print(json.dumps(gate(), indent=1, default=str)), "drive": drive, "report": report}[a]()
