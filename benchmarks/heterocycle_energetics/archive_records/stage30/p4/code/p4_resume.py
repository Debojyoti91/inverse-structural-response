"""Stage 30 P4 resume under Amendment 2 (Option 2 only). rl_cdftrsp python, -B. Writes only under stage30/p4/run.
Units run through the frozen `p4.py unit <uid>` (unchanged); this driver only changes scope, ceiling and gating (P4_AMENDMENT_2.md):
  Step 1  T2 cations of L21 and L23 (including the triggered second N2H+ starts), never re-running a completed unit
  Gate    L21 Tier-2 valid and flag window: 2*A_pred <= N_par <= tau with rho_par >= 0.5 (= frozen E1_CANDIDATE_UNCERTIFIED rule)
  Step 2  L21 Hessians (neutral, N2H+, N1H+) only if the gate passes
  Budget  launch only if spent + reserved + projection <= 24.5 (ceiling 25.0); no launch unless on AC power
Blocks C, P, R and H23 are out of scope and are not launched.
  drive    run steps 1-2
  gate     zero QM: print the Step-1 numbers and the gate decision"""
import json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P   # noqa: E402  (frozen; functions and constants only)

CEIL, STOP, LANES = 25.0, 24.5, 2
T2 = [f"T2_{c}_{s}" for c in ("L21", "L23") for s in ("N1_s1", "N2_s1", "N2_s2")]
HS = ["HS_L21_neutral", "HS_L21_N2", "HS_L21_N1"]
PLAN = P.RUN / "PLAN_RESUME.json"


def base_projection(uid):
    rp = P.G.rj(P.RUN / "REPROJECTION.json")["blocks_central_high"]["E_remaining"]
    if uid.startswith("T2_L21"):
        return rp["T2_L21 (N1, N2 s1, N2 s2 conditional: triggered)"][0] / 3
    if uid.startswith("T2_L23"):
        return rp["T2_L23 (N1, N2 s1, N2 s2 conditional: triggered)"][0] / 3
    return {u["uid"]: u["central"] for u in P.G.rj(P.BUILD / "COST_ESTIMATE.json")["units"]}[uid]


def ratio(prefix):
    v = [P.res(u)["alloc_core_h"] / base_projection(u) for u in (T2 if prefix == "T2" else HS)
         if P.res(u) and P.res(u).get("status") == "DONE" and P.res(u).get("cpu_over_wall", 0) > 3.0]
    return float(np.median(v)) if v else 1.0


def projection(uid):
    return base_projection(uid) * ratio(uid[:2])


def gate():
    k = P.kept_neutral("L21")
    c1, c2 = P.kept_cation("L21", "N1"), P.kept_cation("L21", "N2")
    out = {"rho_par": (k["theta_N1N2C3_deg"] - P.TH0) / P.DTHETA, "A_pred": P.S_B * (k["theta_N1N2C3_deg"] - P.TH0)}
    out["window"] = [2 * out["A_pred"], P.TAU]
    valid = bool(c1 and c2 and P.state_ok(k) and P.state_ok(c1) and P.state_ok(c2))
    out["L21_tier2_valid"] = valid
    if valid:
        d = (c2["L_E"]["E_Eh"] - c1["L_E"]["E_Eh"]) * P.HARTREE_KJ
        N = d - P.DELTA_TZ
        out.update({"delta_N2_N1": d, "N_par": N, "A_pred_over_N": out["A_pred"] / N,
                    "flag": bool(N <= P.TAU and out["rho_par"] >= 0.5 and out["A_pred"] / N >= 0.5 and N < 0)})
    out["pass"] = bool(valid and out.get("flag"))
    return out


def launch(uid):
    env = {**os.environ, "OMP_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4"}
    return subprocess.Popen([sys.executable, "-B", str(Path(P.__file__).resolve()), "unit", uid], cwd=str(P.P4), env=env,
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
                P.G.wj(PLAN, plan)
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
            P.G.wj(PLAN, plan)
        if not progressed:
            time.sleep(5)


def drive():
    (P.RUN / "logs").mkdir(parents=True, exist_ok=True)
    plan = {"started": time.strftime("%Y-%m-%dT%H:%M:%S"), "amendment": "P4_AMENDMENT_2", "ceiling": CEIL, "stop": STOP, "decisions": [], "ac_waits": []}

    def t2_ready(u):
        c = u.split("_")[1]
        if P.kept_neutral(c) is None or not P.state_ok(P.kept_neutral(c)):
            return None
        if u.endswith("_s2"):
            return True if P.needs_second_n2(c) else None
        return True
    schedule(list(T2), t2_ready, plan, "STEP1-T2")
    g = gate()
    plan["gate"] = g
    P.G.wj(PLAN, plan)
    if g["pass"]:
        def hs_ready(u):
            s = u.split("_")[2]
            r = P.kept_neutral("L21") if s == "neutral" else P.kept_cation("L21", s)
            return True if (r is not None and P.state_ok(r)) else None
        schedule(list(HS), hs_ready, plan, "STEP2-HS")
    plan["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    P.G.wj(PLAN, plan)
    (P.RUN / "RESUME_DONE").write_text(plan["finished"])


if __name__ == "__main__":
    {"drive": drive, "gate": lambda: print(json.dumps(gate(), indent=1))}[sys.argv[1]]()
