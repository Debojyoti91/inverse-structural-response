"""Matched-method counterfactual analysis on saved data only (zero QM; reads every stage, writes only MATCHED_METHOD_RESULTS.json here).

  rl_cdftrsp python -B stage31/consolidation/counterfactual/matched_method_analysis.py

M1  Arms replay with CERTIFIED outcomes (Release 3) and measured Tier-3 costs, frozen isr31.arms code, same inputs/costs as Release 1.
    Adds the conventional local-sensitivity ranking (order by A_pred = s_B dc, no rho gate, no remainder model).
M2  Second-order parent-ladder Taylor correction of A_pred vs the measured counterfactual A (is the residual parent curvature?).
M3  Predictor-vs-outcome association in both families: ISR actuator change (A_pred), heuristic angle at the target N, chemistry-only score.
M4  Metric counterfactual (harmonic model only): strain of the Euclidean minimum-norm (gradient-direction) step vs the Hessian-metric
    ISR-1 step for the same target, from the stored Stage-23/28/31 K and J; and the single-coordinate actuator penalty 1/r of the
    heuristic coordinate vs the ISR top coordinate, from the stored retention screens."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
S31 = HERE.parents[1]
ROOT = S31.parent
sys.path.insert(0, str(S31))
from isr31 import arms as AR  # noqa: E402

out = {}

# ---------------------------------------------------------------- inputs (frozen Release-1 replay table, measured costs)
R1 = json.loads((S31 / "run/pilot/RELEASE1_REPORT.json").read_text())["arms"]["groups"]
R2 = json.loads((S31 / "run/release2/RELEASE2_RESULTS.json").read_text())
R3 = json.loads((S31 / "run/release3/RELEASE3_RESULTS.json").read_text())


def ledger_alloc(rel, prefix_ok):
    s = 0.0
    for line in (S31 / f"run/{rel}/ledger.jsonl").read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            if prefix_ok(r["uid"]):
                s += r.get("alloc_core_h") or 0.0
    return s


tier3 = {}
for c in ("T01", "T02", "T03"):
    t3a = R2["candidates"][c]["alloc_core_h"]
    t3b = ledger_alloc("release3", lambda u, c=c: f"_{c}_" in u)
    tier3[c] = {"tier3a": t3a, "tier3b": t3b, "total": t3a + t3b}
out["measured_tier3_core_h"] = tier3

# ---------------------------------------------------------------- M1 replay with certified outcomes
G1 = R1["G1"]
T = {c: dict(v) for c, v in G1["T"].items()}
cert = {"T01": True, "T02": True, "T03": False}                     # frozen verdicts (Release 3 / Release 2)
for c in T:
    T[c]["e1"] = cert.get(c, False)
    if c in tier3:
        T[c]["c3"] = tier3[c]["total"]                                  # T03 stopped at the Tier-3a gate: 3a cost only
tau = G1["tau"]
cmpc = AR.compare(T, tau, guidance_cost=G1["guidance_cost"], chem_prior_mean=np.zeros(len(AR.FEATURES)))


def sens_replay(T, guidance):
    order = sorted(T, key=lambda c: T[c]["A_pred"])                     # most negative A_pred first (target sign negative)
    spent = guidance + sum(T[c]["c1"] for c in T)
    curve, nt, ne = [(spent, 0, 0, "tier1_all")], 0, 0
    for c in order:
        spent += T[c]["c2"]
        nt += int(T[c]["target_met"])
        if T[c]["target_met"] and T[c]["rho"] >= 0.5 and T[c].get("c3") is not None:
            spent += T[c]["c3"]
            ne += int(T[c]["e1"] is True)
        curve.append((spent, nt, ne, c))
    return curve


sens = sens_replay(T, G1["guidance_cost"])
geom_order = [r[3] for r in cmpc["curves"]["GEOM"]][1:]
out["M1_replay_G1_certified"] = {
    "exhaustive_core_h": cmpc["exhaustive_core_h"], "first_target_core_h": cmpc["first_target_core_h"], "first_e1_core_h": cmpc["first_e1_core_h"],
    "budget_points": cmpc["budget_points"], "orders": {a: [r[3] for r in cmpc["curves"][a]] for a in cmpc["curves"]},
    "curves": cmpc["curves"],
    "SENS_order": [r[3] for r in sens][1:], "SENS_first_e1_core_h": AR.first_cost(sens, 2), "SENS_curve": sens,
    "SENS_equals_GEOM_order": [r[3] for r in sens][1:] == geom_order,
    "note": "CHEM prior = zero mean (post hoc, as in Release 1). SENS pays the same guidance cost as ISR (it needs s_B); ordering by A_pred is "
            "monotonic in dtheta because s_B is one constant, so SENS ranks exactly as GEOM in this family."}

# ---------------------------------------------------------------- M2 second-order parent-ladder correction
s_B, dcs, dplus = -5.3034, 2.56143, -13.31
dminus = dplus - 2 * s_B * dcs                                          # from the central-difference definition of s_B
s2 = (dplus + dminus) / dcs ** 2                                        # kJ/mol/deg^2
cases = [  # name, frame dc_X, frame dc_ref (both relative to c0), measured A (B3LYP), status
    ("P5 vs M (dev, S28)", 0.621, -0.358, -5.302, "AGREE"), ("L21 (dev, S30)", 1.691, 0.0, -9.329, "AGREE"),
] + [(c if c != "T06" else "T06 (indeterminate)", R2["candidates"][c]["dc_cert"], 0.0, None, "AGREE" if c != "T06" else "INDETERMINATE")
         for c in ("T01", "T02", "T03", "T06")]


def measured_A(cid):
    return R2["candidates"][cid]["A"]


rows = []
for name, dx, dr, A, st in cases:
    cid = name.split()[0]
    if A is None:
        A = measured_A(cid)
    A_lin = s_B * (dx - dr)
    A_quad = A_lin + 0.5 * s2 * (dx ** 2 - dr ** 2)
    rows.append({"case": name, "dc_X": dx, "dc_ref": dr, "A_measured": A, "A_pred_linear": A_lin, "A_pred_quadratic": A_quad,
                 "err_linear": None if A is None else A - A_lin, "err_quadratic": None if A is None else A - A_quad,
                 "effective_slope": None if A is None else A / (dx - dr), "status": st})
out["M2_parent_curvature"] = {"s_B": s_B, "dc_star": dcs, "ddelta_plus": dplus, "ddelta_minus_derived": dminus, "s2_kJ_per_deg2": s2, "rows": rows}

# ---------------------------------------------------------------- M3 predictor-outcome association


def ranks(v):
    v = np.asarray(v, float)
    o = v.argsort()
    r = np.empty(len(v))
    r[o] = np.arange(len(v))
    return r


def spearman(x, y):
    return float(np.corrcoef(ranks(x), ranks(y))[0, 1])


def pearson(x, y):
    return float(np.corrcoef(x, y)[0, 1])


assoc = {}
for grp in ("G1", "G2"):
    TT = R1[grp]["T"]
    ids = list(TT)
    for label, sel in (("all", ids), ("excl_Q06_rotamer", [c for c in ids if c != "Q06"])):
        if grp == "G1" and label != "all":
            continue
        N = [TT[c]["N"] for c in sel]
        Ap = [TT[c]["A_pred"] for c in sel]
        ang = [TT[c]["dangle_target_N"] for c in sel]
        sp = [TT[c]["features"]["sigma_p"] for c in sel]
        assoc[f"{grp}_{label}"] = {"n": len(sel), "ids": sel,
                                   "spearman_N_vs_A_pred": spearman(Ap, N), "pearson_N_vs_A_pred": pearson(Ap, N),
                                   "spearman_N_vs_neg_heuristic_angle": spearman([-a for a in ang], N), "pearson_N_vs_neg_angle": pearson([-a for a in ang], N),
                                   "spearman_N_vs_sigma_p": spearman(sp, N)}
out["M3_predictor_association"] = assoc

# ---------------------------------------------------------------- M4 metric counterfactual (harmonic model)
systems = {"triazine124": "stage23/setup/triazine124", "imidazole": "stage23/setup/imidazole", "acrylonitrile": "stage23/setup/acrylonitrile",
           "butadiene": "stage23/setup/butadiene", "pyrimidine": "stage31/reference/pyrimidine/isr_setup/pyrimidine"}
for d in sorted((ROOT / "stage28/phaseB/setup").glob("*/system.npz")):
    systems[d.parent.name] = str(d.parent.relative_to(ROOT))
metric = {}
AMU_ME = 1822.888486
for name, rel in systems.items():
    z = np.load(ROOT / rel / "system.npz")
    N, K, m = z["N"], z["K"], z["masses"]
    M = np.repeat(m, 3)
    res = {}
    for prop, gkey in (("fminus", "gcart_fminus"), ("gap", "gcart_gap"), ("ip", "gcart_ip_analytic")):
        if gkey not in z.files:
            continue
        g = z[gkey]
        if not np.all(np.isfinite(g)) or np.linalg.norm(g) < 1e-14:
            res[prop] = {"skipped": "gradient absent or zero in the stored setup"}
            continue
        J = N.T @ g                                                     # modal property gradient
        jkey = {"fminus": "J_fminus", "ip": "J_ip"}.get(prop)
        jcheck = float(np.max(np.abs(J - z[jkey])) / np.max(np.abs(z[jkey]))) if jkey in z.files else None
        kappa = float(np.sum(J ** 2 / K))
        P = N @ np.linalg.pinv(N)                                       # Euclidean projector onto the vibrational subspace
        gp = P @ g
        xE = gp / (g @ gp)                                              # Euclidean minimum-norm Cartesian step per unit target
        QE = N.T @ (M * xE)
        E_euc = 0.5 * float(np.sum(K * QE ** 2))
        E_isr = 1.0 / (2 * kappa)                                       # per unit target squared
        # mass-weighted steepest-descent variant
        gm = g / np.sqrt(M)
        Pm = (np.sqrt(M)[:, None] * N) @ np.linalg.pinv(np.sqrt(M)[:, None] * N)
        gmp = Pm @ gm
        xm = gmp / (gm @ gmp)
        xMW = xm / np.sqrt(M)
        QM = N.T @ (M * xMW)
        res[prop] = {"ratio_euclidean_over_isr": E_euc / E_isr, "ratio_massweighted_over_isr": 0.5 * float(np.sum(K * QM ** 2)) / E_isr,
                     "closure_check_euclidean": float(J @ QE), "J_consistency_rel": jcheck}
    metric[name] = res
out["M4_metric_counterfactual"] = metric

screens = json.loads((ROOT / "stage25/run/ACTUATOR_SCREEN.json").read_text())
pyr = json.loads((S31 / "reference/pyrimidine/ACTUATOR.json").read_text())
heur = {"triazine124": "Angle(N1-N2-C3)", "pyrimidine": "Angle(C2-N3-C4)", "imidazole": None, "acrylonitrile": None, "butadiene": None}
act = {}
for name, ts in (("triazine124", screens["triazine124"]["top_single"]), ("pyrimidine", pyr["top_single"]),
                 ("imidazole", screens["imidazole"]["top_single"]), ("acrylonitrile", screens["acrylonitrile"]["top_single"]),
                 ("butadiene", screens["butadiene"]["top_single"])):
    top = ts[0]
    h = next((t for t in ts if t["label"] == heur.get(name)), None)
    act[name] = {"isr_top": top["label"], "r_top": top["retention"], "strain_penalty_top_1_over_r": 1 / top["retention"],
                 "heuristic": heur.get(name), "r_heuristic": None if h is None else h["retention"],
                 "strain_penalty_heuristic_1_over_r": None if h is None else 1 / h["retention"],
                 "heuristic_rank": None if h is None else [t["label"] for t in ts].index(h["label"]) + 1}
out["M4_actuator_penalty"] = act

(HERE / "MATCHED_METHOD_RESULTS.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: v for k, v in out.items() if k not in ("M1_replay_G1_certified",)}, indent=1, default=float)[:9000])
m1 = out["M1_replay_G1_certified"]
print("M1 orders", m1["orders"], "SENS", m1["SENS_order"], "SENS==GEOM", m1["SENS_equals_GEOM_order"])
print("M1 first E1", m1["first_e1_core_h"], "SENS", m1["SENS_first_e1_core_h"], "first target", m1["first_target_core_h"])
print("M1 budget", json.dumps(m1["budget_points"]))
print("exh", m1["exhaustive_core_h"], "tier3", out["measured_tier3_core_h"])
