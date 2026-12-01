"""Frozen replay of selection strategies A0-A5 on the complete P2 screen (P2_AMENDMENT_1 section 7). Zero QM.
Input: a table {candidate: {"cost_t1", "cost_t2", "valid", "N_par", "dtheta_par", "EP1", "EP2"}} plus model-projected costs for decisions.
Information discipline: an arm sees N_par of a candidate only after paying for it; theta only if it pays all Tier 1 up front (A3, A4, A5)."""
import json, sys
from math import erf, sqrt
from pathlib import Path

import numpy as np

TAU, S_B, DTHETA = -6.66, -5.3034, 2.56143
SEED = 20261030
SIGMA = {"H": (0, 0), "Me": (-0.07, -0.17), "tBu": (-0.10, -0.20), "SiMe3": (-0.04, -0.07), "Ph": (0.06, -0.01), "F": (0.34, 0.06), "OMe": (0.12, -0.27),
         "Cl": (0.37, 0.23), "SMe": (0.15, 0.00), "NH2": (-0.16, -0.66), "CN": (0.56, 0.66), "CF3": (0.43, 0.54),
         "satring": (-0.07, -0.17), "benzo": (0.0, 0.0), "oxaring": (0.10, 0.00)}
# (position class, substituent key, ring size, hetero ring flag)
DESC = {"L01": ("C3", "Me", 0, 0), "L02": ("C3", "tBu", 0, 0), "L03": ("C3", "SiMe3", 0, 0), "L04": ("C3", "Ph", 0, 0), "L05": ("C3", "F", 0, 0),
        "L06": ("C3", "OMe", 0, 0), "L07": ("C3", "Cl", 0, 0), "L08": ("C3", "SMe", 0, 0), "L09": ("C3", "NH2", 0, 0), "L10": ("C3", "CN", 0, 0),
        "L11": ("C3", "CF3", 0, 0), "L12": ("C56", "satring", 4, 0), "L13": ("C56", "satring", 7, 0), "L14": ("C56", "benzo", 6, 0),
        "L16": ("C56", "oxaring", 5, 1), "L17": ("C6", "Me", 0, 0), "L18": ("C5", "Me", 0, 0), "L19": ("C6", "CF3", 0, 0), "L20": ("C5", "CF3", 0, 0),
        "M": ("C56", "satring", 0, 0), "P5": ("C56", "satring", 5, 0), "T6": ("C56", "satring", 6, 0)}
DEV = {"M": {"N_par": 1.3974, "dtheta_par": 118.05659942041693 - 118.41495533453173},          # Stage-28 values vs parent (development only)
       "P5": {"N_par": -1.5722, "dtheta_par": 119.03646880197086 - 118.41495533453173},
       "T6": {"N_par": 2.81, "dtheta_par": 118.059 - 118.41495533453173}}
FAM = {**{f"L{i:02d}": "C3" for i in range(1, 12)}, "L12": "ANN_SAT", "L13": "ANN_SAT", "L14": "ANN_AROM", "L16": "ANN_HET",
       **{k: "ELEC" for k in ("L17", "L18", "L19", "L20")}}
REST_PRIOR = {"C3": (0.0, 6.0), "ANN_SAT": (0.7, 2.0), "ANN_AROM": (0.0, 6.0), "ANN_HET": (0.0, 6.0), "ELEC": (0.0, 8.0)}
NOISE = 2.0


def phi(c, with_theta=None):
    pos, sub, ring, het = DESC[c]
    sm, sp = SIGMA[sub]
    v = [1.0] + [1.0 if pos == p else 0.0 for p in ("C3", "C5", "C6", "C56")] + [sm, sp, ring / 7.0, float(het)]
    if with_theta is not None:
        v.append(with_theta)
    return np.array(v)


def blr_predict(Xtr, ytr, Xq, prior_sd=6.0, noise=NOISE):
    d = Xq.shape[1]
    A = np.eye(d) / prior_sd ** 2
    b = np.zeros(d)
    if len(ytr):
        A = A + Xtr.T @ Xtr / noise ** 2
        b = Xtr.T @ ytr / noise ** 2
    S = np.linalg.inv(A)
    m = S @ b
    mu = Xq @ m
    var = np.einsum("ij,jk,ik->i", Xq, S, Xq) + noise ** 2
    return mu, np.sqrt(var)


def Phi(z):
    return 0.5 * (1 + erf(z / sqrt(2)))


def run_arm(arm, T, proj, seed=0):
    """Returns ordered list of (candidate, cumulative cost, EP1 cum, EP2 cum)."""
    cands = sorted(T)
    rng = np.random.default_rng(SEED + seed)
    seen, order, cost, e1, e2, curve = {}, [], 0.0, 0, 0, []
    pays_all_t1 = arm in ("A3", "A4", "A5", "A0")
    if pays_all_t1:
        cost = sum(T[c]["cost_t1"] for c in cands)
    remaining = list(cands)
    dev_X = [phi(k, (DEV[k]["dtheta_par"] if arm == "A5" else None)) for k in DEV]
    dev_y = [DEV[k]["N_par"] for k in DEV]
    while remaining:
        if arm in ("A0",):
            pick = remaining[0]
        elif arm == "A1":
            pick = remaining[int(rng.integers(len(remaining)))]
        elif arm in ("A2", "A5"):
            if len(order) == 0:
                pick = remaining[int(rng.integers(len(remaining)))]
            elif len(order) == 1:
                Xs = np.array([phi(c) for c in cands]); mu_, sd_ = Xs.mean(0), Xs.std(0) + 1e-9
                z = {c: (phi(c) - mu_) / sd_ for c in cands}
                pick = max(remaining, key=lambda c: min(np.linalg.norm(z[c] - z[o]) for o in order))
            else:
                th = (lambda c: T[c]["dtheta_par"]) if arm == "A5" else (lambda c: None)
                Xtr = np.array(dev_X + [phi(c, th(c)) for c in order if T[c]["valid"]])
                ytr = np.array(dev_y + [T[c]["N_par"] for c in order if T[c]["valid"]])
                Xq = np.array([phi(c, th(c)) for c in remaining])
                mu, sd = blr_predict(Xtr, ytr, Xq)
                c_dec = [(proj[c]["t2"] if arm == "A5" else proj[c]["t1"] + proj[c]["t2"]) for c in remaining]
                score = [Phi((TAU - m) / s) / cc for m, s, cc in zip(mu, sd, c_dec)]
                pick = remaining[int(np.argmax(score))]
        elif arm == "A3":
            pick = max(remaining, key=lambda c: T[c]["dtheta_par"])
        elif arm == "A4":
            post = {}
            for fam, (m0, s0) in REST_PRIOR.items():
                obs = [T[c]["N_par"] - S_B * T[c]["dtheta_par"] for c in order if T[c]["valid"] and FAM[c] == fam]
                prec = 1 / s0 ** 2 + len(obs) / NOISE ** 2
                mean = (m0 / s0 ** 2 + sum(obs) / NOISE ** 2) / prec
                post[fam] = (mean, sqrt(1 / prec))
            def scores(c):
                A = S_B * T[c]["dtheta_par"]
                m, s_r = post[FAM[c]]
                mu = A + m
                sd = sqrt(max(1.0, 0.25 * abs(A)) ** 2 + s_r ** 2 + NOISE ** 2)
                pN = Phi((TAU - mu) / sd)
                p1 = (max(0.0, Phi((TAU - mu) / sd) - Phi((2 * A - mu) / sd)) if 2 * A < TAU else 0.0) * (1.0 if T[c]["dtheta_par"] / DTHETA >= 0.5 else 0.0)
                return p1 / proj[c]["t2"], pN / proj[c]["t2"]
            sc = {c: scores(c) for c in remaining}
            if any(v[0] > 0 for v in sc.values()):
                pick = max(remaining, key=lambda c: sc[c][0])
            else:
                pick = max(remaining, key=lambda c: sc[c][1])
        remaining.remove(pick)
        order.append(pick)
        cost += T[pick]["cost_t2"] + (0.0 if pays_all_t1 else T[pick]["cost_t1"])
        e1 += int(T[pick]["EP1"]); e2 += int(T[pick]["EP2"])
        curve.append((pick, cost, e1, e2))
    return curve


def metrics(curve, budget_total):
    out = {}
    for k, idx in (("EP1", 2), ("EP2", 3)):
        first = next((c[1] for c in curve if c[idx] >= 1), None)
        out[f"cost_to_first_{k}"] = first
        for frac in (0.25, 0.5):
            out[f"{k}_at_{int(frac*100)}pct"] = max([c[idx] for c in curve if c[1] <= frac * budget_total] or [0])
        out[f"{k}_total"] = curve[-1][idx]
    return out


def replay(T, proj):
    budget = sum(T[c]["cost_t1"] + T[c]["cost_t2"] for c in T)
    res = {"A0_budget": budget}
    for arm in ("A0", "A3", "A4"):
        cur = run_arm(arm, T, proj)
        res[arm] = {"order": [c[0] for c in cur], "curve": cur, **metrics(cur, budget)}
    for arm, n in (("A1", 10000), ("A2", 1000), ("A5", 1000)):
        ms = [metrics(run_arm(arm, T, proj, seed=s), budget) for s in range(n)]
        agg = {}
        for k in ms[0]:
            v = [m[k] for m in ms]
            if all(x is None for x in v):
                agg[k] = None
                continue
            vv = np.array([np.nan if x is None else x for x in v], float)
            agg[k] = {"mean": float(np.nanmean(vv)), "median": float(np.nanmedian(vv)), "p10": float(np.nanpercentile(vv, 10)),
                      "p90": float(np.nanpercentile(vv, 90)), "frac_none": float(np.mean(np.isnan(vv)))}
        res[arm] = {"n_seeds": n, **agg}
    return res


if __name__ == "__main__":
    T = json.loads(Path(sys.argv[1]).read_text())
    proj = json.loads(Path(sys.argv[2]).read_text())
    out = replay(T, proj)
    Path(sys.argv[3]).write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("curve", "order")} if isinstance(v, dict) else v for k, v in out.items()}, indent=1, default=float))
