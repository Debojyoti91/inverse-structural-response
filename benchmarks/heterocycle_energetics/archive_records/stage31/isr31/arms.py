"""Fair comparison of selection strategies by replay on exhaustively measured pilot data (STAGE31_PROTOCOL section 6).

Every arm pays for what it measures, in measured allocated core-h, including the cost of the information it uses:
  CHEM   chemistry-only ranking: conjugate Bayesian linear model of N on substituent features (Hansch sigma_m/sigma_p, annulation flags),
         prior fitted on Stage 26-30 development data only; pays Tier 1 + Tier 2 per pick (Tier 2 needs the relaxed neutral)
  GEOM   geometry heuristic without ISR: pays Tier 1 for all, then Tier 2 in order of the ring-angle opening at the target nitrogen
  ISR    ISR-informed: pays the family ISR-guidance cost (setup + clamp ladder) + Tier 1 for all, then Tier 2 in order of p1/c2 with
         p1 = P(N meets tau) * 1[rho >= 0.5] * P(A/N >= 0.5 | N meets tau), N ~ Normal(A_pred + mu_rest, sigma_A^2 + sigma_rest^2), remainder
         prior generic (0 +- 6 kJ/mol) unless the family has its own development data; updated online from paid Tier-2 results
  RAND   conventional composition search: direct Tier 1 + 2 screening in random order (expected over permutations)
  EXH    exhaustive (reference)
Every arm pays Tier 3 (counterfactual block, then certification) for each pick that is E1-eligible (target met and rho >= 0.5).
Outcomes: functional-target successes and geometry-mediated (E1) successes vs cumulative core-h; budget-matched comparisons at
25/50/75/100 % of the exhaustive cost; core-h to the first success. All descriptive at pilot scale."""
from __future__ import annotations

import itertools
import math

import numpy as np

FEATURES = ("one", "sigma_p", "sigma_m", "ann", "ann_small", "pi_donor_O_S")
NOISE_SD, PRIOR_SD = 2.0, 6.0


def phi(f: dict):
    return np.array([1.0, f.get("sigma_p", 0.0), f.get("sigma_m", 0.0), f.get("ann", 0.0), f.get("ann_small", 0.0), f.get("pi_donor_O_S", 0.0)])


def blr(Xtr, ytr, Xq, prior_mean, prior_sd=PRIOR_SD, noise=NOISE_SD):
    p = len(prior_mean)
    S0inv = np.eye(p) / prior_sd ** 2
    if len(ytr):
        Sinv = S0inv + Xtr.T @ Xtr / noise ** 2
        S = np.linalg.inv(Sinv)
        m = S @ (S0inv @ prior_mean + Xtr.T @ ytr / noise ** 2)
    else:
        S, m = np.linalg.inv(S0inv), prior_mean
    mu = Xq @ m
    sd = np.sqrt(np.einsum("ij,jk,ik->i", Xq, S, Xq) + noise ** 2)
    return mu, sd


def Phi(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def p_target(mu, sd, tau):
    return Phi((tau - mu) / sd) if tau < 0 else 1 - Phi((tau - mu) / sd)


def chem_prior(dev: list):
    """Least-squares prior mean on development rows [{"features":..., "N":...}] (ridge 1e-3)."""
    X = np.array([phi(r["features"]) for r in dev])
    y = np.array([r["N"] for r in dev])
    return np.linalg.solve(X.T @ X + 1e-3 * np.eye(X.shape[1]), X.T @ y)


def replay(T: dict, arm: str, tau: float, guidance_cost=0.0, chem_prior_mean=None, rest_prior=(0.0, 6.0), order=None):
    """T: {cid: {"c1": core-h Tier 1, "c2": Tier 2, "c3": Tier 3 if E1-eligible, "N", "rho", "A_pred", "dangle_target_N", "features",
    "target_met": bool, "e1": True/False/None}}. Returns the cumulative curve [(core-h, n_target, n_e1, cid)]."""
    ids = list(T)
    spent, curve, paid = guidance_cost, [], []
    nt = ne = 0
    if arm in ("GEOM", "ISR"):
        spent += sum(T[c]["c1"] for c in ids)
        curve.append((spent, 0, 0, "tier1_all"))
    remaining = list(order) if order else list(ids)
    while remaining:
        if arm == "CHEM":
            X = np.array([phi(T[c]["features"]) for c in paid]) if paid else np.zeros((0, len(FEATURES)))
            y = np.array([T[c]["N"] for c in paid])
            mu, sd = blr(X, y, np.array([phi(T[c]["features"]) for c in remaining]), chem_prior_mean)
            score = [p_target(m, s, tau) / (T[c]["c1"] + T[c]["c2"]) for c, m, s in zip(remaining, mu, sd)]
            pick = remaining[int(np.argmax(score))]
        elif arm == "GEOM":
            pick = max(remaining, key=lambda c: T[c]["dangle_target_N"])          # chemist heuristic: pre-open the ring angle at the target N
        elif arm == "ISR":
            rest = [T[c]["N"] - T[c]["A_pred"] for c in paid]
            m0, s0 = rest_prior
            if rest:                                                    # conjugate normal update of the remainder mean (known noise)
                prec = 1 / s0 ** 2 + len(rest) / NOISE_SD ** 2
                m0, s0 = (m0 / s0 ** 2 + sum(rest) / NOISE_SD ** 2) / prec, math.sqrt(1 / prec + NOISE_SD ** 2)

            def p1(c):
                A = T[c]["A_pred"]
                sA = max(1.0, 0.25 * abs(A))
                mu, sd = A + m0, math.sqrt(sA ** 2 + s0 ** 2)
                if T[c]["rho"] < 0.5:
                    return 0.0
                pt = p_target(mu, sd, tau)
                xs = np.random.default_rng(0).normal(mu, sd, 4000)     # P(A/N >= 0.5 | N meets tau) by sampling the predictive N
                ok = (np.abs(xs) >= abs(tau)) & (np.sign(xs) == np.sign(tau))
                pg = float(np.mean((A / xs[ok]) >= 0.5)) if ok.any() else 0.0
                return pt * pg + 1e-6 * pt                              # tiny tie-break on the target probability
            pick = max(remaining, key=lambda c: p1(c) / T[c]["c2"])
        else:                                                           # RAND / EXH: given order
            pick = remaining[0]
        remaining.remove(pick)
        paid.append(pick)
        spent += (0.0 if arm in ("GEOM", "ISR") else T[pick]["c1"]) + T[pick]["c2"]
        nt += int(bool(T[pick]["target_met"]))
        if T[pick].get("c3") is not None and T[pick]["target_met"] and T[pick]["rho"] >= 0.5:
            spent += T[pick]["c3"]
            ne += int(T[pick].get("e1") is True)
        curve.append((spent, nt, ne, pick))
    return curve


def at_budget(curve, B):
    best = (0, 0)
    for s, nt, ne, _ in curve:
        if s <= B + 1e-9:
            best = (nt, ne)
    return best


def first_cost(curve, which=2):
    for row in curve:
        if row[which] > 0:
            return row[0]
    return None


def compare(T: dict, tau: float, guidance_cost: float, chem_prior_mean, rest_prior=(0.0, 6.0), n_perm=2000, seed=20261031):
    exh = replay(T, "EXH", tau)
    total = exh[-1][0]
    arms = {"EXH": exh, "CHEM": replay(T, "CHEM", tau, chem_prior_mean=chem_prior_mean), "GEOM": replay(T, "GEOM", tau),
            "ISR": replay(T, "ISR", tau, guidance_cost=guidance_cost, rest_prior=rest_prior)}
    rng = np.random.default_rng(seed)
    ids = list(T)
    perms = [list(p) for p in itertools.permutations(ids)] if math.factorial(len(ids)) <= n_perm else [list(rng.permutation(ids)) for _ in range(n_perm)]
    rand = [replay(T, "RAND", tau, order=p) for p in perms]
    out = {"exhaustive_core_h": total, "budget_points": {}}
    for f in (0.25, 0.5, 0.75, 1.0):
        B = f * total
        row = {a: dict(zip(("target", "e1"), at_budget(c, B))) for a, c in arms.items()}
        rt = np.array([at_budget(c, B) for c in rand])
        row["RAND_mean"] = {"target": float(rt[:, 0].mean()), "e1": float(rt[:, 1].mean())}
        out["budget_points"][f"{int(f * 100)}%"] = row
    out["first_target_core_h"] = {a: first_cost(c, 1) for a, c in arms.items()} | {"RAND_median": float(np.median([first_cost(c, 1) or np.inf for c in rand]))}
    out["first_e1_core_h"] = {a: first_cost(c, 2) for a, c in arms.items()} | {"RAND_median": float(np.median([first_cost(c, 2) or np.inf for c in rand]))}
    out["curves"] = {a: c for a, c in arms.items()}
    out["per_core_h_at_100%"] = {a: {k: v / out["exhaustive_core_h"] for k, v in out["budget_points"]["100%"][a].items()} for a in arms}
    return out
