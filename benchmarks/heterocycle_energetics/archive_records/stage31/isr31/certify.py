"""Certification criteria V1-V7 (stage30/BENCHMARK_AND_BASELINES.md section 3.1) with the two stricter readings fixed in P4 Amendment 3
(V2 needs RESOLVED; V7 replica must reproduce E to <= 0.05 kJ/mol), generalised to a family target direction sigma = sign(ddelta_plus).
For the 1,2,4-triazine family sigma = -1 and every rule reduces exactly to the frozen Stage-30 form.

Each criterion is PASS / FAIL / UNPERFORMED. Verdict (frozen Amendment-1 logic):
  NOT_E1 (FAIL)            any performed criterion fails
  E1_NOT_DETERMINABLE      nothing failed, something unperformed or the decomposition is not determinate
  E1 (PASS)                every criterion performed and passed
Conformer populations are averaged only over DISTINCT minima (io.same_structure); a start that relaxed into an existing minimum is
never counted twice (the P4 Amendment-4 report defect)."""
from __future__ import annotations

import numpy as np

from . import config as K
from .io import same_structure

PASS, FAIL, UNPERF = "PASS", "FAIL", "UNPERFORMED"


def sgn(x):
    return 0 if x == 0 else (1 if x > 0 else -1)


def rho_class(rho):
    return "SUSTAINED" if rho >= 0.5 else "WEAK" if rho >= 0.2 else "NONE" if abs(rho) < 0.2 else "OPPOSITE"


def meets_target(N, tau):
    return sgn(N) == sgn(tau) and abs(N) >= abs(tau)


def agree(A, A_pred):
    return bool(abs(A - A_pred) <= max(1.0, 0.25 * abs(A_pred)) and (abs(A_pred) < 1 or sgn(A) == sgn(A_pred)))


def resolved(v, v_pbe0, u_num, states_ok=True):
    """Stage-28 RESOLVED rule."""
    cl = {"abs_ge_1": abs(v) >= 1.0, "abs_ge_3u_num": u_num is not None and abs(v) >= 3 * u_num, "pbe0_same_sign": sgn(v_pbe0) == sgn(v),
          "pbe0_abs_ge_1": abs(v_pbe0) >= 1.0, "u_meth_lt_abs": abs(v - v_pbe0) < abs(v), "states_ok": bool(states_ok)}
    return all(cl.values()), cl


def gamma_ok(A, N, sigma):
    return bool(sgn(A) == sigma and sgn(N) == sigma and A / N >= 0.5)       # N = 0 has no sign -> False before any division


def v6_thermo(N_el, ddG_by_T: dict, ddG298_primary: float, qrrho298: float):
    sigma = sgn(N_el)
    cl = {"sign_298": sgn(ddG298_primary) == sigma, "magnitude_298_ge_half_N": abs(ddG298_primary) >= 0.5 * abs(N_el),
          "sign_all_T": all(sgn(v) == sigma for v in ddG_by_T.values()), "sign_qRRHO_298": sgn(qrrho298) == sigma}
    return all(cl.values()), cl


def evaluate(ev: dict, fam: K.Family) -> dict:
    """ev keys (missing = unperformed): rho, N, N_pbe0, A_pred, decomp (B3LYP), decomp_pbe0, decomposition_determinate,
    states_ok (all species), minima {species: VERIFIED_MINIMUM|NOT_A_MINIMUM}, lowest_declared_conformers (bool),
    replica_dE (kJ/mol), thermo {ddG_by_T, ddG298_primary, qrrho298, parent_reproduces}."""
    sigma = sgn(fam.ddelta_plus)
    tau = fam.tau
    V, failed, unperf = {}, [], []
    u_num = max(K.U_NUM_FLOOR, abs(ev["replica_dE"])) if ev.get("replica_dE") is not None else None
    u_eff = u_num if u_num is not None else K.U_NUM_FLOOR
    # V1
    if ev.get("rho") is None:
        V["V1"] = {"status": UNPERF}
    else:
        c = rho_class(ev["rho"])
        V["V1"] = {"status": PASS if c == "SUSTAINED" else FAIL, "rho": ev["rho"], "class": c}
    # V3
    N = ev.get("N")
    if N is None:
        V["V3"] = {"status": UNPERF}
    else:
        v3 = {"N": N, "meets_tau": meets_target(N, tau), "tau": tau}
        if ev.get("N_pbe0") is not None:
            ok, cl = resolved(N, ev["N_pbe0"], u_eff, ev.get("states_ok", False))
            v3.update({"N_pbe0": ev["N_pbe0"], "u_meth": abs(N - ev["N_pbe0"]), "resolved_clauses": cl, "resolved": ok})
            if not v3["meets_tau"] or (u_num is not None and not ok) or not all(v for k, v in cl.items() if k != "abs_ge_3u_num"):
                v3["status"] = FAIL
            else:
                v3["status"] = PASS if u_num is not None else UNPERF
        else:
            v3["status"] = FAIL if not v3["meets_tau"] else UNPERF
        V["V3"] = v3
    # V2 / V4 / V5 need the decomposition
    d, dp = ev.get("decomp"), ev.get("decomp_pbe0")
    if d is None or not ev.get("decomposition_determinate", False):
        V["V2"] = {"status": UNPERF, "reason": "no determinate counterfactual decomposition"}
        V["V4"] = {"status": UNPERF, "reason": "no determinate counterfactual decomposition"}
        if d is not None:
            V["V2"]["A_measured_but_indeterminate"] = d["A"]
    else:
        A, Ap = d["A"], ev["A_pred"]
        v2 = {"A": A, "A_pred": Ap, "band": [Ap - max(1.0, 0.25 * abs(Ap)), Ap + max(1.0, 0.25 * abs(Ap))], "agree": agree(A, Ap)}
        if dp is not None:
            ok, cl = resolved(A, dp["A"], u_eff, ev.get("states_ok", False))
            v2.update({"A_pbe0": dp["A"], "resolved_clauses": cl, "resolved": ok})
            if not v2["agree"] or (u_num is not None and not ok) or not all(v for k, v in cl.items() if k != "abs_ge_3u_num"):
                v2["status"] = FAIL
            else:
                v2["status"] = PASS if u_num is not None else UNPERF
        else:
            v2["status"] = FAIL if not v2["agree"] else UNPERF
        V["V2"] = v2
        V["V4"] = {"status": PASS if gamma_ok(A, d["N"], sigma) else FAIL, "gamma": A / d["N"] if abs(d["N"]) > 1e-12 else None, "threshold_A": 0.5 * d["N"]}
    if N is not None and ev.get("N_pbe0") is not None and d is not None and dp is not None and ev.get("decomposition_determinate"):
        n_ok = abs(N - ev["N_pbe0"]) <= max(1.0, 0.25 * abs(N))
        a_ok = abs(d["A"] - dp["A"]) <= max(1.0, 0.25 * abs(d["A"]))
        V["V5"] = {"status": PASS if (n_ok and a_ok) else FAIL, "N_agree": n_ok, "A_agree": a_ok}
    elif N is not None and ev.get("N_pbe0") is not None and abs(N - ev["N_pbe0"]) > max(1.0, 0.25 * abs(N)):
        V["V5"] = {"status": FAIL, "N_agree": False}
    else:
        V["V5"] = {"status": UNPERF}
    # V6
    th = ev.get("thermo")
    if th is None or N is None:
        V["V6"] = {"status": UNPERF}
    else:
        ok, cl = v6_thermo(N, th["ddG_by_T"], th["ddG298_primary"], th["qrrho298"])
        V["V6"] = {"status": PASS if ok else FAIL, "clauses": cl, **{k: th[k] for k in ("ddG298_primary", "qrrho298")}}
        if not th.get("parent_reproduces", True):
            V["V6"]["status"] = UNPERF
            V["V6"]["reason"] = "parent frequency reproduction failed"
    # V7
    minima = ev.get("minima") or {}
    states = ev.get("states_ok")
    v7 = {"states_ok": states, "minima": minima, "lowest_declared_conformers": ev.get("lowest_declared_conformers"), "replica_dE": ev.get("replica_dE"),
          "u_num": u_num}
    bad = (states is False) or any(m == "NOT_A_MINIMUM" for m in minima.values()) or (ev.get("replica_dE") is not None and abs(ev["replica_dE"]) > K.U_NUM_FLOOR) \
        or ev.get("lowest_declared_conformers") is False
    incomplete = states is None or not minima or any(m not in ("VERIFIED_MINIMUM", "NOT_A_MINIMUM") for m in minima.values()) or ev.get("replica_dE") is None \
        or ev.get("lowest_declared_conformers") is None
    v7["status"] = FAIL if bad else (UNPERF if incomplete else PASS)
    V["V7"] = v7
    for k in ("V1", "V2", "V3", "V4", "V5", "V6", "V7"):
        if V[k]["status"] == FAIL:
            failed.append(k)
        elif V[k]["status"] == UNPERF:
            unperf.append(k)
    if d is not None and not ev.get("decomposition_determinate", False):
        unperf.append("decomposition INDETERMINATE")
    verdict = "NOT_E1 (FAIL)" if failed else ("E1_NOT_DETERMINABLE" if unperf else "E1 (PASS)")
    return {"criteria": V, "failed": failed, "unperformed": unperf, "verdict": verdict, "u_num": u_num, "sigma": sigma}


def outcome_class(cert: dict, valid_setup=True) -> str:
    """Benchmark section 3.2 (first matching row), evaluated only on performed criteria."""
    if not valid_setup:
        return "F_SETUP"
    s = {k: v["status"] for k, v in cert["criteria"].items()}
    if all(s[k] == PASS for k in ("V1", "V2", "V3", "V4", "V5", "V6", "V7")):
        return "E1"
    if all(s[k] == PASS for k in ("V3", "V5", "V6", "V7")) and (s["V4"] == FAIL or s["V1"] == FAIL):
        return "E2"
    v1 = cert["criteria"]["V1"]
    if v1.get("rho") is not None and v1["rho"] >= 0.2 and cert["criteria"]["V2"].get("agree") and not cert["criteria"]["V3"].get("meets_tau", False):
        return "E3"
    if any(v == UNPERF for v in s.values()):
        return "UNDETERMINED"
    return "F_NONE"


# ---------------------------------------------------------------------- conformers
def distinct_minima(structs: list):
    """structs: [{"uid", "sym", "x", "E_kJ"}]. Groups starts that converged to the same minimum (permutation-invariant geometry and energy
    within tolerance). Returns the list of distinct minima (lowest-energy representative of each group) and the grouping."""
    groups = []
    for s in sorted(structs, key=lambda r: r["E_kJ"]):
        for g in groups:
            r = g[0]
            if abs(s["E_kJ"] - r["E_kJ"]) <= K.SAME_ENERGY_TOL_KJ and same_structure(r["sym"], r["x"], s["sym"], s["x"], K.SAME_STRUCTURE_TOL_A):
                g.append(s)
                break
        else:
            groups.append([s])
    return [g[0] for g in groups], [[m["uid"] for m in g] for g in groups]


def boltzmann_G(G_kJ: list, T=298.15):
    """Effective free energy of a set of DISTINCT minima with equal degeneracy."""
    G = np.asarray(G_kJ, float)
    m = G.min()
    w = np.exp(-(G - m) / (K.R_KJ * T))
    return float(m - K.R_KJ * T * np.log(w.sum())), (w / w.sum()).tolist()
