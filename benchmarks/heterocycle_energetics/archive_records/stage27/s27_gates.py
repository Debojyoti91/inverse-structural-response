"""Stage 27 (zero QM): Gate A, Stage-B evaluation (constrained protonation cycle, claim rule, descriptor test, quantitative-control metrics,
backup trigger) and PREDICTIONS_C. Applies STAGE27_CRITERIA.md sections 1-5 and 8 to stored unit results only."""
import json
from pathlib import Path

import numpy as np

S27 = Path(__file__).resolve().parent
RUN = S27 / "run"
KJ = 2625.4996                       # kJ/mol per Eh
R_KJ = 8.314462618e-3                # kJ/mol/K
T, P = 298.15, 101325.0
DTHETA = 2.56143
EXP = {"PA": {"lut": 958.9, "cpp": 957.5, "thq": 966.0}, "GB": {"lut": 927.0, "cpp": 925.6, "thq": 934.1}}
FDIFF = {"theta_plus": 0.0247, "theta_minus": -0.0104, "parent": 0.0075}      # f-(N2)-f-(N1), stored Stage-25/23 values (e)
PAIRS = (("N2", "N1"), ("N4", "N1"), ("N2", "N4"))


def rj(p):
    return json.loads(Path(p).read_text())


def res(i):
    p = RUN / "sp" / i / "result.json"
    return rj(p) if p.exists() else None


def wjson(p, o):
    Path(p).write_text(json.dumps(o, indent=1, default=float))


def proton_thermo():
    """Free proton, ideal gas: H = 5/2 RT; S from Sackur-Tetrode at (T, P); kJ/mol."""
    k, h, amu, NA = 1.380649e-23, 6.62607015e-34, 1.66053906660e-27, 6.02214076e23
    m = 1.007276466621 * amu
    s = R_KJ * 1000 * (np.log((2 * np.pi * m * k * T / h ** 2) ** 1.5 * k * T / P) + 2.5) / 1000      # kJ/mol/K
    H = 2.5 * R_KJ * T
    return {"H": H, "S": s, "G": H - T * s}


def state_ok(r, need_hess):
    """Amendment 1: stability from the L_geo record (or, for species run before it, the separate stability_Lgeo.json; their L_E
    stability results must also pass); L_E SCF converged with HOMO-LUMO gap >= 1.0 eV; mapping."""
    le = r["L_E"]
    if r.get("protocol") == "A1":
        stab = r["L_geo_stability"]
    else:
        f = RUN / "sp" / r["id"] / "stability_Lgeo.json"
        stab = rj(f) if f.exists() else {"converged": False, "internal_stable": False, "external_stable": False}
        stab = dict(stab, internal_stable=stab["internal_stable"] and le.get("internal_stable", False),
                    external_stable=stab["external_stable"] and le.get("external_stable", False))
    gap = le.get("homo_lumo_gap_eV")
    ok = (le["converged"] and stab["converged"] and stab["internal_stable"] and stab["external_stable"] and (gap is None or gap >= 1.0)
          and r["mapping"]["ok"])
    if need_hess and r["thermo"] is not None:
        im = [v for v in r["thermo"]["imag_cm1"]]
        ok = ok and (len(im) == 0 or (len(im) == 1 and im[0] < 30.0))
    return bool(ok)


def E(i, method="b3lyp"):
    r = res(i)
    if r is None:
        return None
    blk = r["L_E"] if method == "b3lyp" else r["L_M"]
    return None if blk is None else blk["E_Eh"] * KJ


def HG(i, which):
    r = res(i)
    if r is None or r["thermo"] is None:
        return None
    return r["L_E"]["E_Eh"] * KJ + r["thermo"][f"{which}corr_Eh"] * KJ


# ---------------------------------------------------------------------- Gate A
def gate_a():
    ids = ("lut", "lutH", "cpp", "cppH", "thq", "thqH")
    rs = {i: res(i) for i in ids}
    out = {"species_state_ok": {i: (state_ok(r, True) if r else None) for i, r in rs.items()}}
    if any(r is None for r in rs.values()) or any(r["thermo"] is None for r in rs.values()):
        out["gate"] = "NOT_EVALUABLE"
        wjson(RUN / "GATE_A.json", out)
        return out
    hp = proton_thermo()
    calc = {}
    for b in ("lut", "cpp", "thq"):
        calc[b] = {"PA_el": E(b) - E(b + "H"),
                   "PA298": HG(b, "H") + hp["H"] - HG(b + "H", "H"),
                   "GB298": HG(b, "G") + hp["G"] - HG(b + "H", "G"),
                   "PA_el_pbe0": E(b, "pbe0") - E(b + "H", "pbe0")}
    out["proton"] = hp
    out["calc_kJmol"] = calc
    out["exp_kJmol"] = EXP
    checks = {}
    for q, key in (("PA", "PA298"), ("GB", "GB298")):
        d1c, d1e = calc["cpp"][key] - calc["thq"][key], EXP[q]["cpp"] - EXP[q]["thq"]
        d2c, d2e = calc["cpp"][key] - calc["lut"][key], EXP[q]["cpp"] - EXP[q]["lut"]
        checks[q] = {"cpp_minus_thq": {"calc": d1c, "exp": d1e, "ok": abs(d1c - d1e) <= 4.0 and d1c < 0},
                     "cpp_minus_lut": {"calc": d2c, "exp": d2e, "ok": abs(d2c - d2e) <= 4.0}}
    out["checks"] = checks
    out["electronic_differences_reported_only"] = {"cpp_minus_thq": calc["cpp"]["PA_el"] - calc["thq"]["PA_el"],
                                                    "cpp_minus_lut": calc["cpp"]["PA_el"] - calc["lut"]["PA_el"]}
    out["absolute_vs_exp_reported_only"] = {b: {"PA298_minus_exp": calc[b]["PA298"] - EXP["PA"][b], "GB298_minus_exp": calc[b]["GB298"] - EXP["GB"][b]} for b in calc}
    allok = all(c["ok"] for q in checks.values() for c in q.values()) and all(out["species_state_ok"].values())
    out["gate"] = "PASS" if allok else "FAIL"
    wjson(RUN / "GATE_A.json", out)
    return out


# ---------------------------------------------------------------------- Stage B
def delta_site(prefix, i, j, method):
    a, b = E(f"{prefix}H{i[1]}", method), E(f"{prefix}H{j[1]}", method)
    return None if a is None or b is None else a - b


def stage_b():
    out = {}
    rep, ref = E("tzH2_rep"), E("tzH2")
    u_num = max(0.05, abs(rep - ref)) if rep is not None and ref is not None else None
    out["u_num_kJ"] = u_num
    out["u_num_detail"] = {"E_rep_minus_E_ref_kJ": None if rep is None else rep - ref}
    pre = {"theta0": "tzs", "theta_plus": "tzp", "theta_minus": "tzm"}
    neut = {"theta0": "tz", "theta_plus": "tzp", "theta_minus": "tzm"}
    delta = {}
    for c, p in pre.items():
        delta[c] = {f"{i}-{j}": {m: delta_site(p, i, j, m) for m in ("b3lyp", "pbe0")} for i, j in PAIRS}
    out["deltaE_el_site_kJ"] = delta
    involved_ok = lambda c: all((res(f"{pre[c]}H{k[1]}") is not None and state_ok(res(f"{pre[c]}H{k[1]}"), False)) for k in ("N1", "N2", "N4"))
    claims = {}
    for c in ("theta_plus", "theta_minus"):
        claims[c] = {}
        for i, j in PAIRS:
            key = f"{i}-{j}"
            b = None if delta[c][key]["b3lyp"] is None or delta["theta0"][key]["b3lyp"] is None else delta[c][key]["b3lyp"] - delta["theta0"][key]["b3lyp"]
            q = None if delta[c][key]["pbe0"] is None or delta["theta0"][key]["pbe0"] is None else delta[c][key]["pbe0"] - delta["theta0"][key]["pbe0"]
            st = involved_ok(c) and involved_ok("theta0")
            ok = (b is not None and q is not None and u_num is not None and abs(b) >= 1.0 and abs(b) >= 3 * u_num and np.sign(q) == np.sign(b)
                  and abs(q) >= 1.0 and abs(b - q) < abs(b) and st)
            claims[c][key] = {"ddelta_b3lyp": b, "ddelta_pbe0": q, "u_meth": None if (b is None or q is None) else abs(b - q), "states_ok": st,
                              "class": "RESOLVED" if ok else "NOT_RESOLVED"}
    out["ddelta_kJ"] = claims
    # per-site constrained PA_el shifts
    shifts = {}
    for c in ("theta_plus", "theta_minus"):
        shifts[c] = {}
        for k in ("N1", "N2", "N4"):
            try:
                pac = E(neut[c]) - E(f"{pre[c]}H{k[1]}")
                pa0 = E("tz") - E(f"tzsH{k[1]}")
                shifts[c][k] = pac - pa0
            except TypeError:
                shifts[c][k] = None
    out["constrained_PA_el_shift_kJ"] = shifts
    # descriptor sign test (N2-N1): predicted negative at +, positive at -
    d = claims
    out["descriptor_test_N2-N1"] = {c: {"predicted_sign": -1 if c == "theta_plus" else 1, "ddelta_b3lyp": d[c]["N2-N1"]["ddelta_b3lyp"],
                                        "consistent": None if d[c]["N2-N1"]["ddelta_b3lyp"] is None else bool(np.sign(d[c]["N2-N1"]["ddelta_b3lyp"]) == (-1 if c == "theta_plus" else 1))}
                                    for c in ("theta_plus", "theta_minus")}
    # quantitative-control metrics
    met = {}
    dfd = (FDIFF["theta_plus"] - FDIFF["theta_minus"]) / (2 * DTHETA)
    for i, j in PAIRS:
        key = f"{i}-{j}"
        p, m = claims["theta_plus"][key]["ddelta_b3lyp"], claims["theta_minus"][key]["ddelta_b3lyp"]
        if p is None or m is None:
            continue
        sB = (p - m) / (2 * DTHETA)
        met[key] = {"linearity_ratio": (p / -m) if abs(m) > 1e-9 else None, "linear_within_0.75_1.33": (abs(m) > 1e-9 and 0.75 <= p / -m <= 1.33),
                    "s_B_kJ_per_deg": sB, "s_B_pbe0_kJ_per_deg": None if None in (claims["theta_plus"][key]["ddelta_pbe0"], claims["theta_minus"][key]["ddelta_pbe0"])
                    else (claims["theta_plus"][key]["ddelta_pbe0"] - claims["theta_minus"][key]["ddelta_pbe0"]) / (2 * DTHETA)}
        if key == "N2-N1":
            met[key]["transfer_kJ_per_e_of_fdiff"] = sB / dfd
    out["quantitative_control"] = met
    # relaxed parent thermochemistry (separate, labelled)
    hp = proton_thermo()
    rel = {}
    for k in ("N1", "N2", "N4"):
        i = f"tzH{k[1]}"
        if res(i) is None:
            continue
        rel[k] = {"PA_el": E("tz") - E(i), "PA_el_pbe0": E("tz", "pbe0") - E(i, "pbe0"),
                  "PA298": None if HG(i, "H") is None else HG("tz", "H") + hp["H"] - HG(i, "H"),
                  "GB298": None if HG(i, "G") is None else HG("tz", "G") + hp["G"] - HG(i, "G"), "state_ok": state_ok(res(i), True)}
    out["relaxed_parent"] = rel
    mca = {}
    for k in ("N1", "N2", "N4"):
        i = f"tzMe{k[1]}"
        if res(i) is None or res("me") is None:
            continue
        mca[k] = {"MCA_el": E("tz") + E("me") - E(i), "MCA298": None if HG(i, "H") is None else HG("tz", "H") + HG("me", "H") - HG(i, "H"),
                  "state_ok": state_ok(res(i), True)}
    out["methyl_cation_affinity_reported_only"] = mca
    order = lambda dct, key: [k for k, _ in sorted(((k, v[key]) for k, v in dct.items() if v.get(key) is not None), key=lambda t: -t[1])]
    out["site_orders"] = {"protonation_PA298": order(rel, "PA298"), "protonation_PA_el": order(rel, "PA_el"), "MCA298": order(mca, "MCA298"),
                          "fukui_f_minus_parent": ["N2", "N1", "N4"], "experiment_alkylation": "N1 (Slachtova et al. 2023)"}
    resolved = any(v["class"] == "RESOLVED" for c in claims.values() for v in c.values())
    out["informative"] = resolved
    out["backup_trigger_B_T2"] = not resolved
    wjson(RUN / "STAGE_B.json", out)
    return out


def write_predictions_c():
    p = RUN / "PREDICTIONS_C.json"
    assert not p.exists()
    sb = rj(RUN / "STAGE_B.json")["quantitative_control"]
    rec = {"written_before_stage_C_QM": True, "formula": "ddelta_C_pred(i-j) = s_B(i-j) * [theta(P5) - theta(M)] (constrained pair P5s vs CF1)",
           "s_B_kJ_per_deg": {k: v["s_B_kJ_per_deg"] for k, v in sb.items()},
           "numeric_with_stage26_aug_dtheta_0.930": {k: v["s_B_kJ_per_deg"] * 0.930 for k, v in sb.items()},
           "note": "evaluation uses the realised L_geo clamp difference theta(P5) - theta(M) of the P5s/CF1 pair; the Stage-26 value gives the pre-QM number"}
    wjson(p, rec)
    import sys
    sys.path.insert(0, str(S27.parent / "stage23/scripts"))
    import os
    os.environ["STAGE23_RUN_ROOT"] = str(RUN)
    import s23_core as X
    X.ledger_add("predictions_C", 0, 0, 0, 0, "meta", sha256=X.sha256(p))
    return rec
