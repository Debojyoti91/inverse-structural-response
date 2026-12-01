"""Stage 30 P4 (L21/L23 only) — zero-QM preparation, run before any P4 QM (P4_AMENDMENT_1.md).
rl_cdftrsp python, -B. Reads P0/G0/P2/Stage-28 records read-only; writes only under stage30/p4/build.
  1. conformer starts:  L21 s1 = P0 start 1; L21 s2 = s1 with the tBu group rotated +60 deg about C3-Cq
                        L23 s1 = P0 start 1 (ring-methyl phase = Stage-28 M lowest phase); L23 s2 = s1 with tBu +60 deg
  2. prediction record: additive (component-sum) hypothesis, numbers recomputed from the frozen component records
  3. measured-rate cost estimate for every P4 unit and block (fit to the completed Stage-30 G0+P2 unit records)"""
import glob, json, os, sys
from pathlib import Path

import numpy as np

P4 = Path(__file__).resolve().parents[1]
ROOT = P4.parents[1]
sys.path.insert(0, str(ROOT / "stage30/g0/code"))
import g0 as G   # noqa: E402  (frozen G0 module; functions only)

OUT = P4 / "build"
LIB = ROOT / "stage30/p0/library"
TH0, DTHETA, S_B, TAU = G.THETA0, 2.56143, -5.3034, -6.66
C3, CQ = 2, 6                                                    # core C3 and the tBu quaternary carbon (P0 atom map, L21 and L23)


def dihedral(x, a, b, c, d):
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def tbu_atoms(c):
    bonds = json.loads((LIB / "BUILD_REPORT.json").read_text())["records"][c]["bonds"]
    nb = {}
    for i, j in bonds:
        nb.setdefault(i, set()).add(j)
        nb.setdefault(j, set()).add(i)
    me = sorted(nb[CQ] - {C3})
    return sorted(set(me) | {h for m in me for h in nb[m] if h != CQ})


def rotate_tbu(c, x, deg):
    a = (x[CQ] - x[C3]) / np.linalg.norm(x[CQ] - x[C3])
    t = np.radians(deg)
    y = x.copy()
    for i in tbu_atoms(c):
        v = x[i] - x[CQ]
        y[i] = x[CQ] + v * np.cos(t) + np.cross(a, v) * np.sin(t) + a * (a @ v) * (1 - np.cos(t))
    return y


def tbu_label(x):
    """Rotamer family by the methyl closest to the ring plane: syn-N2 if |N2-C3-Cq-Cme| < 90, else syn-N4."""
    d = [dihedral(x, 1, C3, CQ, m) for m in (7, 8, 9)]
    k = int(np.argmin([min(abs(v), 180 - abs(v)) for v in d]))
    return ("syn-N2" if abs(d[k]) < 90 else "syn-N4"), d


def starts():
    rec = {}
    for c in ("L21", "L23"):
        sym, x1 = G.read_xyz(LIB / c / "neutral_start1.xyz")
        x2 = rotate_tbu(c, x1, 60.0)
        for k, x in ((1, x1), (2, x2)):
            lab, d = tbu_label(x)
            G.write_xyz(OUT / f"{c}_neutral_s{k}.xyz", sym, x, f"Stage-30 P4 {c} neutral start {k} ({lab} tBu rotamer; s2 = s1 with tBu +60 deg)")
            rec[f"{c}_s{k}"] = {"tBu_rotamer": lab, "N2-C3-Cq-Cme_deg": d, "theta_start_deg": G.angle(x, 0, 1, 2), "graph_equals_s1": G.graph(sym, x) == G.graph(sym, x1)}
        if c == "L23":
            rec["L23_ring_methyl_dihedrals_s1"] = {"N4-C5-C-H": [dihedral(x1, 3, 4, 10, h) for h in (21, 22, 23)],
                                                   "N1-C6-C-H": [dihedral(x1, 0, 5, 11, h) for h in (24, 25, 26)]}
        if c == "L21":
            _, xp2 = G.read_xyz(LIB / c / "neutral_start2.xyz")
            rec["L21_P0_start2_not_used"] = {"tBu": tbu_label(xp2)[1], "note": "P0 start 2 = tBu reflected through the ring plane with the same envelope = "
                                             "reflection of start 1 with the envelope flipped; it does not sample the second tBu rotamer"}
    return rec


def components():
    l02 = G.rj(ROOT / "stage30/p2/run/P2_RESULTS.json")["candidates"]["L02"]
    th = lambda p: G.rj(ROOT / p)["theta_N1N2C3_deg"]
    comp = {"L02": {"dtheta_par": l02["dtheta_par"], "N_par": l02["N_par"], "source": "stage30/p2/run/P2_RESULTS.json"},
            "P5": {"dtheta_par": th("stage28/phaseA/run/sp/P5/result.json") - TH0, "N_par": -1.5722, "source": "Stage 28 (P5, P5H1, P5H2; N_par as frozen in p2_replay DEV)"},
            "M": {"dtheta_par": th("stage28/phaseA/run/sp/M/result.json") - TH0, "N_par": 1.3974, "source": "Stage 28 (M, MH1, MH2)"}}
    for v in comp.values():
        v["A_pred"] = S_B * v["dtheta_par"]
        v["rest_est"] = v["N_par"] - v["A_pred"]
    return comp


def prediction(comp):
    def add(a, b):
        dth, N = comp[a]["dtheta_par"] + comp[b]["dtheta_par"], comp[a]["N_par"] + comp[b]["N_par"]
        A = S_B * dth
        return {"dtheta_par": dth, "theta": TH0 + dth, "rho_par": dth / DTHETA, "N_par": N, "A_pred": A, "rest": N - A, "gamma_pred": A / N}
    p21, p23 = add("L02", "P5"), add("L02", "M")
    return {"L21_additive": p21, "L23_additive": p23,
            "matched_L21_minus_L23": {"dtheta": p21["dtheta_par"] - p23["dtheta_par"], "N": p21["N_par"] - p23["N_par"],
                                      "equals_P5_minus_M": {"dtheta": comp["P5"]["dtheta_par"] - comp["M"]["dtheta_par"], "N": comp["P5"]["N_par"] - comp["M"]["N_par"]}},
            "sensitivity": {"dtheta_needed_for_rho_0.5": 0.5 * DTHETA,
                            "max_geometric_nonadditivity_deficit_keeping_rho_0.5": p21["dtheta_par"] - 0.5 * DTHETA,
                            "rest_window_for_flag_at_additive_geometry": [p21["A_pred"], TAU - p21["A_pred"]]}}


# ---------------------------------------------------------------------- measured-rate cost estimate (zero QM)
def nbf(sym, aug=False):
    t = {"H": (5, 9), "C": (14, 23), "N": (14, 23), "O": (14, 23), "F": (14, 23), "Si": (18, 27), "S": (18, 27), "Cl": (18, 27)}
    return sum(t[s][1 if aug else 0] for s in sym)


def measured_rows():
    rows = []
    for f in sorted(glob.glob(str(ROOT / "stage30/g0/run/units/*/result.json")) + glob.glob(str(ROOT / "stage30/p2/run/units/T*/result.json"))):
        d = G.rj(f)
        if d.get("status") != "DONE" or "imino" in d["uid"] or d["uid"].startswith("D0"):
            continue
        sym, _ = G.read_xyz(Path(f).parent / "opt.xyz")
        t = d["timing_s"]
        rows.append({"uid": d["uid"], "charge": d.get("charge", 0), "nbf": nbf(sym), "steps": d["opt_steps"], "s_step": t["opt"] / d["opt_steps"],
                     "stab": t["stab"], "sp": t["sp_b3lyp"]})
    hs = []
    for f in sorted(glob.glob(str(ROOT / "stage30/p2/run/units/HS_*/result.json"))):
        d = G.rj(f)
        if d.get("status") == "DONE" and d["cpu_s"] / d["wall_s"] > 3.0:          # exclude the two units inflated by the 17:26-18:21 sleep
            sym, _ = G.read_xyz(ROOT / d["species_dir"] / "opt.xyz")
            hs.append({"uid": d["uid"], "nbf": nbf(sym), "wall": d["wall_s"]})
    return rows, hs


def powfit(n, t):
    b, a = np.polyfit(np.log(np.asarray(n, float) / 200.0), np.log(np.asarray(t, float)), 1)
    return float(np.exp(a)), float(b)


def cost_model():
    rows, hs = measured_rows()
    m = {}
    for q in (0, 1):
        r = [x for x in rows if x["charge"] == q]
        m[q] = {k: powfit([x["nbf"] for x in r], [x[k] for x in r]) for k in ("s_step", "stab", "sp")}
        big = sorted(x["steps"] for x in r if x["nbf"] >= 190)
        m[q]["steps_big"] = big
    m["hess"] = powfit([x["nbf"] for x in hs], [x["wall"] for x in hs])
    m["n_rows"], m["n_hess"] = len(rows), len(hs)
    return m


def unit_cost(m, sym_n, charge, kind, steps):
    """allocated core-h (4 threads) of one unit. kind: opt (opt+stab+B3LYP SP) | opt_pbe0 (+PBE0 SP) | hess | sp."""
    q = 1 if charge else 0
    n = sym_n + (5 if charge else 0)
    f = lambda k: m[q][k][0] * (n / 200.0) ** m[q][k][1]
    if kind == "hess":
        w = m["hess"][0] * (n / 200.0) ** m["hess"][1]
    elif kind == "sp":
        w = f("sp")
    else:
        w = steps * f("s_step") + f("stab") + f("sp") * (2 if kind == "opt_pbe0" else 1)
    return w * 4 / 3600


def estimate():
    m = cost_model()
    n21 = nbf(G.read_xyz(LIB / "L21/neutral_start1.xyz")[0])
    n23 = nbf(G.read_xyz(LIB / "L23/neutral_start1.xyz")[0])
    S = {"relaxed": (13, 17), "clamped": (14, 18)}                     # central / high steps (Stage-30 large species median 12.5, p90 ~17; clamps +1)
    U = []
    def add(uid, block, n, q, kind, st="relaxed"):
        U.append({"uid": uid, "block": block, "central": unit_cost(m, n, q, kind, S[st][0]), "high": unit_cost(m, n, q, kind, S[st][1]) * (1.15 if kind == "hess" else 1.0)})
    for c, n in (("L21", n21), ("L23", n23)):
        for k in (1, 2):
            add(f"T1_{c}_s{k}", "E", n, 0, "opt")
    for c, n in (("L21", n21), ("L23", n23)):
        for s in ("N1", "N2"):
            add(f"T2_{c}_{s}_s1", "E", n, 1, "opt")
    add("HS_L21_neutral", "E", n21, 0, "hess")
    for s in ("N2", "N1"):
        add(f"HS_L21_{s}", "E", n21, 1, "hess")
    for s in ("N1", "N2"):
        add(f"CS_L21_{s}", "C", n21, 1, "opt_pbe0", "clamped")
    add("CF_L21_neutral", "C", n21, 0, "opt", "clamped")
    for s in ("N1", "N2"):
        add(f"CF_L21_{s}", "C", n21, 1, "opt_pbe0", "clamped")
    for s in ("N1", "N2"):
        add(f"PB_L21_{s}", "P", n21, 1, "sp")
    add("RP_L21_N2", "R", n21, 1, "opt")
    add("HS_L23_neutral", "H23", n23, 0, "hess")
    for s in ("N2", "N1"):
        add(f"HS_L23_{s}", "H23", n23, 1, "hess")
    blocks = {}
    for u in U:
        b = blocks.setdefault(u["block"], {"central": 0.0, "high": 0.0, "units": []})
        b["central"] += u["central"]; b["high"] += u["high"]; b["units"].append(u["uid"])
    cum, tot = {}, {"central": 0.0, "high": 0.0}
    for b in ("E", "C", "P", "R", "H23"):
        tot = {k: tot[k] + blocks[b][k] for k in tot}
        cum[b] = dict(tot)
    conditional = {"T2_L21_N2_s2 / T2_L23_N2_s2 (only if the kept neutral is the syn-N2 rotamer)": unit_cost(m, n21, 1, "opt", 13)}
    return {"model": m, "nbf_svp": {"L21": n21, "L23": n23}, "steps_assumed": S, "units": U, "blocks": blocks, "cumulative_in_priority_order": cum,
            "conditional_units": conditional, "ceiling": 15.0, "stop": 14.5,
            "gate": {"essential_central": blocks["E"]["central"], "essential_high": blocks["E"]["high"],
                     "essential_fits_stop_central": blocks["E"]["central"] <= 14.5,
                     "full_E1_set_central (E+C+P+R)": cum["R"]["central"], "full_E1_set_high": cum["R"]["high"],
                     "full_fits_stop_central": cum["R"]["central"] <= 14.5}}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    comp = components()
    G.wj(OUT / "STARTS.json", starts())
    G.wj(OUT / "PREDICTION.json", {"status": "ADDITIVE HYPOTHESIS (component sum), recorded before any P4 QM; NOT an ISR-certified prediction",
                                    "components": comp, "prediction": prediction(comp)})
    est = estimate()
    G.wj(OUT / "COST_ESTIMATE.json", est)
    print(json.dumps({"prediction": prediction(comp)["L21_additive"], "gate": est["gate"],
                      "blocks": {k: (round(v["central"], 2), round(v["high"], 2)) for k, v in est["blocks"].items()},
                      "cum": {k: (round(v["central"], 2), round(v["high"], 2)) for k, v in est["cumulative_in_priority_order"].items()}}, indent=1))


if __name__ == "__main__":
    main()
