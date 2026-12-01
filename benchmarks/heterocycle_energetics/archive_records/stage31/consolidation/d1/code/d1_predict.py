"""D1 prediction ledger (zero QM). Uses only saved data and the frozen Stage-23 / Stage-25 functions, unchanged.

  rl_cdftrsp python -B d1_predict.py            -> ../run/PREDICTIONS_D1.json (+ per-parent harmonic files)
  rl_cdftrsp python -B d1_predict.py _parent <name>   (internal: one parent per fresh process, because s23_core binds its setup root at import)

Per coordinate k (single clamped internal coordinate, all others relaxed on the harmonic surface of the ISR-level parent):
  g_k = N^T B_k (mode-space coordinate gradient), A_k = g_k K^-1 g_k, v_k = g_k K^-1 J, kappa = J K^-1 J
  retention r_k = v_k^2 / (kappa A_k);  full-target clamp change dc*_k = Delta A_k / v_k;  Q_k = K^-1 g_k dc*_k / A_k
  harmonic strain E_k = 1/2 Q_k K Q_k = dE_ISR1 / r_k;  constraint force lambda_k = dc*_k / A_k;  property check J Q_k = Delta
This is the frozen s25_actuator.analyse mathematics evaluated for the pre-selected coordinates (the frozen screen stored only the top
coordinate's setting). The conventional relaxed-coordinate (compliance) response gives the same numbers by algebraic identity
(D1_MATCHED_METHOD_MATRIX.md section 2)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import d1_common as C  # noqa: E402


def parent_harmonic(name):
    P = C.PARENTS[name]
    os.environ["STAGE23_SETUP_ROOT"] = str(C.ROOT / P["setup_root"])
    os.environ["STAGE23_RUN_ROOT"] = str(C.RUN / "s23_scratch_zero_qm")      # s23_core never writes in this script; redirected anyway
    sys.path.insert(0, str(C.ROOT / "stage23/scripts"))
    import s23_core as X
    if P["isr_name"] not in X.C_SET:
        X.C_SET = tuple(X.C_SET) + (P["isr_name"],)
    sys.path.insert(0, str(C.ROOT / "stage25"))
    import s25_actuator as AC                                            # its own env assignment comes after s23_core is bound
    assert str(X.SETUP) == os.environ["STAGE23_SETUP_ROOT"]
    S = X.system(P["isr_name"])
    app = X.APPS[S["app"]]
    p = app["controlled"]
    K, J, N = np.asarray(S["K"]), np.asarray(S["J"][p]), np.asarray(S["N"])
    Jip = np.asarray(S["J"]["ip"]) if "ip" in S["J"] else None
    d = app["delta"]
    kappa = float(J @ (J / K))
    q1 = X.isr1_Q(S, [p], [d])
    dE1 = float(0.5 * q1 @ (K * q1))
    co = {c["label"]: c for c in AC.coordinates(S)}
    frozen = AC.analyse(P["isr_name"])                                    # reproduces the frozen screen (checked below)
    out = {"name": name, "property": p, "delta": d, "kappa": kappa, "dE_isr1_kcal": dE1 * 627.5095, "app_band": app["band"],
           "frozen_screen_top": frozen["top_single"][0], "frozen_screen_top_setting": frozen["best_single_setting"]["clamp_change_full_target"][0],
           "value0": S["value0"], "coords": []}

    def conv(kind, v):
        return float(np.degrees(v)) if kind == "Angle" else float(v * X.BOHR_TO_ANG)

    gt, go = N.T @ co[P["target_angle"]]["brow"], N.T @ co[P["other_angle"]]["brow"]
    for spec in P["coords"]:
        c = co[spec["label"]]
        g = N.T @ c["brow"]
        A = float(g @ (g / K))
        v = float(g @ (J / K))
        r = v * v / (kappa * A)
        dcs = d * A / v
        Q = (g / K) * dcs / A
        x = (N @ Q).reshape(-1, 3) * X.BOHR_TO_ANG
        x = x - x.mean(0)
        out["coords"].append({
            **spec, "kind": c["kind"], "atoms0": c["atoms"], "retention": r,
            "dc_star": conv(c["kind"], dcs), "dc_star_internal": dcs, "unit": "deg" if c["kind"] == "Angle" else "A",
            "harmonic_strain_kcal": 0.5 * float(Q @ (K * Q)) * 627.5095, "strain_check_dE1_over_r_kcal": dE1 * 627.5095 / r,
            "constraint_force_Eh_per_internal_unit": dcs / A, "property_change_check": float(J @ Q),
            "pred_d_ip_eV": float(Jip @ Q) if Jip is not None else None,
            "pred_cart_rms_A": X.structure(S, Q)["rms_displacement_A"], "pred_cart_max_atom_A": X.structure(S, Q)["max_atom_displacement_A"],
            "pred_cart_rms_A_unaligned_diag": float(np.sqrt(np.mean(np.sum(x ** 2, axis=1)))),
            "pred_d_target_angle_deg": float(np.degrees(gt @ Q)), "pred_d_other_angle_deg": float(np.degrees(go @ Q)),
            "Lambda_deg": float(np.degrees(gt @ Q - go @ Q))})
    # Independent numerical route for the algebraic identity ISR actuator = relaxed-coordinate compliance (D1 matched-method matrix):
    # Cartesian Hessian pseudo-inverse (6 rigid-body eigenvalues dropped), Cartesian Wilson-B row and Cartesian property gradient.
    z = np.load(C.ROOT / P["setup_root"] / P["isr_name"] / "system.npz")
    H = np.asarray(z["hessian"])
    gc = np.asarray(z["gcart_" + p])
    w, V = np.linalg.eigh(0.5 * (H + H.T))
    keep = np.argsort(np.abs(w))[6:]
    Hp = (V[:, keep] / w[keep]) @ V[:, keep].T
    for row in out["coords"]:
        b = co[row["label"]]["brow"]
        bHb, gHb = float(b @ Hp @ b), float(gc @ Hp @ b)
        dc_comp = d * bHb / gHb
        E_comp = 0.5 * dc_comp ** 2 / bHb * 627.5095
        r_comp = gHb ** 2 / (bHb * float(gc @ Hp @ gc))
        row["identity_check"] = {"dc_star_compliance_internal": dc_comp, "rel_diff_dc": abs(dc_comp - row["dc_star_internal"]) / abs(row["dc_star_internal"]),
                                 "strain_compliance_kcal": E_comp, "rel_diff_strain": abs(E_comp - row["harmonic_strain_kcal"]) / row["harmonic_strain_kcal"],
                                 "retention_compliance": r_comp, "abs_diff_retention": abs(r_comp - row["retention"])}
    return out


def power_scan(name):
    """Diagnostic only (not a D1 endpoint): Lambda_k / Lambda_top for every screened coordinate with retention >= 0.15, to show how far the
    descriptor-mediation and local-angle predictions can be separated by ANY single coordinate of this parent."""
    P = C.PARENTS[name]
    saved = P["coords"]
    import s25_actuator as AC  # noqa: F401  (already imported by parent_harmonic in this process)
    import s23_core as X
    S = X.system(P["isr_name"])
    co = [c for c in AC.coordinates(S)]
    K, J, N = np.asarray(S["K"]), np.asarray(S["J"]["fminus"]), np.asarray(S["N"])
    kappa = float(J @ (J / K))
    lab = {c["label"]: c for c in co}
    gt, go = N.T @ lab[P["target_angle"]]["brow"], N.T @ lab[P["other_angle"]]["brow"]
    top = next(c for c in saved if c["role"].startswith("ISR_TOP"))["label"]
    rows = []
    for c in co:
        g = N.T @ c["brow"]
        A = float(g @ (g / K))
        if A < 1e-14:
            continue
        v = float(g @ (J / K))
        r = v * v / (kappa * A)
        if r < 0.15:
            continue
        Q = (g / K) * (0.010 * A / v) / A
        rows.append({"label": c["label"], "retention": r, "Lambda_deg": float(np.degrees(gt @ Q - go @ Q)), "strain_kcal": 0.5 * float(Q @ (K * Q)) * 627.5095})
    lt = next(x["Lambda_deg"] for x in rows if x["label"] == top)
    for x in rows:
        x["Lambda_ratio"] = x["Lambda_deg"] / lt
    rows.sort(key=lambda x: -x["retention"])
    return {"name": name, "top": top, "rows": rows}


def lgeo_c0(name, atoms, kind):
    sys.path.insert(0, str(C.S31))
    from isr31.io import actuator_value, read_xyz
    _, x = read_xyz(C.ROOT / C.PARENTS[name]["lgeo_neutral"])
    return float(actuator_value(np.asarray(x), atoms, kind))


def isr_c0(name, atoms, kind):
    sys.path.insert(0, str(C.S31))
    from isr31.io import actuator_value, read_xyz
    _, x = read_xyz(C.ROOT / C.PARENTS[name]["setup_root"] / C.PARENTS[name]["isr_name"] / "R0.xyz")
    return float(actuator_value(np.asarray(x), atoms, kind))


def top_ladder(name):
    """Measured top-coordinate cation ladder (existing records; used for calibration only, never as D1 validation)."""
    P = C.PARENTS[name]
    out = {}
    for lvl in ("L_E", "L_M"):
        ds = {}
        for g, (t, o) in P["top_ladder_units"].items():
            rt, ro = C.rj(C.ROOT / t / "result.json"), C.rj(C.ROOT / o / "result.json")
            ds[g] = (rt[lvl]["E_Eh"] - ro[lvl]["E_Eh"]) * C.HARTREE_KJ
        out[lvl] = {"delta_s": ds, "ddelta_plus": ds["plus"] - ds["zero"], "ddelta_minus": ds["minus"] - ds["zero"]}
    return out


def models(h, ladder):
    """Functional-response predictions at the matched descriptor target (no fitting to D1 data).
    H_DESC (descriptor mediation, the ISR proxy): every coordinate's ddelta+- equals the top coordinate's measured value.
    H_LPA (local protonation-angle mechanism): ddelta scales with Lambda = d(target-N angle) - d(other-N angle) of the harmonic clamped
           response, calibrated on the same top-coordinate ladder: ddelta+_k = ddelta+_top * Lambda_k / Lambda_top (and the - branch alike)."""
    top = next(c for c in h["coords"] if c["role"].startswith("ISR_TOP"))
    out = {}
    for lvl in ("L_E", "L_M"):
        dp, dm = ladder[lvl]["ddelta_plus"], ladder[lvl]["ddelta_minus"]
        rows = []
        for c in h["coords"]:
            s = c["Lambda_deg"] / top["Lambda_deg"]
            D = {"plus": dp, "minus": dm}
            M = {"plus": dp * s, "minus": dm * s}
            rows.append({"label": c["label"], "role": c["role"], "calibration_point": c is top,
                         "H_DESC": D, "H_LPA": M, "Lambda_ratio": s,
                         "band_DESC_plus": C.band(D["plus"]), "band_LPA_plus": C.band(M["plus"]),
                         "discriminating_plus": abs(D["plus"] - M["plus"]) > C.band(D["plus"]) + C.band(M["plus"]),
                         "efficiency_DESC_kJ_per_kcal": abs(D["plus"]) / c["harmonic_strain_kcal"],
                         "efficiency_LPA_kJ_per_kcal": abs(M["plus"]) / c["harmonic_strain_kcal"]})
        out[lvl] = rows
    return out


def main():
    if (C.D1 / "freeze" / "FREEZE_SHA256_D1.json").exists():
        sys.exit("REFUSED: D1 is frozen; PREDICTIONS_D1.json may not be regenerated")
    res = {"written": __import__("datetime").datetime.now().isoformat(timespec="seconds"), "status": "PRE-QM PREDICTIONS (zero QM)", "parents": {}}
    for name in C.PARENTS:
        f = C.RUN / f"harmonic_{name}.json"
        p = subprocess.run([C.PY_QM, "-B", __file__, "_parent", name], capture_output=True, text=True)
        if p.returncode:
            sys.exit(p.stderr[-3000:])
        h = C.rj(f)
        lad = top_ladder(name)
        for c in h["coords"]:
            atoms, kind = C.label_atoms(c["label"])
            assert atoms == c["atoms0"] or sorted(atoms) == sorted(c["atoms0"]), (c["label"], atoms, c["atoms0"])
            c["atoms"], c["clamp_kind"] = atoms, kind
            c["c0_isr"] = isr_c0(name, atoms, kind)
            c["c0_lgeo"] = lgeo_c0(name, atoms, kind)
            c["clamp_isr"] = {"plus": c["c0_isr"] + c["dc_star"], "minus": c["c0_isr"] - c["dc_star"]}
            c["clamp_lgeo"] = {"minus": c["c0_lgeo"] - c["dc_star"], "zero": c["c0_lgeo"], "plus": c["c0_lgeo"] + c["dc_star"]}
        res["parents"][name] = {"harmonic": h, "top_ladder_measured": lad, "functional_models": models(h, lad)}
    # Frozen discriminating set for E3 (descriptor attainment ratio taken as 1.0 for this pre-data classification):
    # separable if the two predictions' 8 % bands do not overlap: |LPA - 1| > 0.08 (|LPA| + 1)
    res["discriminating_frozen"] = {name: [c["label"] for c in P["harmonic"]["coords"] if c["new_qm"]
                                           and abs(c["Lambda_deg"] / next(t for t in P["harmonic"]["coords"] if t["role"].startswith("ISR_TOP"))["Lambda_deg"] - 1)
                                           > 0.08 * (abs(c["Lambda_deg"] / next(t for t in P["harmonic"]["coords"] if t["role"].startswith("ISR_TOP"))["Lambda_deg"]) + 1)]
                                    for name, P in res["parents"].items()}
    C.wj(C.RUN / "PREDICTIONS_D1.json", res)
    for name, P in res["parents"].items():
        h = P["harmonic"]
        print(f"== {name}: property {h['property']} delta {h['delta']} dE_ISR1 {h['dE_isr1_kcal']:.4f} kcal/mol; frozen top {h['frozen_screen_top']['label']} "
              f"r {h['frozen_screen_top']['retention']:.4f}")
        for c in h["coords"]:
            print(f"  {c['role']:18s} {c['label']:22s} r {c['retention']:.4f} dc* {c['dc_star']:+.5f} {c['unit']} E {c['harmonic_strain_kcal']:.4f} kcal "
                  f"dIP {c['pred_d_ip_eV']:+.4f} rms {c['pred_cart_rms_A']:.4f} dtgt {c['pred_d_target_angle_deg']:+.3f} doth {c['pred_d_other_angle_deg']:+.3f} "
                  f"Lam {c['Lambda_deg']:+.3f} c0_lgeo {c['c0_lgeo']:.4f} c0_isr {c['c0_isr']:.4f}")
        lad = P["top_ladder_measured"]
        print("  top ladder L_E", {k: round(v, 3) for k, v in lad["L_E"].items() if k != "delta_s"}, "L_M", {k: round(v, 3) for k, v in lad["L_M"].items() if k != "delta_s"})
        for row in P["functional_models"]["L_E"]:
            print(f"   {row['label']:22s} DESC {row['H_DESC']['plus']:+.2f} LPA {row['H_LPA']['plus']:+.2f} (ratio {row['Lambda_ratio']:+.3f}) "
                  f"disc {row['discriminating_plus']} eff D {row['efficiency_DESC_kJ_per_kcal']:.1f} L {row['efficiency_LPA_kJ_per_kcal']:.1f}")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "_parent":
        C.wj(C.RUN / f"harmonic_{sys.argv[2]}.json", parent_harmonic(sys.argv[2]))
        C.wj(C.RUN / f"power_scan_{sys.argv[2]}.json", power_scan(sys.argv[2]))
    else:
        main()
