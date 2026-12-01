"""Case 3 (zero QM): methylaminyl omega +/-0.05 eV. ISR-1/ISR-2 reconstruction, independent root enumeration,
tuning-mode symmetry, torsional mechanism, QM closures recomputed from stored frontier energies, nonlinear constrained-QM
benchmark geometry, exclusion evidence. Stage-13 own-cohort guard outcome. Reads archived Stage-10/11/12/13 files only.
Writes results/case3.json, CASE3_NUMERICAL_DATA.csv, source_data/fig3_*.csv.
"""
import glob
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

S10 = "stage10/screening/methylaminyl"
S11 = "stage11/methylaminyl"
S12 = "stage12"
SYMS = ["C", "N", "H", "H", "H", "H"]
METHYL_H, NH = (2, 3, 4), 5


def omega_from_frontier(h_ev, l_ev):
    mu, eta = (h_ev + l_ev) / 2, l_ev - h_ev
    return mu * mu / (2 * eta)


def methyl_torsion(R):
    return np.array([C.dihedral_deg(R, h, 0, 1, NH) for h in METHYL_H])


def wrap(a):
    return (a + 180.0) % 360.0 - 180.0


def mirror(R0):
    """Approximate Cs plane through C, N, H(N) and the in-plane methyl H; atom permutation by nearest same-element image."""
    P = R0[[0, 1, 4, 5]]
    c = P.mean(0)
    n = np.linalg.svd(P - c)[2][-1]
    Rr = R0 - 2 * np.outer((R0 - c) @ n, n)
    perm = []
    for i, s in enumerate(SYMS):
        cand = [j for j, t in enumerate(SYMS) if t == s]
        perm.append(min(cand, key=lambda j: np.linalg.norm(Rr[i] - R0[j])))
    err = max(np.linalg.norm(Rr[i] - R0[perm[i]]) for i in range(len(SYMS)))
    return n, c, perm, err


def parity_of(xvec, M, n, perm):
    x = xvec.reshape(-1, 3)
    xr = x - 2 * np.outer(x @ n, n)
    y = np.zeros_like(x)
    for i, j in enumerate(perm):
        y[j] = xr[i]
    m = M.reshape(-1, 3)
    return float((m * x * y).sum() / (m * x * x).sum())


def F_spectral(lam, c, Lam, delta_h):
    den = 1 - lam * Lam
    return np.sum(c * c * lam / den) + 0.5 * np.sum(Lam * (c * lam / den) ** 2) - delta_h


def enumerate_roots(c, Lam, delta_h):
    poles = np.sort(1 / Lam[np.abs(Lam) > 1e-14])
    edges = [-np.inf] + list(poles) + [np.inf]
    roots = []
    for a, b in zip(edges[:-1], edges[1:]):
        if np.isinf(a):
            xs = b - np.logspace(-12, 7, 40001)
        elif np.isinf(b):
            xs = a + np.logspace(-12, 7, 40001)
        else:
            u = np.linspace(0, 1, 40001)[1:-1]
            t = 0.5 * (1 - np.cos(np.pi * u))
            xs = a + (b - a) * t
        xs = np.sort(xs)
        fs = np.array([F_spectral(x, c, Lam, delta_h) for x in xs])
        for i in np.where(np.sign(fs[:-1]) * np.sign(fs[1:]) < 0)[0]:
            roots.append(brentq(F_spectral, xs[i], xs[i + 1], args=(c, Lam, delta_h), xtol=1e-14, rtol=1e-14, maxiter=500))
    return np.array(sorted(roots)), poles


def root_record(lam, Kd, b, W, V, c, Lam, delta_h, q1):
    q = V @ (lam * c / (1 - lam * Lam))
    grad_c = b + W @ q
    basis = np.linalg.svd(grad_c[None, :])[2][1:].T
    morse = int(np.sum(np.linalg.eigvalsh(basis.T @ (np.diag(Kd) - lam * W) @ basis) < 0))
    return {"lambda": float(lam), "harm_E_Eh": float(0.5 * q @ (Kd * q)), "pole_margin": float(np.min(np.abs(1 - lam * Lam))),
            "q2_over_q1": float(np.linalg.norm(q) / np.linalg.norm(q1)), "torsion_Q1": float(q[0]),
            "first_order_eV": float(b @ q * C.EV), "second_order_eV": float(0.5 * q @ W @ q * C.EV),
            "constraint_residual_eV": float((b @ q + 0.5 * q @ W @ q - delta_h) * C.EV), "morse_index": morse,
            "character": "LOCAL_MINIMUM" if morse == 0 else f"SADDLE_INDEX_{morse}", "Q": q.tolist()}


def main():
    Kd = C.npload(f"{S10}/stage1/K_modes.npy")
    b = C.npload(f"{S10}/stage1/b_omega_modes.npy")
    N = C.npload(f"{S10}/stage1/normal_modes.npy")
    W = C.npload(f"{S11}/W_omega_modes.npy")
    W3 = C.npload(f"{S11}/W_omega_modes_0.003.npy")
    W6 = C.npload(f"{S11}/W_omega_modes_0.006.npy")
    freqs = np.array([float(r["frequency_cm-1"]) for r in C.csv_rows(f"{S10}/stage1/frequencies_cm-1.csv")])
    R0 = np.array([[float(x) for x in ln.split()[1:]] for ln in C.text(f"{S10}/stage0/R0.xyz").splitlines()[2:8]])
    masses = np.array([12.0, 14.0, 1.0, 1.0, 1.0, 1.0])     # project convention: PySCF atom_mass_list() integer nominal masses (N^T M N = I to 1e-15)
    M = np.repeat(masses, 3)
    kappa = float(np.sum(b * b / Kd))
    out = {"n_modes": int(len(Kd)), "kappa_Eh": kappa, "W_is_W003": bool(np.allclose(W, W3)),
           "W_two_scale_frobenius_rel": float(np.linalg.norm(W6 - W3) / np.linalg.norm(W3)),
           "normal_mode_mass_orthonormality_max_dev": float(np.abs(N.T @ (M[:, None] * N) - np.eye(len(Kd))).max()),
           "note_masses": "integer nominal masses (PySCF atom_mass_list default), the convention of the archived normal modes"}
    Lam, V = C.generalized_spectrum(Kd, W)
    cres = V.T @ b
    Lam6, _ = C.generalized_spectrum(Kd, W6)
    n_pl, c_pl, perm, merr = mirror(R0)
    mode_par = np.array([parity_of(N[:, k], M, n_pl, perm) for k in range(len(Kd))])
    tuning = []
    for i in range(len(Lam)):
        w = V[:, i] ** 2 * Kd
        tuning.append({"i": i + 1, "Lambda": float(Lam[i]), "pole_lambda": float(1 / Lam[i]), "kappa_share": float(cres[i] ** 2 / kappa),
                       "parity": parity_of(N @ V[:, i], M, n_pl, perm), "torsion_weight": float(w[0]),
                       "composition": [(int(k + 1), float(freqs[k]), float(w[k])) for k in np.argsort(-w)[:4]]})
    out.update({"Lambda": Lam.tolist(), "Lambda_W006": Lam6.tolist(), "nearest_pole_plus": float(1 / Lam.max()), "nearest_pole_minus": float(1 / Lam.min()),
                "nearest_poles_W006": [float(1 / Lam6.max()), float(1 / Lam6.min())], "mirror_max_error_A": float(merr), "mirror_perm": perm,
                "mode_parity": mode_par.tolist(), "tuning_modes": tuning,
                "kappa_share_by_mode": dict(zip([f"{f:.0f}" for f in freqs], (b * b / Kd / kappa).tolist())),
                "W_over_K_diag": (np.diag(W) / Kd).tolist(), "freqs": freqs.tolist()})
    # torsion coordinate per unit Q of each mode (mean H-C-N-H dihedral)
    t0 = methyl_torsion(R0)
    dtors = []
    for k in range(len(Kd)):
        e = 1e-4
        dp = methyl_torsion(R0 + e * N[:, k].reshape(-1, 3) * C.BOHR)
        dm = methyl_torsion(R0 - e * N[:, k].reshape(-1, 3) * C.BOHR)
        dtors.append(float(np.mean(wrap(dp - dm)) / (2 * e)))
    out["mean_torsion_deg_per_unitQ"] = dtors

    sm = {"m005": -0.05, "p005": +0.05}
    roots12 = C.jload(f"{S12}/model/stationary_roots.json")
    glob12 = C.jload(f"{S12}/model/global_optimization.json")
    bench = C.jload(f"{S12}/nonlinear_benchmark.json")
    ev_summary = C.jload(f"{S11}/event_recheck/summary.json")
    fp_files = sorted(glob.glob(str(C.ROOT / f"{S12}/benchmark_path_qm/qm_*.fingerprint.json")))
    fps = [C.jload(C.rel(f)) for f in fp_files]
    fp0 = C.jload(f"{S11}/target_qm/qm_00000.fingerprint.json")
    om0 = omega_from_frontier(fp0["alpha_HOMO_eV"], fp0["alpha_LUMO_eV"])
    E0 = fp0["energy_total_hartree"]
    out["omega_R0_recomputed_eV"] = om0
    out["omega_R0_record_eV"] = fp0["omega_pub_eV"]
    out["R0_fingerprint_vs_xyz_max_A"] = float(np.abs(np.array(fp0["coords_angstrom"]) - R0).max())
    for tag, tgt in sm.items():
        dh = tgt / C.EV
        q1 = tgt / C.EV / kappa * b / Kd
        lq = C.jload(f"{S11}/targets/linear_{tag}.json")
        qq = C.jload(f"{S11}/targets/quadratic_{tag}.json")
        Q2 = np.array(qq["Q_modes"])
        lam = qq["lambda"]
        roots, poles = enumerate_roots(cres, Lam, dh)
        recs = [root_record(r, Kd, b, W, V, cres, Lam, dh, q1) for r in roots]
        r12 = sorted(roots12[tag], key=lambda r: r["lambda"])
        lam12 = np.array([r["lambda"] for r in r12])
        match = [float(np.min(np.abs(lam12 - r))) for r in roots]
        sel = int(np.argmin([abs(r - lam) for r in roots]))
        lowest = int(np.argmin([r["harm_E_Eh"] for r in recs]))
        rec = {"target_eV": tgt, "n_real_roots_recomputed": len(roots), "n_real_roots_stage12": len(r12),
               "max_lambda_mismatch_vs_stage12": float(max(match)) if match else None, "roots": [{k: v for k, v in r.items() if k != "Q"} for r in recs],
               "selected_root_index": sel, "lowest_energy_root_index": lowest, "selected_is_lowest": sel == lowest,
               "global_search_record": {k: glob12[tag][k] for k in ("n_starts", "n_converged", "converged_solution_counts_by_root", "converged_unmatched_to_any_root",
                                                                  "lowest_feasible_relative_to_lowest_root")},
               "linear_multiplier": float(tgt / C.EV / kappa), "selected_lambda": lam}
        # ISR-1 / ISR-2 reconstruction and stored endpoints
        x1 = R0 + (N @ q1).reshape(-1, 3) * C.BOHR
        x2 = R0 + (N @ Q2).reshape(-1, 3) * C.BOHR
        f1 = C.jload(f"{S11}/target_qm/{lq['validation_evaluation_id']}.fingerprint.json")
        f2 = C.jload(f"{S11}/target_qm/{qq['validation_evaluation_id']}.fingerprint.json")
        rec["isr1"] = {"Q_rebuilt_vs_stored_max": float(np.abs(q1 - np.array(lq["Q_modes"])).max()) if "Q_modes" in lq else None,
                       "geometry_vs_fingerprint_max_A": float(np.abs(np.array(f1["coords_angstrom"]) - x1).max()),
                       "model_delta_omega_eV": float(b @ q1 * C.EV), "harm_E_Eh": float(0.5 * q1 @ (Kd * q1)),
                       "omega_end_recomputed_eV": omega_from_frontier(f1["alpha_HOMO_eV"], f1["alpha_LUMO_eV"]), "omega_end_record_eV": f1["omega_pub_eV"],
                       "qm_dE_Eh": f1["energy_total_hartree"] - E0, "qm_dE_record_Eh": lq["QM_DeltaE_Eh"], "closure_record_eV": lq["closure_error_eV"],
                       "event": lq["electronic_event_status"], "torsion_mean_deg": float(np.mean(wrap(methyl_torsion(x1) - t0)))}
        rec["isr1"]["closure_recomputed_eV"] = rec["isr1"]["omega_end_recomputed_eV"] - om0 - tgt
        rec["isr1"]["qm_over_harm"] = rec["isr1"]["qm_dE_Eh"] / rec["isr1"]["harm_E_Eh"]
        rec["isr2"] = {"Q_vs_root_enumeration_max": float(np.abs(Q2 - np.array(recs[sel]["Q"])).max()),
                       "KKT_residual": float(np.linalg.norm((np.diag(Kd) - lam * W) @ Q2 - lam * b)),
                       "model_delta_omega_eV": float((b @ Q2 + 0.5 * Q2 @ W @ Q2) * C.EV), "first_order_eV": float(b @ Q2 * C.EV),
                       "second_order_eV": float(0.5 * Q2 @ W @ Q2 * C.EV), "harm_E_Eh": float(0.5 * Q2 @ (Kd * Q2)),
                       "pole_margin": float(np.min(np.abs(1 - lam * Lam))), "condition_number": float(np.linalg.cond(np.diag(Kd) - lam * W)),
                       "q2_over_q1": float(np.linalg.norm(Q2) / np.linalg.norm(q1)), "torsion_Q1": float(Q2[0]),
                       "torsion_energy_share": float(0.5 * Kd[0] * Q2[0] ** 2 / (0.5 * Q2 @ (Kd * Q2))),
                       "geometry_vs_fingerprint_max_A": float(np.abs(np.array(f2["coords_angstrom"]) - x2).max()),
                       "omega_end_recomputed_eV": omega_from_frontier(f2["alpha_HOMO_eV"], f2["alpha_LUMO_eV"]), "omega_end_record_eV": f2["omega_pub_eV"],
                       "qm_dE_Eh": f2["energy_total_hartree"] - E0, "qm_dE_record_Eh": qq["QM_DeltaE_Eh"], "closure_record_eV": qq["closure_error_eV"],
                       "event": qq["electronic_event_status"], "geometry_valid": qq["geometry_valid"], "frontier_switch": qq["frontier_switch"],
                       "torsion_mean_deg": float(np.mean(wrap(methyl_torsion(x2) - t0))), "rms_A": qq["rms_displacement_A"]}
        rec["isr2"]["closure_recomputed_eV"] = rec["isr2"]["omega_end_recomputed_eV"] - om0 - tgt
        rec["isr2"]["qm_over_harm"] = rec["isr2"]["qm_dE_Eh"] / rec["isr2"]["harm_E_Eh"]
        # W(0.006) endpoint (diagnostic single point, Stage 11)
        w6 = C.jload(f"{S11}/w_scale_sensitivity/endpoint_W006_{tag}.json")
        rec["W006_endpoint"] = {"closure_eV": w6["closure_error_eV"], "QM_dE_Eh": w6["QM_DeltaE_Eh"], "diagnostic_only": w6["diagnostic_only"]}
        # events on the actual Stage-11 paths
        rec["event_recheck"] = [e for e in ev_summary if e.get("target_eV") == tgt or e.get("target") == tgt or tag in str(e)][:4]
        # nonlinear constrained-QM benchmark
        bm = bench[tag]["benchmark"]
        best = min(fps, key=lambda f: abs((f["energy_total_hartree"] - E0) - bm["QM_DeltaE_Eh"]) + abs(omega_from_frontier(f["alpha_HOMO_eV"], f["alpha_LUMO_eV"]) - om0 - tgt))
        xb = np.array(best["coords_angstrom"])
        rec["benchmark"] = {"fingerprint": best["evaluation_id"], "QM_dE_fingerprint_Eh": best["energy_total_hartree"] - E0, "QM_dE_record_Eh": bm["QM_DeltaE_Eh"],
                            "closure_recomputed_eV": omega_from_frontier(best["alpha_HOMO_eV"], best["alpha_LUMO_eV"]) - om0 - tgt, "closure_record_eV": bm["closure_error_eV"],
                            "torsion_each_deg": wrap(methyl_torsion(xb) - t0).tolist(), "torsion_mean_deg": float(np.mean(wrap(methyl_torsion(xb) - t0))),
                            "torsion_record_deg": bm["methyl_torsion_mean_dihedral_change_deg"], "rms_record_A": bm["rms_displacement_A"],
                            "local_geometry_valid_record": bm["local_geometry_check_valid"], "QM_multiplier": bm["QM_lagrange_multiplier"],
                            "max_covalent_bond_change_A": bm["max_abs_covalent_bond_change_A"], "n_starts": bench[tag]["n_starts"], "n_converged": bench[tag]["n_converged"],
                            "basin_consistency": bench[tag]["basin_consistency"]}
        rec["energy_ratios"] = {"benchmark_over_isr1_qm": bm["QM_DeltaE_Eh"] / rec["isr1"]["qm_dE_Eh"], "benchmark_over_isr2_qm": bm["QM_DeltaE_Eh"] / rec["isr2"]["qm_dE_Eh"],
                                "isr1_excess_over_benchmark_pct": 100 * (rec["isr1"]["qm_dE_Eh"] / bm["QM_DeltaE_Eh"] - 1),
                                "isr2_excess_over_benchmark_pct": 100 * (rec["isr2"]["qm_dE_Eh"] / bm["QM_DeltaE_Eh"] - 1)}
        # surrogate path q(lambda) for the figure: torsion amplitude and F along the principal branch
        out[tag] = rec
        out[tag]["_x"] = {"x1": x1, "x2": x2, "xb": xb}

    # Stage-13 own-cohort guard outcome
    g13 = C.csv_rows("stage13/guard_outcomes.csv")
    v13 = C.csv_rows("stage13/qm_endpoint_validation.csv")
    quad = [r for r in v13 if r["order"] == "quadratic"]
    out["stage13"] = {"guard_labels": {lab: sum(r["guard_label"] == lab for r in g13) for lab in {r["guard_label"] for r in g13}},
                      "quadratic_endpoints": len(quad), "quadratic_status": {s: sum(r["status"] == s for r in quad) for s in {r["status"] for r in quad}},
                      "guard_outcome": {s: sum(r["guard_outcome"] == s for r in quad) for s in {r["guard_outcome"] for r in quad}}}

    xs = {t: out[t].pop("_x") for t in sm}
    out["inputs_sha256"] = C.inputs_read()
    C.wjson(C.RESULTS / "case3.json", out)

    # ------------------------------------------------ source data for Figure 3
    lam_grid_rows = []
    for tag, tgt in sm.items():
        dh = tgt / C.EV
        lo, hi = (-12.0, 12.0)
        for lmb in np.linspace(lo, hi, 4801):
            den = 1 - lmb * Lam
            if np.min(np.abs(den)) < 2e-3:
                continue
            q = V @ (lmb * cres / den)
            lam_grid_rows.append([tgt, lmb, F_spectral(lmb, cres, Lam, dh) * C.EV, (b @ q) * C.EV, 0.5 * (q @ W @ q) * C.EV, q[0], 0.5 * q @ (Kd * q)])
    C.wcsv(C.SRC / "fig3_surrogate_branch.csv", ["target_eV", "lambda", "F_minus_target_eV", "first_order_eV", "second_order_eV", "torsion_Q1", "harm_E_Eh"], lam_grid_rows)
    C.wcsv(C.SRC / "fig3_poles.csv", ["tuning_mode", "Lambda", "pole_lambda", "kappa_share", "parity", "torsion_weight"],
           [[t["i"], t["Lambda"], t["pole_lambda"], t["kappa_share"], t["parity"], t["torsion_weight"]] for t in tuning])
    rows = []
    for tag, tgt in sm.items():
        r = out[tag]
        for lab, key in (("ISR-1", "isr1"), ("ISR-2", "isr2")):
            rows.append([tgt, lab, r[key]["model_delta_omega_eV"], r[key]["closure_recomputed_eV"] * 1000, r[key]["harm_E_Eh"] * C.KCAL, r[key]["qm_dE_Eh"] * C.KCAL, r[key]["torsion_mean_deg"]])
        rows.append([tgt, "nonlinear constrained QM", tgt, r["benchmark"]["closure_recomputed_eV"] * 1000, None, r["benchmark"]["QM_dE_fingerprint_Eh"] * C.KCAL, r["benchmark"]["torsion_mean_deg"]])
    C.wcsv(C.SRC / "fig3_endpoints.csv", ["target_eV", "method", "model_delta_omega_eV", "qm_closure_meV", "harmonic_energy_kcal", "qm_energy_kcal", "mean_methyl_torsion_change_deg"],
           [[x if x is not None else "" for x in row] for row in rows])
    geo = []
    for tag in sm:
        for lab, X in (("R0", R0), ("ISR-1", xs[tag]["x1"]), ("ISR-2", xs[tag]["x2"]), ("benchmark", xs[tag]["xb"])):
            for i, s in enumerate(SYMS):
                geo.append([sm[tag], lab, i + 1, s, *X[i]])
    C.wcsv(C.SRC / "fig3_geometries.csv", ["target_eV", "structure", "atom", "symbol", "x_A", "y_A", "z_A"], geo)
    C.wcsv(C.SRC / "fig3_roots.csv", ["target_eV", "lambda", "harm_E_Eh", "pole_margin", "q2_over_q1", "torsion_Q1", "character", "selected"],
           [[sm[t], r["lambda"], r["harm_E_Eh"], r["pole_margin"], r["q2_over_q1"], r["torsion_Q1"], r["character"], i == out[t]["selected_root_index"]]
            for t in sm for i, r in enumerate(out[t]["roots"])])

    C.wcsv(C.SRC / "fig3_methylaminyl_guard.csv", ["target_eV", "pole_margin", "condition_number", "q2_over_q1", "isr2_closure_meV", "isr1_closure_meV", "isr1_harm_kcal", "isr1_qm_kcal",
                                                    "isr2_harm_kcal", "isr2_qm_kcal", "benchmark_qm_kcal", "linear_multiplier", "selected_lambda", "kappa_eV_per_lambda"],
           [[sm[t], out[t]["isr2"]["pole_margin"], out[t]["isr2"]["condition_number"], out[t]["isr2"]["q2_over_q1"], 1000 * out[t]["isr2"]["closure_recomputed_eV"],
             1000 * out[t]["isr1"]["closure_recomputed_eV"], out[t]["isr1"]["harm_E_Eh"] * C.KCAL, out[t]["isr1"]["qm_dE_Eh"] * C.KCAL, out[t]["isr2"]["harm_E_Eh"] * C.KCAL,
             out[t]["isr2"]["qm_dE_Eh"] * C.KCAL, out[t]["benchmark"]["QM_dE_fingerprint_Eh"] * C.KCAL, out[t]["linear_multiplier"], out[t]["selected_lambda"], kappa * C.EV] for t in sm])

    # ------------------------------------------------ CASE3_NUMERICAL_DATA.csv
    H = ["quantity", "target", "value", "unit", "source_file", "record_or_dataset", "method", "status", "limitation"]
    rows = [["kappa_omega", "", kappa, "Eh", f"{S10}/stage1/{{K_modes,b_omega_modes}}.npy", "", "sum b^2/K", "VERIFIED", ""],
            ["torsion (257 cm-1) share of kappa", "", float(b[0] ** 2 / Kd[0] / kappa), "-", f"{S10}/stage1", "", "b_1^2/K_1/kappa", "VERIFIED", ""],
            ["W11/K1 (torsion curvature/stiffness)", "", float(W[0, 0] / Kd[0]), "-", f"{S11}/W_omega_modes.npy", "", "ratio", "VERIFIED", f"max over other modes {np.max(np.diag(W)[1:] / Kd[1:]):.4f}"],
            ["nearest positive pole 1/Lambda_max", "", out["nearest_pole_plus"], "-", "", "", "W v = Lambda K v", "VERIFIED", f"W(0.006): {out['nearest_poles_W006'][0]:.5f}"],
            ["nearest negative pole 1/Lambda_min", "", out["nearest_pole_minus"], "-", "", "", "", "VERIFIED", f"W(0.006): {out['nearest_poles_W006'][1]:.5f}"],
            ["mirror parity of the two nearest-pole tuning modes", "", f"{tuning[-1]['parity']:+.4f} / {tuning[0]['parity']:+.4f}", "-", f"{S10}/stage0/R0.xyz; normal_modes.npy", "", "reflection overlap (approximate Cs)", "VERIFIED", f"mirror match error {merr:.3f} A (R0 is only approximately Cs)"],
            ["W two-scale Frobenius relative difference", "", out["W_two_scale_frobenius_rel"], "-", f"{S11}/W_omega_modes_0.00[36].npy", "", "", "VERIFIED", ""],
            ["omega(R0) recomputed from stored alpha HOMO/LUMO", "", om0, "eV", f"{S11}/target_qm/qm_00000.fingerprint.json", "", "mu^2/(2 eta)", "VERIFIED", ""]]
    for tag, tgt in sm.items():
        r = out[tag]
        s = f"{tgt:+.2f} eV"
        rows += [
            ["ISR-1 model Delta omega", s, r["isr1"]["model_delta_omega_eV"], "eV", f"{S10}/stage1", "", "b.Q1", "VERIFIED", "first order by construction"],
            ["ISR-1 QM closure error", s, 1000 * r["isr1"]["closure_recomputed_eV"], "meV", f"{S11}/target_qm/*.fingerprint.json", "alpha_HOMO_eV, alpha_LUMO_eV", "omega recomputed from final-SCF frontier energies", "VERIFIED", f"record {1000 * r['isr1']['closure_record_eV']:.4f} meV"],
            ["ISR-2 model Delta omega", s, r["isr2"]["model_delta_omega_eV"], "eV", f"{S11}/targets/quadratic_{tag}.json; W", "Q_modes", "b.Q + 1/2 Q.W.Q", "VERIFIED", ""],
            ["ISR-2 QM closure error", s, 1000 * r["isr2"]["closure_recomputed_eV"], "meV", f"{S11}/target_qm/*.fingerprint.json", "", "recomputed", "VERIFIED", f"record {1000 * r['isr2']['closure_record_eV']:.4f} meV"],
            ["ISR-2 first-order / second-order model terms", s, f"{1000 * r['isr2']['first_order_eV']:.2f} / {1000 * r['isr2']['second_order_eV']:.2f}", "meV", "", "", "", "VERIFIED", ""],
            ["ISR-2 lambda / linear multiplier", s, f"{r['isr2']['KKT_residual']:.1e} KKT; lambda {r['selected_lambda']:.4f} vs {r['linear_multiplier']:.4f}", "-", "", "", "", "VERIFIED", ""],
            ["ISR-2 pole margin", s, r["isr2"]["pole_margin"], "-", "", "", "min|1-lambda Lambda_i|", "VERIFIED", ""],
            ["ISR-2 condition number of K - lambda W", s, r["isr2"]["condition_number"], "-", "", "", "", "VERIFIED", ""],
            ["ISR-2 displacement inflation ||q2||/||q1||", s, r["isr2"]["q2_over_q1"], "-", "", "", "", "VERIFIED", ""],
            ["ISR-2 torsion share of harmonic energy", s, r["isr2"]["torsion_energy_share"], "-", "", "", "", "VERIFIED", ""],
            ["ISR-2 mean methyl torsion change", s, r["isr2"]["torsion_mean_deg"], "deg", "", "", "rebuilt geometry", "VERIFIED", ""],
            ["ISR-2 QM / harmonic energy", s, r["isr2"]["qm_over_harm"], "-", "", "", "", "VERIFIED", ""],
            ["ISR-1 QM / harmonic energy", s, r["isr1"]["qm_over_harm"], "-", "", "", "", "VERIFIED", ""],
            ["real stationary roots (recomputed / Stage 12)", s, f"{r['n_real_roots_recomputed']} / {r['n_real_roots_stage12']}", "count", f"{S12}/model/stationary_roots.json", "", "spectral bracketing + Brent", "VERIFIED", f"max lambda mismatch {r['max_lambda_mismatch_vs_stage12']:.1e}"],
            ["selected ISR-2 root is the lowest-energy root", s, r["selected_is_lowest"], "bool", "", "", "harmonic energies of all real roots", "VERIFIED", "surrogate global minimum among stationary roots"],
            ["global surrogate search (Stage 12)", s, f"{r['global_search_record']['n_converged']}/{r['global_search_record']['n_starts']} converged; unmatched {r['global_search_record']['converged_unmatched_to_any_root']}", "count", f"{S12}/model/global_optimization.json", "", "record", "SOURCE-REPORTED", "SLSQP runs not repeated"],
            ["W(0.006) endpoint QM closure", s, 1000 * r["W006_endpoint"]["closure_eV"], "meV", f"{S11}/w_scale_sensitivity/endpoint_W006_{tag}.json", "", "record", "VERIFIED (record)", "diagnostic single point"],
            ["benchmark QM energy", s, r["benchmark"]["QM_dE_fingerprint_Eh"] * C.KCAL, "kcal/mol", f"{S12}/benchmark_path_qm/{r['benchmark']['fingerprint']}.fingerprint.json", "", "fingerprint energy - R0", "VERIFIED", "local search (4 starts), not global"],
            ["benchmark mean methyl torsion change", s, r["benchmark"]["torsion_mean_deg"], "deg", "same", "coords_angstrom", "H-C-N-H dihedrals", "VERIFIED", f"record {r['benchmark']['torsion_record_deg']:.3f}"],
            ["benchmark closure", s, 1000 * r["benchmark"]["closure_recomputed_eV"], "meV", "same", "", "recomputed", "VERIFIED", ""],
            ["benchmark / ISR-1 QM energy", s, r["energy_ratios"]["benchmark_over_isr1_qm"], "-", "", "", "", "VERIFIED", ""],
            ["benchmark / ISR-2 QM energy", s, r["energy_ratios"]["benchmark_over_isr2_qm"], "-", "", "", "", "VERIFIED", ""],
        ]
    st = out["stage13"]
    rows.append(["Stage-13 own cohort: guard labels", "", str(st["guard_labels"]), "count", "stage13/guard_outcomes.csv", "", "counted", "VERIFIED", ""])
    rows.append(["Stage-13 own cohort: quadratic endpoint status", "", str(st["quadratic_status"]), "count", "stage13/qm_endpoint_validation.csv", "", "counted", "VERIFIED", "no UNSAFE path, so sensitivity untestable there"])
    C.wcsv(C.DEMO / "CASE3_NUMERICAL_DATA.csv", H, rows)
    for tag in sm:
        r = out[tag]
        print(tag, "roots", r["n_real_roots_recomputed"], r["n_real_roots_stage12"], "mism", r["max_lambda_mismatch_vs_stage12"], "sel lowest", r["selected_is_lowest"],
              "cl1", round(1000 * r["isr1"]["closure_recomputed_eV"], 4), "cl2", round(1000 * r["isr2"]["closure_recomputed_eV"], 4),
              "bench tors", round(r["benchmark"]["torsion_mean_deg"], 2), "ratio", round(r["energy_ratios"]["benchmark_over_isr1_qm"], 4), [x["character"] for x in r["roots"]])
    print("parities", [round(t["parity"], 4) for t in tuning], "mirror err", merr, out["stage13"])


if __name__ == "__main__":
    main()
