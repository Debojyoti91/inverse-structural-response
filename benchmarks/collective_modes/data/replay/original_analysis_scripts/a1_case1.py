"""Case 1 (zero QM): full 21-mode ISR-1 prediction for 1,2,4-triazine f-(N2) = +/-0.010 e and its independent QM closure.

Reads only archived Stage-23/25/28 files. Writes results/case1.json, CASE1_NUMERICAL_DATA.csv, source_data/fig1_*.csv.
"""
import collections
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

S23 = "stage23"
SYS = f"{S23}/setup/triazine124"
CH = f"{S23}/run/challenges/triazine124_scalar_{{}}"
DELTA = 0.010
BAND = 0.0008
REACT = 1          # 0-based index of N2 (system.json react_atom)


def freeze_check():
    man = C.jload(f"{S23}/freeze/FREEZE_SHA256.json")
    rows = []
    for f, h in man["files"].items():
        p = C.ROOT / S23 / f
        cur = C.sha(p) if p.exists() else None
        rows.append({"file": f"{S23}/{f}", "frozen": h, "current": cur, "match": cur == h})
    return {"frozen_at": man["frozen"], "n_files": len(rows), "n_match": sum(r["match"] for r in rows), "files": rows}


def conventions(d, sj):
    K, N, m, H, J, g = d["K"], d["N"], d["masses"], d["hessian"], d["J_fminus"], d["gcart_fminus"]
    M = np.repeat(m, 3)
    ortho = N.T @ (M[:, None] * N)                         # N^T M N
    diagK = N.T @ H @ N                                    # N^T H N
    Jproj = N.T @ g                                        # mode-space gradient from the Cartesian gradient
    return {
        "n_atoms": int(len(sj["symbols"])), "n_cart": int(N.shape[0]), "n_modes": int(N.shape[1]),
        "mass_orthonormality_max_dev": float(np.abs(ortho - np.eye(N.shape[1])).max()),
        "NtHN_offdiag_max": float(np.abs(diagK - np.diag(np.diag(diagK))).max()),
        "NtHN_diag_vs_K_max_rel": float(np.max(np.abs(np.diag(diagK) - K) / K)),
        "K_min": float(K.min()), "K_all_positive": bool((K > 0).all()),
        "freq_min_cm1": float(d["freqs"].min()), "rigid_body_freqs_cm1": sj["rigid_body_freqs_cm1"],
        "hessian_asymmetry_record": sj["hessian_asymmetry"],
        "J_vs_NtG_max_abs": float(np.abs(Jproj - J).max()), "J_norm": float(np.linalg.norm(J)),
        "translation_invariance_fminus_record": sj["translation_invariance"]["fminus"],
        "units": {"K": "Eh/(bohr^2 amu)", "J": "e/(bohr amu^1/2)", "Q": "bohr amu^1/2", "x_cart": "x[A] = r0[A] + (N @ Q)[bohr] * 0.52917721092"},
    }


def one_target(sign, d, sj, kappa):
    K, J, N, r0 = d["K"], d["J_fminus"], d["N"], d["r0"]
    tag = "p" if sign > 0 else "m"
    base = CH.format(tag)
    ch = C.jload(f"{base}/challenge.json")
    res = C.jload(f"{base}/isr1/s23_result.json")
    att = ch["attempts"][0]
    Q = sign * DELTA / kappa * J / K
    Qs = np.asarray(att["Q"])
    x = r0 + (N @ Q).reshape(-1, 3) * C.BOHR
    # geometry actually used by the QM endpoint (continued s = 1.00 and fresh-guess runs) and the half-step
    xg = C.input_geometry_angstrom(f"{base}/isr1/qm/s1.00_N.out")
    xf = C.input_geometry_angstrom(f"{base}/isr1/qm/fresh_N.out")
    xh = C.input_geometry_angstrom(f"{base}/isr1/qm/s0.50_N.out")
    xh_rec = r0 + 0.5 * (N @ Q).reshape(-1, 3) * C.BOHR
    # raw Multiwfn charges
    q0N = C.hirshfeld_raw(f"{SYS}/r0_qm/mwfn_r0/N.wfn.multiwfn_stdout.log")
    q0C = C.hirshfeld_raw(f"{SYS}/r0_qm/mwfn_r0/N-1.wfn.multiwfn_stdout.log")
    qN = C.hirshfeld_raw(f"{base}/isr1/qm/s1.00_mwfn/N.wfn.multiwfn_stdout.log")
    qC = C.hirshfeld_raw(f"{base}/isr1/qm/s1.00_mwfn/N-1.wfn.multiwfn_stdout.log")
    qNf = C.hirshfeld_raw(f"{base}/isr1/qm/fresh_mwfn/N.wfn.multiwfn_stdout.log")
    qCf = C.hirshfeld_raw(f"{base}/isr1/qm/fresh_mwfn/N-1.wfn.multiwfn_stdout.log")
    f0 = q0C[REACT] - q0N[REACT]
    f1 = qC[REACT] - qN[REACT]
    f1f = qCf[REACT] - qNf[REACT]
    # raw SCF energies
    E0 = C.last_scf_energy(f"{SYS}/r0_qm/n0.out")
    E1 = C.last_scf_energy(f"{base}/isr1/qm/s1.00_N.out")
    E1c = C.last_scf_energy(f"{base}/isr1/qm/s1.00_Nm1.out")
    E1f = C.last_scf_energy(f"{base}/isr1/qm/fresh_N.out")
    dE_harm = DELTA ** 2 / (2 * kappa)
    dE_qm = E1 - E0
    ip_end = (E1c - E1) * C.EV
    pred_lin = float(J @ Q)
    disp = (x - r0)
    out = {
        "sign": sign, "target_e": sign * DELTA, "band_e": BAND,
        "Q_rebuilt_vs_stored_max_abs": float(np.abs(Q - Qs).max()),
        "algebraic_first_order_change_e": pred_lin, "algebraic_residual_e": pred_lin - sign * DELTA,
        "endpoint_geometry_vs_rebuilt_max_A": float(np.abs(xg - x).max()),
        "fresh_geometry_vs_rebuilt_max_A": float(np.abs(xf - x).max()),
        "half_step_geometry_vs_rebuilt_max_A": float(np.abs(xh - xh_rec).max()),
        "rms_displacement_A": float(np.sqrt((disp ** 2).sum(1).mean())),
        "max_atom_displacement_A": float(np.sqrt((disp ** 2).sum(1)).max()),
        "out_of_plane_max_A": float(np.abs(disp @ C.best_plane_normal(r0)).max()),
        "angle_N1N2C3_change_deg": C.angle_deg(x, 0, 1, 2) - C.angle_deg(r0, 0, 1, 2),
        "fminus_R0_raw_e": float(f0), "fminus_R0_record_e": sj["value0"]["fminus"],
        "fminus_end_raw_e": float(f1), "fminus_end_record_e": res["endpoint_props"]["fminus"],
        "fminus_end_fresh_raw_e": float(f1f),
        "qm_change_e": float(f1 - f0), "qm_change_record_e": att["achieved_delta"]["fminus"],
        "abs_error_vs_target_e": float(f1 - f0 - sign * DELTA),
        "rel_error_vs_target": float(abs(f1 - f0 - sign * DELTA) / DELTA),
        "error_over_band": float(abs(f1 - f0 - sign * DELTA) / BAND),
        "dE_harm_pred_Eh": dE_harm, "dE_harm_pred_kcal": dE_harm * C.KCAL, "dE_harm_record_Eh": att["predicted_dE_Eh"],
        "E_R0_raw_Eh": E0, "E_R0_record_Eh": sj["E_R0_neutral_Eh"], "E_end_raw_Eh": E1, "E_end_fresh_raw_Eh": E1f,
        "dE_qm_Eh": dE_qm, "dE_qm_kcal": dE_qm * C.KCAL, "dE_qm_record_Eh": att["dE_QM_Eh"],
        "energy_ratio": dE_qm / dE_harm, "energy_ratio_record": att["energy_ratio"],
        "energy_ratio_definition": "(E_RKS(endpoint, continued SCF at s=1.00) - E_RKS(R0)) / (Delta^2 / (2 kappa)); s23_engine.validate_cs line 'ratio = dE / cand[\"predicted_dE_Eh\"]'",
        "ip_R0_record_eV": sj["value0"]["ip"], "ip_end_raw_eV": ip_end, "ip_change_raw_eV": ip_end - sj["value0"]["ip"],
        "ip_change_record_eV": att["achieved_delta"]["ip"], "ip_first_order_pred_eV": float(d["J_ip"] @ Q),
        "root_check": res["root_check"], "stability": res["stability"],
        "path_continuity_failures": [p["continuity"]["failures"] for p in res["path"]],
        "S2_cation_path": [p["S2_cation"] for p in res["path"]],
        "gate2_realised": res["gate2_realised"]["gate2"], "structure_record": {k: v for k, v in res["structure"].items() if not isinstance(v, (list, dict))},
        "category": att["category"], "failures": att["failures"],
        "challenge_written": ch["written"],
    }
    return out


def stage23_denominator():
    rows = C.csv_rows(f"{S23}/run/CHALLENGES.csv")
    by = collections.Counter(r["outcome"] for r in rows)
    full = [r for r in rows if r["outcome"].endswith("CERTIFIED") and "PARTIAL" not in r["outcome"]]
    partial = [r for r in rows if "PARTIAL" in r["outcome"]]
    rej = [r for r in rows if r not in full and r not in partial]
    return {"n": len(rows), "outcome_counts": dict(by), "full": len(full), "full_isr1": sum(r["outcome"].startswith("ISR1") for r in full),
            "full_isr2": sum(r["outcome"].startswith("ISR2") for r in full), "partial": len(partial), "rejected": len(rej),
            "app_C": {r["tag"]: r["outcome"] for r in rows if r["app"] == "C"}}


def stage28_replicates():
    out = []
    for mol in ("1,2,3-triazine", "1,2,5-thiadiazole"):
        for tag in ("p", "m"):
            ch = C.jload(f"stage28/phaseB/run/challenges/{mol}_scalar_{tag}/challenge.json")
            a = ch["attempts"][0]
            out.append({"molecule": mol, "target_e": ch["targets"][0], "route": a["route"], "outcome": a["outcome"],
                        "qm_change_e": a["achieved_delta"]["fminus"], "abs_error_e": a["closure_error"]["fminus"],
                        "rel_error": abs(a["closure_error"]["fminus"]) / 0.010, "dE_harm_Eh": a["predicted_dE_Eh"],
                        "dE_qm_Eh": a["dE_QM_Eh"], "energy_ratio": a["energy_ratio"]})
    sel = C.jload("stage28/selection/SELECTION.json")
    return {"records": out, "selection_seed": sel["seed"], "written_before_any_stage28_QM": sel["written_before_any_stage28_QM"],
            "domain_C_selection": sel["C"]["selection"], "domain_C_one_per_stratum": sel["C"]["one_per_stratum"],
            "excluded_1,2,4-triazine": sel["C"]["excluded_documented"]["1,2,4-triazine"]}


def optimality_context():
    rows = C.csv_rows("stage25/BASELINE_COMPARISON.csv")
    pc = C.jload("stage25/PHYSICAL_CONTROL_RESULTS.json")["demonstrators"]["triazine124"]["stage23_cartesian_isr1_structure_scalar_p"]
    return {"baseline_rows": rows, "qm_forces_at_isr1_structure_plus": pc}


def main():
    d = C.npload(f"{SYS}/system.npz")
    sj = C.jload(f"{SYS}/system.json")
    K, J = d["K"], d["J_fminus"]
    kappa = float(J @ (J / K))
    res = {"freeze": freeze_check(), "conventions": conventions(d, sj), "kappa_e2_per_Eh": kappa,
           "kappa_record": sj["kappa"]["fminus"], "targets": [one_target(+1, d, sj, kappa), one_target(-1, d, sj, kappa)],
           "stage23_denominator": stage23_denominator(), "stage28": stage28_replicates(), "optimality_context": optimality_context()}
    res["inputs_sha256"] = C.inputs_read()
    C.wjson(C.RESULTS / "case1.json", res)

    # ------------------------------------------------ CASE1_NUMERICAL_DATA.csv
    H = ["quantity", "target", "value", "unit", "source_file", "record_or_dataset", "method", "status", "limitation"]
    rows = []
    for t in res["targets"]:
        s = "+0.010 e" if t["sign"] > 0 else "-0.010 e"
        base = CH.format("p" if t["sign"] > 0 else "m")
        rows += [
            ["prescribed change Delta f-(N2)", s, t["target_e"], "e", f"{base}/challenge.json", "targets", "frozen target", "VERIFIED", ""],
            ["ISR-1 algebraic first-order change J.Q", s, t["algebraic_first_order_change_e"], "e", f"{SYS}/system.npz", "J_fminus, K", "rebuilt Q = Delta K^-1 J / kappa; J.Q", "VERIFIED", "first-order model value; equals target by construction"],
            ["Q rebuilt vs stored", s, t["Q_rebuilt_vs_stored_max_abs"], "bohr amu^1/2", f"{base}/challenge.json", "attempts[0].Q", "max abs difference", "VERIFIED", ""],
            ["QM endpoint geometry vs r0 + N Q", s, t["endpoint_geometry_vs_rebuilt_max_A"], "A", f"{base}/isr1/qm/s1.00_N.out", "[INPUT] coordinates", "max abs coordinate difference", "VERIFIED", "12-decimal printout"],
            ["f-(N2) at R0 (raw Multiwfn)", s, t["fminus_R0_raw_e"], "e", f"{SYS}/r0_qm/mwfn_r0/*.log", "Hirshfeld charge of atom 2", "q(N-1) - q(N)", "VERIFIED", ""],
            ["f-(N2) at endpoint (raw Multiwfn)", s, t["fminus_end_raw_e"], "e", f"{base}/isr1/qm/s1.00_mwfn/*.log", "Hirshfeld charge of atom 2", "q(N-1) - q(N)", "VERIFIED", "same functional, basis and Hirshfeld route as J"],
            ["independent QM change", s, t["qm_change_e"], "e", "raw Multiwfn logs", "", "endpoint minus R0", "VERIFIED", ""],
            ["absolute error (QM - target)", s, t["abs_error_vs_target_e"], "e", "raw Multiwfn logs", "", "difference", "VERIFIED", "band 0.0008 e (8 %)"],
            ["relative error |QM - target| / |target|", s, 100 * t["rel_error_vs_target"], "%", "raw Multiwfn logs", "", "ratio", "VERIFIED", ""],
            ["predicted harmonic deformation energy Delta^2/(2 kappa)", s, t["dE_harm_pred_kcal"], "kcal/mol", f"{SYS}/system.npz", "", "closed form", "VERIFIED", "positive by construction; not a reaction energy"],
            ["QM deformation energy E(endpoint) - E(R0)", s, t["dE_qm_kcal"], "kcal/mol", f"{base}/isr1/qm/s1.00_N.out; {SYS}/r0_qm/n0.out", "converged SCF energy", "raw SCF energy difference", "VERIFIED", "single point at the predicted (non-stationary) structure"],
            ["energy ratio QM / harmonic", s, t["energy_ratio"], "-", "raw outputs; stage23/scripts/s23_engine.py", "validate_cs", t["energy_ratio_definition"], "VERIFIED", ""],
            ["IP change (QM)", s, 1000 * t["ip_change_raw_eV"], "meV", f"{base}/isr1/qm/s1.00_N.out, s1.00_Nm1.out; system.json value0.ip", "", "vertical IP from raw energies minus R0 record", "VERIFIED (endpoint raw) / record (R0)", "unconstrained cross-talk"],
            ["IP change first-order prediction J_IP.Q", s, 1000 * t["ip_first_order_pred_eV"], "meV", f"{SYS}/system.npz", "J_ip", "linear", "VERIFIED", ""],
            ["root check fresh - continued neutral", s, t["root_check"]["dE_neutral_fresh_minus_cont_Eh"], "Eh", f"{base}/isr1/s23_result.json", "root_check", "record", "VERIFIED", "same SCF root"],
            ["rms displacement", s, t["rms_displacement_A"], "A", f"{SYS}/system.npz", "", "rebuilt", "VERIFIED", ""],
            ["max atom displacement", s, t["max_atom_displacement_A"], "A", f"{SYS}/system.npz", "", "rebuilt", "VERIFIED", ""],
            ["out-of-plane displacement max", s, t["out_of_plane_max_A"], "A", f"{SYS}/system.npz", "", "projection on best-fit plane normal", "VERIFIED", ""],
            ["angle N1-N2-C3 change", s, t["angle_N1N2C3_change_deg"], "deg", f"{SYS}/system.npz", "", "finite angle at rebuilt geometry", "VERIFIED", ""],
        ]
    for r in res["stage28"]["records"]:
        rows.append([f"Stage-28 replicate {r['molecule']} relative error", f"{r['target_e']:+.3f} e", 100 * r["rel_error"], "%", f"stage28/phaseB/run/challenges/{r['molecule']}_scalar_*/challenge.json", "attempts[0]", "record", "VERIFIED (record)", "prospective seeded draw; separate replication, not Stage 23"])
        rows.append([f"Stage-28 replicate {r['molecule']} energy ratio", f"{r['target_e']:+.3f} e", r["energy_ratio"], "-", "same", "attempts[0]", "record", "VERIFIED (record)", ""])
    den = res["stage23_denominator"]
    rows.append(["Stage-23 full / partial / rejected", "all 24 challenges", f"{den['full']} / {den['partial']} / {den['rejected']}", "count", "stage23/run/CHALLENGES.csv", "outcome", "counted", "VERIFIED", "report headline '16 full' is FAIL"])
    fz = res["freeze"]
    rows.append(["Stage-23 freeze files matching", "", f"{fz['n_match']} / {fz['n_files']}", "count", "stage23/freeze/FREEZE_SHA256.json", "files", "SHA-256 now vs frozen", "VERIFIED" if fz["n_match"] == fz["n_files"] else "FAIL", ""])
    C.wcsv(C.DEMO / "CASE1_NUMERICAL_DATA.csv", H, rows)

    # ------------------------------------------------ figure source data
    C.wcsv(C.SRC / "fig1_targets.csv",
           ["target_e", "isr1_first_order_e", "qm_change_e", "abs_error_e", "rel_error_pct", "band_e", "dE_harm_kcal", "dE_qm_kcal", "energy_ratio", "ip_change_meV", "ip_first_order_meV"],
           [[t["target_e"], t["algebraic_first_order_change_e"], t["qm_change_e"], t["abs_error_vs_target_e"], 100 * t["rel_error_vs_target"], BAND,
             t["dE_harm_pred_kcal"], t["dE_qm_kcal"], t["energy_ratio"], 1000 * t["ip_change_raw_eV"], 1000 * t["ip_first_order_pred_eV"]] for t in res["targets"]])
    C.wcsv(C.SRC / "fig1_replicates.csv", ["molecule", "target_e", "qm_change_e", "abs_error_e", "energy_ratio", "study"],
           [["1,2,4-triazine", t["target_e"], t["qm_change_e"], t["abs_error_vs_target_e"], t["energy_ratio"], "Stage 23 (purposive)"] for t in res["targets"]] +
           [[r["molecule"], r["target_e"], r["qm_change_e"], r["abs_error_e"], r["energy_ratio"], "Stage 28 (seeded draw)"] for r in res["stage28"]["records"]])
    d0 = d["r0"]
    rows = []
    for t, sign in zip(res["targets"], (+1, -1)):
        Q = sign * DELTA / kappa * J / K
        x = d0 + (d["N"] @ Q).reshape(-1, 3) * C.BOHR
        for a, (s, p0, p1) in enumerate(zip(sj["symbols"], d0, x)):
            rows.append([sign * DELTA, a + 1, s, *p0, *(p1 - p0)])
    C.wcsv(C.SRC / "fig1_geometry.csv", ["target_e", "atom", "symbol", "x0_A", "y0_A", "z0_A", "dx_A", "dy_A", "dz_A"], rows)
    print("case1 ok:", [(t["sign"], round(100 * t["rel_error_vs_target"], 3), round(t["energy_ratio"], 5)) for t in res["targets"]],
          "freeze", fz["n_match"], "/", fz["n_files"], "denominator", den["full"], den["partial"], den["rejected"])


if __name__ == "__main__":
    main()
