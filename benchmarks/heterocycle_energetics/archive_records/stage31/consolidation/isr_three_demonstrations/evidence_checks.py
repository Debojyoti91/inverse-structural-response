"""Read-only evidence-discovery checks for the three ISR demonstrations.

Zero QM. Reads archived arrays and result records only (numpy + json), recomputes
the closed-form ISR quantities, and compares them with the stored values. Writes
only EVIDENCE_CHECKS.json next to this file.

Run from the project root:
    /opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B \
        stage31/consolidation/isr_three_demonstrations/evidence_checks.py
"""
import csv
import hashlib
import json
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "EVIDENCE_CHECKS.json")
EV = 27.211386245988          # eV per Eh
KCAL = 627.509474             # kcal/mol per Eh
BOHR = 0.529177210903         # Angstrom per bohr
READ = {}


def p(rel):
    path = os.path.join(ROOT, rel)
    with open(path, "rb") as fh:
        READ[rel] = hashlib.sha256(fh.read()).hexdigest()
    return path


def jload(rel):
    with open(p(rel)) as fh:
        return json.load(fh)


def npload(rel):
    return np.load(p(rel))


def generalized_spectrum(Kd, W):
    return np.sort(np.linalg.eigvals(np.linalg.solve(np.diag(Kd), W)).real)


def hydroxymethyl():
    Kd = npload("stage4/K_modes.npy")
    b = npload("stage4/b_omega_modes.npy")
    W = npload("stage4/W_omega_modes.npy")
    s1 = jload("stage1/stage1_summary.json")
    s2 = jload("stage2/stage2_theory.json")
    s3 = jload("stage3/stage3_closure.json")
    s4 = jload("stage4/quadratic_solution.json")
    s5 = jload("stage5/quadratic_qm_validation.json")
    kap = float(np.sum(b ** 2 / Kd))
    D = 0.05 / EV
    Q1 = D / kap * b / Kd
    stored_q1 = {m["mode"]: m["qstar_mode_amplitude_bohr_sqrtamu"] for m in s2["dominant_normal_modes"]}
    q1_dev = max(abs(Q1[m - 1] - v) for m, v in stored_q1.items())
    Q2 = np.array(s4["Q_star_quadratic"])
    lam = s4["selected_root"]["lambda"]
    Lam = generalized_spectrum(Kd, W)
    share = (b ** 2 / Kd) / kap
    sweep = []
    for row in csv.DictReader(open(p("stage6/target_sweep_results.csv"))):
        sweep.append({
            "target_eV": float(row["Delta_omega_requested_eV"]),
            "order": row["theory_order"],
            "closure_eV": float(row["closure_error_eV"]),
            "dE_pred_Eh": float(row["DeltaE_pred_Eh"]),
            "dE_QM_Eh": float(row["DeltaE_QM_Eh"]),
            "QM_over_pred": float(row["DeltaE_QM_Eh"]) / float(row["DeltaE_pred_Eh"]),
            "status": row["status"],
        })
    return {
        "n_modes": int(Kd.size),
        "kappa_recomputed_Eh": kap,
        "kappa_stored_Eh": s1["kappa_omega_hartree"],
        "compliance_share_by_mode": dict(zip([f"{f:.0f}cm-1" for f in s1["frequencies_cm-1"]], share.round(5).tolist())),
        "isr1_Q1_max_dev_vs_stage2": q1_dev,
        "isr1_dE_harm_Eh": D ** 2 / (2 * kap),
        "isr1_dE_harm_stored_Eh": s2["predicted_delta_energy_hartree"],
        "isr1_QM_closure_eV": s3["closure_error_ev"],
        "isr1_QM_dE_Eh": s3["Delta_E_QM_hartree"],
        "isr1_QM_over_harm": s3["Delta_E_QM_hartree"] / s2["predicted_delta_energy_hartree"],
        "isr2_lambda": lam,
        "isr2_KKT_residual": float(np.linalg.norm((np.diag(Kd) - lam * W) @ Q2 - lam * b)),
        "isr2_model_delta_omega_eV": float((b @ Q2 + 0.5 * Q2 @ W @ Q2) * EV),
        "isr2_harm_E_Eh": float(0.5 * Q2 @ (Kd * Q2)),
        "isr2_QM_closure_eV": s5["closure_error_ev"],
        "isr2_QM_dE_Eh": s5["Delta_E_QM_hartree"],
        "isr2_QM_over_harm": s5["Delta_E_QM_hartree"] / s5["Delta_E_predicted_hartree"],
        "generalized_Lambda": Lam.tolist(),
        "first_positive_pole_lambda": float(1 / Lam[-1]),
        "isr2_pole_margin": float(np.min(np.abs(1 - lam * Lam))),
        "W_two_scale_rel_diff": jload("stage4/W_summary.json")["W_relative_difference"],
        "target_sweep": sweep,
    }


def triazine():
    d = npload("stage23/setup/triazine124/system.npz")
    sysj = jload("stage23/setup/triazine124/system.json")
    K, J, Jip, N, f, r0 = d["K"], d["J_fminus"], d["J_ip"], d["N"], d["freqs"], d["r0"]
    kap = float(np.sum(J ** 2 / K))
    out = {"n_modes": int(K.size), "kappa_f_recomputed_e2_per_Eh": kap, "kappa_f_stored": sysj["kappa"]["fminus"]}
    for sign, tag in ((+1, "p"), (-1, "m")):
        ch = jload(f"stage23/run/challenges/triazine124_scalar_{tag}/challenge.json")
        a = ch["attempts"][0]
        Q = sign * 0.010 / kap * J / K
        x = (N @ Q).reshape(-1, 3)  # bohr (N maps mode amplitudes to Cartesian bohr)

        def angle(R):
            u, v = R[0] - R[1], R[2] - R[1]
            return np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
        eps = 1e-4
        dtheta_lin = (angle(r0 + eps * x * BOHR) - angle(r0 - eps * x * BOHR)) / (2 * eps)
        out[f"scalar_{tag}"] = {
            "Q_max_dev_vs_stored": float(np.abs(Q - np.array(a["Q"])).max()),
            "dE_harm_Eh": 0.010 ** 2 / (2 * kap),
            "dE_harm_kcal": 0.010 ** 2 / (2 * kap) * KCAL,
            "dE_harm_stored_Eh": a["predicted_dE_Eh"],
            "QM_achieved_fminus_e": a["achieved_delta"]["fminus"],
            "QM_closure_e": a["closure_error"]["fminus"],
            "band_e": 0.0008,
            "QM_dE_Eh": a["dE_QM_Eh"],
            "QM_over_harm": a["energy_ratio"],
            "IP_first_order_pred_eV": float(Jip @ Q),
            "IP_QM_eV": a["achieved_delta"]["ip"],
            "rms_disp_A": float(np.sqrt(((x * BOHR) ** 2).sum(1).mean())),
            "max_atom_disp_A": float(np.sqrt(((x * BOHR) ** 2).sum(1)).max()),
            "dtheta_N1N2C3_linearised_deg": float(dtheta_lin),
            "dtheta_N1N2C3_finite_deg": float(angle(r0 + x * BOHR) - angle(r0)),
            "top_modes_energy_share_stored": a["strain"]["top_modes"],
        }
    share = (J ** 2 / K) / kap
    order = np.argsort(-share)
    out["compliance_share_ranked"] = [{"mode": int(i + 1), "freq_cm1": float(f[i]), "share": float(share[i])} for i in order]
    out["modes_for_90pct"] = int(np.searchsorted(np.cumsum(share[order]), 0.9) + 1)
    out["zero_coupling_modes"] = [int(i + 1) for i in range(K.size) if share[i] < 1e-12]
    ipp, ipm = out["scalar_p"]["IP_QM_eV"], out["scalar_m"]["IP_QM_eV"]
    out["IP_crosstalk_odd_part_eV"] = (ipp - ipm) / 2
    out["IP_crosstalk_even_part_eV"] = (ipp + ipm) / 2
    scr = jload("stage25/run/ACTUATOR_SCREEN.json")["triazine124"]
    top = scr["top_single"][0]
    out["actuator"] = {
        "label": top["label"], "retention": top["retention"],
        "dc_isr1_deg": float(np.degrees(top["dc_isr1"])),
        "dc_full_deg": float(np.degrees(scr["best_single_setting"]["clamp_change_full_target"][0])),
        "dE_full_harm_kcal": scr["best_single_setting"]["dE_harm_full_target_kcal"],
        "dE_ratio_actuator_over_isr1_pred": scr["best_single_setting"]["dE_harm_full_target_kcal"] / scr["dE_isr1_kcal"],
        "next_ranked": [(t["label"], t["retention"]) for t in scr["top_single"][1:4]],
    }
    pc = jload("stage25/PHYSICAL_CONTROL_RESULTS.json")["demonstrators"]["triazine124"]["targets"]
    rows = list(csv.DictReader(open(p("stage25/figure_data/fig4a_actuator_demonstrations.csv"))))
    out["actuator_QM"] = {}
    for r in rows:
        if r["molecule"] != "triazine124":
            continue
        rec = {"clamp_change_deg": float(r["clamp_change"]), "pred_dfminus": float(r["predicted_change"]),
               "QM_dfminus": float(r["qm_change"]), "QM_dE_kcal": float(r["qm_dE_kcal"]),
               "QM_constraint_force_Eh_per_rad": float(r["qm_constraint_force"])}
        if r["predicted_dE_kcal"]:
            rec["QM_over_pre_QM_harm"] = float(r["qm_dE_kcal"]) / float(r["predicted_dE_kcal"])
        cert = pc.get(r["case"], {}).get("certification") or {}
        if "energy_ratio" in cert:
            rec["certification_energy_ratio"] = cert["energy_ratio"]
        out["actuator_QM"][r["case"]] = rec
    return out


def methylaminyl():
    s = "stage10/screening/methylaminyl/stage1/"
    Kd = npload(s + "K_modes.npy")
    b = npload(s + "b_omega_modes.npy")
    W = npload("stage11/methylaminyl/W_omega_modes.npy")
    W6 = npload("stage11/methylaminyl/W_omega_modes_0.006.npy")
    f = np.array([float(r["frequency_cm-1"]) for r in csv.DictReader(open(p(s + "frequencies_cm-1.csv")))])
    kap = float(np.sum(b ** 2 / Kd))
    lam_lin = 0.05 / EV / kap
    Lam = generalized_spectrum(Kd, W)
    out = {
        "n_modes": int(Kd.size), "kappa_Eh": kap,
        "kappa_share": dict(zip([f"{x:.0f}cm-1" for x in f], ((b ** 2 / Kd) / kap).round(5).tolist())),
        "W11_over_K1_torsion": float(W[0, 0] / Kd[0]),
        "max_other_Wii_over_Ki": float(np.max(np.diag(W)[1:] / Kd[1:])),
        "linear_multiplier": lam_lin,
        "generalized_Lambda": Lam.tolist(),
        "nearest_pole_plus": float(1 / Lam[-1]), "nearest_pole_minus": float(1 / Lam[0]),
        "nearest_poles_with_W006": [float(1 / generalized_spectrum(Kd, W6)[-1]), float(1 / generalized_spectrum(Kd, W6)[0])],
    }
    bench = jload("stage12/nonlinear_benchmark.json")
    for tag in ("m005", "p005"):
        q = jload(f"stage11/methylaminyl/targets/quadratic_{tag}.json")
        l = jload(f"stage11/methylaminyl/targets/linear_{tag}.json")
        Q = np.array(q["Q_modes"])
        lam = q["lambda"]
        q1 = np.sign(lam) * lam_lin * b / Kd
        bm = bench[tag]["benchmark"]
        out[tag] = {
            "isr1_QM_closure_eV": l["closure_error_eV"], "isr1_pred_dE_Eh": l["predicted_DeltaE_Eh"],
            "isr1_QM_dE_Eh": l["QM_DeltaE_Eh"], "isr1_QM_over_harm": l["QM_DeltaE_Eh"] / l["predicted_DeltaE_Eh"],
            "isr2_lambda": lam, "isr2_condition_number": q["condition_number"],
            "isr2_model_delta_omega_eV": float((b @ Q + 0.5 * Q @ W @ Q) * EV),
            "isr2_pole_margin": float(np.min(np.abs(1 - lam * Lam))),
            "isr2_q2_over_q1": float(np.linalg.norm(Q) / np.linalg.norm(q1)),
            "isr2_torsion_harm_energy_share": float(0.5 * Kd[0] * Q[0] ** 2 / (0.5 * Q @ (Kd * Q))),
            "isr2_harm_E_Eh": float(0.5 * Q @ (Kd * Q)),
            "isr2_QM_closure_eV": q["closure_error_eV"], "isr2_QM_dE_Eh": q["QM_DeltaE_Eh"],
            "isr2_QM_over_harm": q["QM_DeltaE_Eh"] / q["predicted_DeltaE_Eh"],
            "isr2_event_status": q["electronic_event_status"],
            "benchmark_QM_dE_Eh": bm["QM_DeltaE_Eh"], "benchmark_closure_eV": bm["closure_error_eV"],
            "benchmark_methyl_torsion_deg": bm["methyl_torsion_mean_dihedral_change_deg"],
            "benchmark_rms_A": bm["rms_displacement_A"], "benchmark_local_geometry_valid": bm["local_geometry_check_valid"],
            "isr1_excess_over_benchmark_pct": 100 * (l["QM_DeltaE_Eh"] / bm["QM_DeltaE_Eh"] - 1),
        }
    g = list(csv.DictReader(open(p("stage13/guard_outcomes.csv"))))
    out["stage13_guard"] = {
        "paths": len(g),
        "labels": {lab: sum(1 for r in g if r["guard_label"] == lab) for lab in sorted({r["guard_label"] for r in g})},
    }
    return out


def main():
    res = {
        "note": "zero QM; recomputed from archived arrays; see README of isr_three_demonstrations",
        "hydroxymethyl": hydroxymethyl(),
        "triazine124": triazine(),
        "methylaminyl": methylaminyl(),
    }
    res["inputs_sha256"] = READ
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    print("wrote", OUT, "inputs", len(READ))


if __name__ == "__main__":
    main()
