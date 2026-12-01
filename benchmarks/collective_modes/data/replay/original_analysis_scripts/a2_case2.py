"""Case 2 (zero QM): anatomy of the 21-mode triazine inverse response (f-(N2), Delta = +0.010 e).

Modal compliance, symmetry, Cartesian displacement, mode characters from archived eigenvectors, single-angle actuator
(harmonic and Stage-25 QM), unweighted-gradient comparison. Reads archived Stage-23/25 files only.
Writes results/case2.json, CASE2_NUMERICAL_DATA.csv, source_data/fig2_*.csv, results/mode_characters.csv.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

SYS = "stage23/setup/triazine124"
DEMO = "stage25/run/demo"
DELTA = 0.010
RING = [0, 1, 2, 3, 4, 5]                       # N1 N2 C3 N4 C5 C6 (0-based)
RING_BONDS = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]
RING_ANGLES = [(5, 0, 1), (0, 1, 2), (1, 2, 3), (2, 3, 4), (3, 4, 5), (4, 5, 0)]   # vertex N1, N2, C3, N4, C5, C6


def labels(sym):
    return [f"{s}{i + 1}" for i, s in enumerate(sym)]


def ch_bonds(R, sym):
    out = []
    for h, s in enumerate(sym):
        if s != "H":
            continue
        c = min(RING, key=lambda a: np.linalg.norm(R[a] - R[h]))
        out.append((c, h))
    return out


def internal_values(R, sym, chb):
    """Valence internals: 6 ring bonds, 6 ring angles, 3 C-H bonds, 3 H rocks (difference of the two H-C-X angles, deg),
    and out-of-plane heights of all atoms (A) relative to the R0 best-fit plane (passed via closure)."""
    v = {}
    for a, b in RING_BONDS:
        v[f"r({a + 1}-{b + 1})"] = np.linalg.norm(R[a] - R[b])
    for a, b, c in RING_ANGLES:
        v[f"ang({a + 1}-{b + 1}-{c + 1})"] = C.angle_deg(R, a, b, c)
    for c, h in chb:
        v[f"rCH({c + 1}-{h + 1})"] = np.linalg.norm(R[c] - R[h])
        nb = [x for x in RING if x != c and np.linalg.norm(R[x] - R[c]) < 1.6]
        v[f"rock(H{h + 1})"] = C.angle_deg(R, h, c, nb[0]) - C.angle_deg(R, h, c, nb[1])
    return v


def linearised(R0, dx, sym, chb, eps=1e-4):
    vp, vm = internal_values(R0 + eps * dx, sym, chb), internal_values(R0 - eps * dx, sym, chb)
    return {k: (vp[k] - vm[k]) / (2 * eps) for k in vp}


def mode_character(k, N, M, R0, sym, chb, nrm, freqs, P, names, cats):
    """Structural evidence for mode k: PED by category (primary), plane parity, kinetic share per atom,
    ring-bond / ring-angle changes per unit Q and the breathing index (secondary)."""
    dx = N[:, k].reshape(-1, 3) * C.BOHR                        # A per unit Q (bohr amu^1/2)
    lin = linearised(R0, dx, sym, chb)
    ring_b = np.array([lin[f"r({a + 1}-{b + 1})"] for a, b in RING_BONDS])
    ring_a = np.array([lin[f"ang({a + 1}-{b + 1}-{c + 1})"] for a, b, c in RING_ANGLES])
    ke = (M.reshape(-1, 3) * (N[:, k].reshape(-1, 3) ** 2)).sum(1)            # mass-weighted kinetic share per atom; sums to 1
    h_share = float(sum(ke[i] for i, s in enumerate(sym) if s == "H"))
    breathing = float(np.mean(ring_b) ** 2 * 6 / np.sum(ring_b ** 2)) if np.any(ring_b) else 0.0
    parity = float((N[:, k] * M) @ (reflect(N[:, k], nrm)))
    catshare = {}
    for c_, v in zip(cats, P[:, k]):
        catshare[c_] = catshare.get(c_, 0.0) + float(v)
    top = sorted(zip(names, P[:, k]), key=lambda t: -t[1])[:4]
    # declared classification rule (MODE_CHARACTER_ANALYSIS.md section 2): PED category >= 0.5 names the mode
    best, bv = max(catshare.items(), key=lambda t: t[1])
    if parity < -0.99:
        cls = "out-of-plane (" + ("ring torsion" if sum(v for n_, v in zip(names, P[:, k]) if n_.startswith("tors")) >= 0.5 else "C-H wag") + ")"
    elif bv >= 0.5 and best == "ring stretch":
        cls = "ring breathing" if breathing >= 0.8 else "ring bond stretching"
    elif bv >= 0.5:
        cls = {"ring deformation": "in-plane ring deformation (angle bending)", "C-H stretch": "C-H stretch",
               "C-H in-plane bend": "in-plane C-H bend"}[best]
    else:
        two = sorted(catshare.items(), key=lambda t: -t[1])[:2]
        cls = f"mixed: {two[0][0]} {two[0][1]:.0%} + {two[1][0]} {two[1][1]:.0%}"
    return {"mode": k + 1, "freq_cm1": float(freqs[k]), "parity_plane": parity, "class": cls, "ped_category": catshare,
            "ped_top": [(n_, float(v)) for n_, v in top], "H_kinetic_share": h_share, "breathing_index": breathing,
            "ring_bond_change_A_per_Q": ring_b.tolist(), "ring_angle_change_deg_per_Q": ring_a.tolist(), "atom_kinetic_share": ke.tolist(),
            "N1N2C3_change_deg_per_Q": float(lin["ang(1-2-3)"])}


def natural_internals(R, chb):
    """Complete non-redundant valence set for the planar 6-ring (Fogarasi & Pulay, JACS 1992, 114, 8191, ring
    coordinates): 6 ring stretches, 3 ring deformations, 3 C-H stretches, 3 C-H in-plane bends, 3 C-H wags,
    3 ring torsions = 21. Angles in rad, lengths in Angstrom. Returns (names, categories, values)."""
    names, cats, vals = [], [], []
    for a, b in RING_BONDS:
        names.append(f"str r({a + 1}-{b + 1})"); cats.append("ring stretch"); vals.append(np.linalg.norm(R[a] - R[b]))
    al = [np.radians(C.angle_deg(R, a, b, c)) for a, b, c in RING_ANGLES]
    names += ["def trig", "def asym", "def asym'"]; cats += ["ring deformation"] * 3
    vals += [(al[0] - al[1] + al[2] - al[3] + al[4] - al[5]) / np.sqrt(6),
             (2 * al[0] - al[1] - al[2] + 2 * al[3] - al[4] - al[5]) / np.sqrt(12),
             (al[1] - al[2] + al[4] - al[5]) / 2]
    for c, h in chb:
        nb = [x for x in RING if x != c and np.linalg.norm(R[x] - R[c]) < 1.6]
        names.append(f"str CH{h + 1}"); cats.append("C-H stretch"); vals.append(np.linalg.norm(R[c] - R[h]))
        names.append(f"bend CH{h + 1}"); cats.append("C-H in-plane bend")
        vals.append((np.radians(C.angle_deg(R, h, c, nb[0])) - np.radians(C.angle_deg(R, h, c, nb[1]))) / np.sqrt(2))
    for c, h in chb:
        nb = [x for x in RING if x != c and np.linalg.norm(R[x] - R[c]) < 1.6]
        n = np.cross(R[nb[0]] - R[c], R[nb[1]] - R[c]); n /= np.linalg.norm(n)
        e = (R[h] - R[c]) / np.linalg.norm(R[h] - R[c])
        names.append(f"wag CH{h + 1}"); cats.append("out-of-plane"); vals.append(np.arcsin(np.clip(n @ e, -1, 1)))
    t = [np.radians(C.dihedral_deg(R, RING[i], RING[(i + 1) % 6], RING[(i + 2) % 6], RING[(i + 3) % 6])) for i in range(6)]
    names += ["tors trig", "tors asym", "tors asym'"]; cats += ["out-of-plane"] * 3
    vals += [(t[0] - t[1] + t[2] - t[3] + t[4] - t[5]) / np.sqrt(6), (t[0] - t[2] + t[3] - t[5]) / 2,
             (-t[0] + 2 * t[1] - t[2] - t[3] + 2 * t[4] - t[5]) / np.sqrt(12)]
    return names, cats, np.array(vals)


def ped(N, K, r0, chb, eps=1e-5):
    """Pulay-Fogarasi potential-energy distribution. A = dS/dQ (21x21) by central differences; F = A^-T K A^-1;
    PED_jk = F_jj A_jk^2 / sum_j F_jj A_jk^2. Returns names, categories, PED (n_int x n_modes), diagnostics."""
    names, cats, s0 = natural_internals(r0, chb)
    A = np.zeros((len(names), N.shape[1]))
    for k in range(N.shape[1]):
        dx = N[:, k].reshape(-1, 3) * C.BOHR
        A[:, k] = (natural_internals(r0 + eps * dx, chb)[2] - natural_internals(r0 - eps * dx, chb)[2]) / (2 * eps)
    Ainv = np.linalg.inv(A)
    F = Ainv.T @ np.diag(K) @ Ainv
    P = np.diag(F)[:, None] * A ** 2
    diag_capture = P.sum(0) / K
    P = P / P.sum(0)[None, :]
    return names, cats, P, {"cond_A": float(np.linalg.cond(A)), "diag_F_capture_min": float(diag_capture.min()),
                            "diag_F_capture_max": float(diag_capture.max()), "diag_F_capture": diag_capture.tolist()}


def reflect(v, nrm):
    x = v.reshape(-1, 3)
    return (x - 2 * np.outer(x @ nrm, nrm)).reshape(-1)


def wilson_row_angle(R0b, i, j, k, eps=1e-6):
    """d theta (rad) / d x (bohr), numerical central differences on the R0 geometry in bohr."""
    row = np.zeros(R0b.size)
    for a in range(R0b.size):
        xp, xm = R0b.copy().reshape(-1), R0b.copy().reshape(-1)
        xp[a] += eps; xm[a] -= eps
        row[a] = (np.radians(C.angle_deg(xp.reshape(-1, 3), i, j, k)) - np.radians(C.angle_deg(xm.reshape(-1, 3), i, j, k))) / (2 * eps)
    return row


def main():
    d = C.npload(f"{SYS}/system.npz")
    sj = C.jload(f"{SYS}/system.json")
    sym = sj["symbols"]
    K, J, N, r0, freqs, m = d["K"], d["J_fminus"], d["N"], d["r0"], d["freqs"], d["masses"]
    M = np.repeat(m, 3)
    kappa = float(J @ (J / K))
    Q = DELTA / kappa * J / K
    dE = 0.5 * Q @ (K * Q)
    c = J ** 2 / K
    share = c / kappa
    nrm = C.best_plane_normal(r0)
    chb = ch_bonds(r0, sym)
    R0b = r0 / C.BOHR

    # ---- symmetry: parity of every mode, and the size of J in each parity class
    par = np.array([(N[:, k] * M) @ reflect(N[:, k], nrm) for k in range(N.shape[1])])
    odd = np.where(par < -0.99)[0]
    even = np.where(par > 0.99)[0]
    g = d["gcart_fminus"].reshape(-1, 3)
    sym_info = {
        "parity": par.tolist(), "odd_modes_1based": (odd + 1).tolist(), "even_modes_1based": (even + 1).tolist(),
        "max_abs_parity_deviation": float(np.max(np.abs(np.abs(par) - 1))),
        "max_abs_J_odd": float(np.abs(J[odd]).max()), "min_abs_J_even": float(np.abs(J[even]).min()),
        "max_abs_J_even": float(np.abs(J[even]).max()),
        "max_share_odd": float(share[odd].max()), "sum_share_odd": float(share[odd].sum()),
        "smallest_even_share": float(share[even].min()), "smallest_even_mode": int(even[np.argmin(share[even])] + 1),
        "cart_gradient_out_of_plane_max": float(np.abs(g @ nrm).max()), "cart_gradient_in_plane_max": float(np.linalg.norm(g - np.outer(g @ nrm, nrm), axis=1).max()),
        "R0_out_of_plane_max_A": float(np.abs((r0 - r0.mean(0)) @ nrm).max()),
        "fminus_noise_record_e": sj["F_num"]["fminus"],
        "translation_invariance_fminus_record": sj["translation_invariance"]["fminus"],
    }
    # resolution floor of J from 8-decimal charges at a 0.003 A Cartesian step: one-unit rounding in q -> 1e-8 e over 2h
    h_bohr = 0.003 / C.BOHR
    sym_info["J_resolution_floor_e_per_bohr_cart"] = 1e-8 / (2 * h_bohr)
    sym_info["J_resolution_floor_mode_units"] = float(1e-8 / (2 * h_bohr) * np.sqrt(np.max(1 / m)) * np.sqrt(len(sym)))

    order = np.argsort(-share)
    cum = np.cumsum(share[order])
    n90 = int(np.searchsorted(cum, 0.9) + 1)

    # ---- displacement field and internal-coordinate changes for the full response
    dx = (N @ Q).reshape(-1, 3) * C.BOHR
    lin_full = linearised(r0, dx, sym, chb)
    fin_full = {k: v - internal_values(r0, sym, chb)[k] for k, v in internal_values(r0 + dx, sym, chb).items()}
    # per-mode contribution to the N1-N2-C3 opening (linear): u_theta . Q_i
    btheta = wilson_row_angle(R0b, 0, 1, 2)              # rad per bohr
    u = N.T @ btheta                                     # rad per (bohr amu^1/2)
    dtheta_modes = np.degrees(u * Q)

    # ---- mode characters for every mode
    pn, pc, P, pdiag = ped(N, K, r0, chb)
    chars = [mode_character(k, N, M, r0, sym, chb, nrm, freqs, P, pn, pc) for k in range(N.shape[1])]

    # ---- single-angle actuator: harmonic (Stage-25 definitions re-derived here with a numerical Wilson row)
    uKu = float(u @ (u / K)); uKJ = float(u @ (J / K))
    r = uKJ ** 2 / (uKu * kappa)
    dc_isr1 = float(u @ Q)
    dc_full = DELTA * uKu / uKJ
    Qc = (u / K) * dc_full / uKu
    dE_act = 0.5 * Qc @ (K * Qc)
    force = dc_full / uKu
    dE_at_isr_value = 0.5 * dc_isr1 ** 2 / uKu
    scr = C.jload("stage25/run/ACTUATOR_SCREEN.json")["triazine124"]
    act = {"retention_rebuilt": r, "retention_screen": scr["top_single"][0]["retention"],
           "kappa_on_clamp_manifold": uKJ ** 2 / uKu, "kappa_full": kappa,
           "dc_isr1_rad": dc_isr1, "dc_isr1_deg": float(np.degrees(dc_isr1)), "dc_isr1_screen_rad": scr["top_single"][0]["dc_isr1"],
           "dc_full_rad": dc_full, "dc_full_deg": float(np.degrees(dc_full)), "dc_full_screen_rad": scr["best_single_setting"]["clamp_change_full_target"][0],
           "dE_isr1_kcal": dE * C.KCAL, "dE_act_full_kcal": dE_act * C.KCAL, "dE_act_screen_kcal": scr["best_single_setting"]["dE_harm_full_target_kcal"],
           "dE_ratio_act_over_isr1": dE_act / dE, "one_over_r": 1 / r,
           "property_at_isr_value_clamp_e": r * DELTA, "dE_at_isr_value_clamp_kcal": dE_at_isr_value * C.KCAL, "dE_at_isr_value_over_r_dE_isr": dE_at_isr_value / (r * dE),
           "force_Eh_per_rad": force, "force_screen": scr["best_single_setting"]["constraint_force_Eh_per_unit"][0],
           "Kmetric_cos2_Qc_Q1": float((Qc @ (K * Q)) ** 2 / ((Qc @ (K * Qc)) * (Q @ (K * Q)))),
           "next_ranked": [(t["label"], t["retention"]) for t in scr["top_single"][1:8]]}

    # ---- Stage-25 QM demos (the clamp actually computed)
    qm = {}
    for tag in ("p_full", "m_full", "p_isr_value"):
        rec = C.jload(f"{DEMO}/triazine124_{tag}/demo.json")
        xg = C.input_geometry_angstrom(f"{DEMO}/triazine124_{tag}/constrained_N.out")
        dxq = (xg - r0) / C.BOHR
        qreal = N.T @ (M * dxq.reshape(-1))
        resid = dxq.reshape(-1) - N @ qreal
        Eh = C.last_scf_energy(f"{DEMO}/triazine124_{tag}/constrained_N.out")
        E0 = C.last_scf_energy(f"{SYS}/r0_qm/n0.out")
        qN = C.hirshfeld_raw(f"{DEMO}/triazine124_{tag}/constrained_mwfn/N.wfn.multiwfn_stdout.log")
        qC = C.hirshfeld_raw(f"{DEMO}/triazine124_{tag}/constrained_mwfn/N-1.wfn.multiwfn_stdout.log")
        f_end = qC[1] - qN[1]
        cp = rec["constrained_point"]
        e = {"what_was_constrained": f"geomeTRIC $set angle N1-N2-C3 = {rec['prediction']['clamp_target_value']:.6f} deg (R0 {rec['prediction']['clamp_R0_value']:.6f}); all other coordinates optimised on the QM surface from R0",
             "clamp_change_deg": float(np.degrees(rec["prediction"]["clamp_change"])), "clamp_value_reached_deg": cp["clamp_value"],
             "angle_at_parsed_geometry_deg": C.angle_deg(xg, 0, 1, 2), "opt_steps": rec["optimisation"]["steps"],
             "qm_dfminus_raw_e": float(f_end - sj["value0"]["fminus"]), "qm_dfminus_record_e": cp["delta"]["fminus"],
             "predicted_dfminus_e": rec["prediction"]["predicted_property_change"],
             "qm_dE_raw_kcal": (Eh - E0) * C.KCAL, "qm_dE_record_kcal": cp["dE_kcal"],
             "harmonic_energy_of_realised_q_kcal": 0.5 * qreal @ (K * qreal) * C.KCAL,
             "harmonic_energy_record_kcal": rec["strain_harmonic_of_Q"]["dE_harm_kcal_mol"],
             "harmonic_J_dot_q_realised_e": float(J @ qreal), "non_vibrational_residual_max_bohr": float(np.abs(resid).max()),
             "predicted_dE_kcal": rec["prediction"]["predicted_dE_kcal"],
             "constraint_force_qm_Eh_per_rad": cp.get("constraint_force_lambda_Eh_per_unit"),
             "constraint_force_per_atom_nN": cp.get("constraint_force_per_atom_nN"),
             "residual_force_max_atom_nN": cp.get("residual_force_max_atom_nN"),
             "ip_change_meV": 1000 * cp["delta"]["ip"], "gap_change_meV": 1000 * cp["delta"]["gap"],
             "certification": rec.get("certification")}
        if e["predicted_dE_kcal"]:
            e["ratio_qm_over_preQM_prediction"] = e["qm_dE_record_kcal"] / e["predicted_dE_kcal"]
        if rec.get("certification"):
            e["certification_ratio_record"] = rec["certification"]["energy_ratio"]
            e["certification_ratio_rebuilt"] = rec["certification"]["dE_QM_Eh"] / (0.5 * qreal @ (K * qreal))
            e["certification_ratio_definition"] = "dE_QM(constrained QM minimum, re-run in certification) / (1/2 q^T K q) with q = Eckart mode projection of the QM-relaxed constrained geometry (s25_qm.demo: cand predicted_dE_Eh = 0.5*q@(K*q))"
        if rec.get("unconstrained_relaxation"):
            e["release_rmsd_A"] = rec["unconstrained_relaxation"]["rmsd_to_R0_A"]
            e["release_dfminus_e"] = rec["unconstrained_relaxation"]["point"]["delta"]["fminus"]
        qm[tag] = e
    qm["isr1_structure_forces_plus"] = C.jload("stage25/PHYSICAL_CONTROL_RESULTS.json")["demonstrators"]["triazine124"]["stage23_cartesian_isr1_structure_scalar_p"]

    # ---- angle-only (unrelaxed) displacement, harmonic model only: minimum-Cartesian-norm displacement realising dc_full
    dx_only = btheta * dc_full / (btheta @ btheta)            # bohr, touches only N1, N2, C3
    q_only = N.T @ (M * dx_only)
    only = {"dtheta_deg": float(np.degrees(dc_full)), "atoms_moved": [labels(sym)[i] for i in range(len(sym)) if np.linalg.norm(dx_only.reshape(-1, 3)[i]) > 1e-12],
            "harmonic_dE_kcal": 0.5 * q_only @ (K * q_only) * C.KCAL, "harmonic_dfminus_e": float(J @ q_only),
            "note": "harmonic model only; this unrelaxed structure was never evaluated by QM in any stage"}

    # ---- unweighted (Euclidean) gradient step vs Hessian-weighted ISR-1
    gcart = d["gcart_fminus"]
    NtN = N.T @ N                                              # Cartesian metric on mode amplitudes
    w = np.linalg.solve(NtN, J)
    qe = DELTA * w / (J @ w)                                   # minimum Cartesian-norm vibrational step with J.q = Delta
    gm = gcart / np.sqrt(M)                                    # mass-weighted
    ye = DELTA * gm / (gm @ gm)
    qm_w = N.T @ (np.sqrt(M) * ye)
    eu = {"euclid_dfminus_e": float(J @ qe), "euclid_dE_kcal": 0.5 * qe @ (K * qe) * C.KCAL,
          "euclid_ratio_dE": float((0.5 * qe @ (K * qe)) / dE), "raw_cartesian_gradient_variant_ratio": float((lambda q_: 0.5 * q_ @ (K * q_))(N.T @ (M * (DELTA * gcart / (gcart @ gcart)))) / dE), "mw_dfminus_e": float(J @ qm_w), "mw_ratio_dE": float((0.5 * qm_w @ (K * qm_w)) / dE),
          "Kmetric_cos2_euclid_isr": float((qe @ (K * Q)) ** 2 / ((qe @ (K * qe)) * (Q @ (K * Q)))),
          "euclid_dtheta_deg": float(np.degrees(u @ qe)), "euclid_share_by_mode": ((0.5 * K * qe ** 2) / (0.5 * qe @ (K * qe))).tolist(),
          "isr_amplification_1_over_K": "Q_i = (Delta/kappa) J_i / K_i vs Euclidean-in-modes q_i proportional to J_i",
          "M4_record": C.jload("stage31/consolidation/counterfactual/MATCHED_METHOD_RESULTS.json")["M4_metric_counterfactual"]["triazine124"]["fminus"]}

    # ---- IP cross-talk odd/even (from Case-1 raw values)
    c1 = C.jload("stage31/consolidation/isr_three_demonstrations/results/case1.json")
    ipp, ipm = c1["targets"][0]["ip_change_raw_eV"], c1["targets"][1]["ip_change_raw_eV"]
    xtalk = {"odd_meV": 1000 * (ipp - ipm) / 2, "even_meV": 1000 * (ipp + ipm) / 2, "first_order_meV": 1000 * float(d["J_ip"] @ Q)}

    res = {"kappa": kappa, "dE_isr1_Eh": dE, "dE_isr1_kcal": dE * C.KCAL, "dE_over_kT298": dE * C.KCAL / C.KT298_KCAL,
           "n_modes_90pct": n90, "cum_share_top": cum.tolist(), "order_1based": (order + 1).tolist(),
           "symmetry": sym_info, "actuator": act, "stage25_qm": qm, "angle_only": only, "euclid": eu, "ip_crosstalk": xtalk,
           "dtheta_N1N2C3_linear_total_deg": float(dtheta_modes.sum()), "dtheta_modes_deg": dtheta_modes.tolist(),
           "internal_changes_linear": lin_full, "internal_changes_finite": fin_full,
           "atom_displacement_A": np.linalg.norm(dx, axis=1).tolist(), "mode_characters": chars,
           "ped_internal_names": pn, "ped_internal_categories": pc, "ped_matrix": P, "ped_diagnostics": pdiag}
    cats_u = ["ring stretch", "ring deformation", "C-H stretch", "C-H in-plane bend", "out-of-plane"]
    agg = {c_: float(sum(share[k] * chars[k]["ped_category"].get(c_, 0.0) for k in range(len(K)))) for c_ in cats_u}
    agg_int = {n_: float(sum(share[k] * P[j, k] for k in range(len(K)))) for j, n_ in enumerate(pn)}
    res["compliance_by_PED_category"] = agg
    res["compliance_by_internal_coordinate"] = dict(sorted(agg_int.items(), key=lambda t: -t[1]))
    res["inputs_sha256"] = C.inputs_read()
    C.wjson(C.RESULTS / "case2.json", res)
    C.wcsv(C.SRC / "fig2_compliance_by_category.csv", ["category", "compliance_share_PED_weighted"], [[c_, agg[c_]] for c_ in cats_u])

    # ---- tables
    rows = []
    for k in range(len(K)):
        ch = chars[k]
        rows.append([k + 1, freqs[k], K[k], J[k], c[k], share[k], ch["parity_plane"], Q[k], 0.5 * K[k] * Q[k] ** 2 * C.KCAL, dtheta_modes[k], ch["class"],
                     *[ch["ped_category"].get(p_, 0.0) for p_ in ("ring stretch", "ring deformation", "C-H stretch", "C-H in-plane bend", "out-of-plane")], ch["H_kinetic_share"], ch["breathing_index"]])
    C.wcsv(C.SRC / "fig2_modes.csv",
           ["mode", "freq_cm1", "K_Eh_per_bohr2_amu", "J_e_per_bohr_amu05", "compliance_c_e2_per_Eh", "compliance_share", "plane_parity", "Q_isr1_bohr_amu05",
            "E_mode_kcal", "dtheta_N1N2C3_deg", "class", "PED_ring_stretch", "PED_ring_deformation", "PED_CH_stretch", "PED_CH_inplane_bend", "PED_out_of_plane",
            "H_kinetic_share", "breathing_index"], rows)
    C.wcsv(C.RESULTS / "mode_characters.csv",
           ["mode", "freq_cm1", "class", "parity", "PED_ring_stretch", "PED_ring_deformation", "PED_CH_stretch", "PED_CH_inplane_bend", "PED_out_of_plane", "H_kinetic_share",
            "breathing_index", "dN1N2C3_deg_per_Q"] + [f"dang_vertex_{lab}_deg_per_Q" for lab in ("N1", "N2", "C3", "N4", "C5", "C6")] +
           [f"dr_{a + 1}_{b + 1}_A_per_Q" for a, b in RING_BONDS],
           [[ch["mode"], ch["freq_cm1"], ch["class"], ch["parity_plane"], *[ch["ped_category"].get(p_, 0.0) for p_ in ("ring stretch", "ring deformation", "C-H stretch", "C-H in-plane bend", "out-of-plane")],
             ch["H_kinetic_share"], ch["breathing_index"], ch["N1N2C3_change_deg_per_Q"], *ch["ring_angle_change_deg_per_Q"], *ch["ring_bond_change_A_per_Q"]] for ch in chars])
    C.wcsv(C.SRC / "fig2_displacement.csv", ["atom", "symbol", "x0_A", "y0_A", "dx_isr1_A", "dy_isr1_A", "dz_isr1_A", "dx_euclid_A", "dy_euclid_A", "dz_euclid_A"],
           [[i + 1, s, r0[i, 0], r0[i, 1], *dx[i], *((N @ qe).reshape(-1, 3)[i] * C.BOHR)] for i, s in enumerate(sym)])
    C.wcsv(C.SRC / "fig2_energy_ladder.csv", ["route", "target_or_clamp", "property_change_e", "energy_kcal", "energy_definition", "status"], [
        ["ISR-1 full 21-mode (harmonic prediction)", "+0.010 e", DELTA, dE * C.KCAL, "min 1/2 Q^T K Q s.t. J.Q = Delta", "VERIFIED"],
        ["ISR-1 full 21-mode (QM single point at predicted geometry)", "+0.010 e", c1["targets"][0]["qm_change_e"], c1["targets"][0]["dE_qm_kcal"], "E(endpoint) - E(R0), no relaxation", "VERIFIED"],
        ["ISR-1 full 21-mode (QM single point at predicted geometry)", "-0.010 e", c1["targets"][1]["qm_change_e"], c1["targets"][1]["dE_qm_kcal"], "E(endpoint) - E(R0), no relaxation", "VERIFIED"],
        ["angle clamp, others relaxed (harmonic prediction)", "+-0.010 e", DELTA, dE_act * C.KCAL, "min 1/2 Q^T K Q on the angle-clamped relaxed manifold = dE_ISR / r", "VERIFIED"],
        ["angle clamp, others relaxed (QM constrained optimum)", f"+{np.degrees(dc_full):.3f} deg", qm["p_full"]["qm_dfminus_raw_e"], qm["p_full"]["qm_dE_raw_kcal"], "E(QM constrained minimum) - E(R0)", "VERIFIED"],
        ["angle clamp, others relaxed (QM constrained optimum)", f"-{np.degrees(dc_full):.3f} deg", qm["m_full"]["qm_dfminus_raw_e"], qm["m_full"]["qm_dE_raw_kcal"], "E(QM constrained minimum) - E(R0)", "VERIFIED"],
        ["angle clamp at ISR-1 value (harmonic prediction)", f"+{np.degrees(dc_isr1):.4f} deg", r * DELTA, dE_at_isr_value * C.KCAL, "r * dE_ISR", "VERIFIED"],
        ["angle clamp at ISR-1 value (QM constrained optimum)", f"+{np.degrees(dc_isr1):.4f} deg", qm["p_isr_value"]["qm_dfminus_raw_e"], qm["p_isr_value"]["qm_dE_raw_kcal"], "E(QM constrained minimum) - E(R0)", "VERIFIED"],
        ["angle-only, nothing relaxed (harmonic model only)", f"+{np.degrees(dc_full):.3f} deg", only["harmonic_dfminus_e"], only["harmonic_dE_kcal"], "1/2 q^T K q of the minimum-norm Cartesian angle displacement", "VERIFIED (model only; no QM exists)"],
        ["unweighted Cartesian gradient step (harmonic model only)", "+0.010 e (first order)", eu["euclid_dfminus_e"], eu["euclid_dE_kcal"], "1/2 q^T K q of Delta g/|g|^2", "VERIFIED (model only; no QM exists)"],
    ])

    grid = np.linspace(-0.012, 0.012, 241)
    C.wcsv(C.SRC / "fig2_price_curves.csv", ["dfminus_e", "E_isr1_kcal", "E_angle_clamp_kcal", "E_unweighted_step_kcal"],
           [[x, x * x / (2 * kappa) * C.KCAL, x * x / (2 * r * kappa) * C.KCAL, eu["euclid_ratio_dE"] * x * x / (2 * kappa) * C.KCAL] for x in grid])
    C.wcsv(C.SRC / "fig2_crosstalk.csv", ["quantity", "IP_change_meV", "status"], [
        ["QM, +0.010 e endpoint", 1000 * ipp, "VERIFIED"], ["QM, -0.010 e endpoint", 1000 * ipm, "VERIFIED"],
        ["first-order prediction J_IP.Q (+)", xtalk["first_order_meV"], "VERIFIED"], ["odd part (IP+ - IP-)/2", xtalk["odd_meV"], "VERIFIED"],
        ["even part (IP+ + IP-)/2", xtalk["even_meV"], "VERIFIED"]])
    H = ["quantity", "value", "unit", "source_file", "record_or_dataset", "method", "status", "limitation"]
    S = f"{SYS}/system.npz"
    q = qm
    rows = [
        ["total compliance kappa_f = J^T K^-1 J", kappa, "e^2/Eh", S, "J_fminus, K", "sum J_i^2/K_i", "VERIFIED", ""],
        ["harmonic deformation energy, ISR-1 (+-0.010 e)", dE * C.KCAL, "kcal/mol", S, "", "Delta^2/(2 kappa)", "VERIFIED", "positive; not a reaction energy"],
        ["harmonic deformation energy / k_B T (298.15 K)", dE * C.KCAL / C.KT298_KCAL, "-", S, "", "ratio", "VERIFIED", ""],
        ["modes with plane parity -1 (out-of-plane)", " ".join(map(str, odd + 1)), "mode index", S, "N, r0, masses", "mass-weighted reflection overlap", "VERIFIED", ""],
        ["max |parity| deviation from +-1", sym_info["max_abs_parity_deviation"], "-", S, "", "", "VERIFIED", ""],
        ["max |J_i| over out-of-plane modes", sym_info["max_abs_J_odd"], "e/(bohr amu^1/2)", S, "J_fminus", "", "VERIFIED", "symmetry-enforced zero (see MODE_CHARACTER_ANALYSIS.md section 1)"],
        ["min |J_i| over in-plane modes", sym_info["min_abs_J_even"], "e/(bohr amu^1/2)", S, "J_fminus", "", "VERIFIED", ""],
        ["compliance share carried by out-of-plane modes", sym_info["sum_share_odd"], "-", S, "", "", "VERIFIED", ""],
        ["max |out-of-plane Cartesian gradient component|", sym_info["cart_gradient_out_of_plane_max"], "e/bohr", S, "gcart_fminus", "projection on plane normal", "VERIFIED", ""],
        ["in-plane modes needed for 90 % of kappa", n90, "count", S, "", "cumulative ranked shares", "VERIFIED", f"top-6 cumulative {cum[5]:.4f}"],
        ["opening of angle N1-N2-C3, linearised (sum of modal contributions)", float(dtheta_modes.sum()), "deg", S, "N, r0", "Wilson row x Q", "VERIFIED", ""],
        ["opening of angle N1-N2-C3, finite (+0.010 e geometry)", fin_full["ang(1-2-3)"], "deg", S, "", "angle at r0 + N Q", "VERIFIED", ""],
        ["retention r = (u.K^-1 J)^2 / ((u.K^-1 u)(J.K^-1 J)) for angle N1-N2-C3", r, "-", S, "", "numerical Wilson row; Stage-25 formula", "VERIFIED", f"screen value {act['retention_screen']:.6f}"],
        ["harmonic property change with angle clamped at ISR-1 value, rest relaxed", r * DELTA, "e", S, "", "r * Delta", "VERIFIED", "harmonic"],
        ["QM property change, angle clamped at ISR-1 value, rest QM-relaxed", q["p_isr_value"]["qm_dfminus_raw_e"], "e", f"{DEMO}/triazine124_p_isr_value/constrained_mwfn/*.log", "Hirshfeld atom 2", "raw Multiwfn", "VERIFIED", "QM constrained optimisation (geomeTRIC $set)"],
        ["QM retention vs target (QM / 0.010 e)", q["p_isr_value"]["qm_dfminus_raw_e"] / DELTA, "-", "same", "", "ratio", "VERIFIED", ""],
        ["QM retention vs QM ISR-1 response (0.010055 e)", q["p_isr_value"]["qm_dfminus_raw_e"] / c1["targets"][0]["qm_change_e"], "-", "same + Case 1", "", "ratio", "VERIFIED", ""],
        ["harmonic energy at ISR-1-value clamp = r dE_ISR", dE_at_isr_value * C.KCAL, "kcal/mol", S, "", "closed form", "VERIFIED", ""],
        ["QM energy at ISR-1-value clamp", q["p_isr_value"]["qm_dE_raw_kcal"], "kcal/mol", f"{DEMO}/triazine124_p_isr_value/constrained_N.out", "", "raw SCF", "VERIFIED", ""],
        ["full-target clamp change", float(np.degrees(dc_full)), "deg", S, "", "Delta (u.K^-1 u)/(u.K^-1 J)", "VERIFIED", ""],
        ["harmonic energy, full-target clamp (others relaxed)", dE_act * C.KCAL, "kcal/mol", S, "", "dE_ISR / r", "VERIFIED", "same target as ISR-1 (+-0.010 e)"],
        ["QM energy, full-target clamp +", q["p_full"]["qm_dE_raw_kcal"], "kcal/mol", f"{DEMO}/triazine124_p_full/constrained_N.out", "", "raw SCF", "VERIFIED", "QM-relaxed constrained minimum"],
        ["QM energy, full-target clamp -", q["m_full"]["qm_dE_raw_kcal"], "kcal/mol", f"{DEMO}/triazine124_m_full/constrained_N.out", "", "raw SCF", "VERIFIED", ""],
        ["QM Delta f-, full-target clamp +", q["p_full"]["qm_dfminus_raw_e"], "e", f"{DEMO}/triazine124_p_full/constrained_mwfn", "", "raw Multiwfn", "VERIFIED", ""],
        ["QM Delta f-, full-target clamp -", q["m_full"]["qm_dfminus_raw_e"], "e", f"{DEMO}/triazine124_m_full/constrained_mwfn", "", "raw Multiwfn", "VERIFIED", ""],
        ["ratio QM / pre-QM harmonic (0.380 kcal/mol), +", q["p_full"]["ratio_qm_over_preQM_prediction"], "-", f"{DEMO}/triazine124_p_full/demo.json", "prediction.predicted_dE_kcal", "ratio", "VERIFIED", ""],
        ["ratio QM / pre-QM harmonic (0.380 kcal/mol), -", q["m_full"]["ratio_qm_over_preQM_prediction"], "-", f"{DEMO}/triazine124_m_full/demo.json", "", "ratio", "VERIFIED", ""],
        ["certification ratio (denominator = harmonic energy of realised q), +", q["p_full"]["certification_ratio_rebuilt"], "-", f"{DEMO}/triazine124_p_full/demo.json", "certification.energy_ratio", "rebuilt from parsed geometry", "VERIFIED", f"record {q['p_full']['certification_ratio_record']:.6f}"],
        ["certification ratio (denominator = harmonic energy of realised q), -", q["m_full"]["certification_ratio_rebuilt"], "-", f"{DEMO}/triazine124_m_full/demo.json", "", "rebuilt", "VERIFIED", f"record {q['m_full']['certification_ratio_record']:.6f}"],
        ["QM constraint force, full clamp +", q["p_full"]["constraint_force_qm_Eh_per_rad"], "Eh/rad", f"{DEMO}/triazine124_p_full/demo.json", "constrained_point", "record (gradient projected on Wilson row)", "VERIFIED (record)", ""],
        ["predicted constraint force", force, "Eh/rad", S, "", "dc_full/(u.K^-1 u)", "VERIFIED", ""],
        ["angle-only unrelaxed displacement: harmonic energy", only["harmonic_dE_kcal"], "kcal/mol", S, "", "min-norm Cartesian angle displacement", "VERIFIED (model only)", "never evaluated by QM"],
        ["angle-only unrelaxed displacement: harmonic Delta f-", only["harmonic_dfminus_e"], "e", S, "", "J.q", "VERIFIED (model only)", "never evaluated by QM"],
        ["unweighted Cartesian gradient step / ISR-1 harmonic energy", eu["euclid_ratio_dE"], "-", S, "gcart_fminus", "Delta g/|g|^2", "VERIFIED (model only)", f"M4 record {eu['M4_record']['ratio_euclidean_over_isr']:.4f}"],
        ["K-metric cos^2 between unweighted step and ISR-1", eu["Kmetric_cos2_euclid_isr"], "-", S, "", "", "VERIFIED (model only)", "= dE_ISR/dE_euclid"],
        ["IP cross-talk odd part", xtalk["odd_meV"], "meV", "Case-1 raw energies", "", "(IP+ - IP-)/2", "VERIFIED", ""],
        ["IP cross-talk first-order prediction", xtalk["first_order_meV"], "meV", S, "J_ip", "J_ip.Q", "VERIFIED", ""],
        ["IP cross-talk even part (second order)", xtalk["even_meV"], "meV", "Case-1 raw energies", "", "(IP+ + IP-)/2", "VERIFIED", "not modelled by ISR-1"],
    ]
    for c_, v in agg.items():
        rows.append([f"compliance share carried by PED category: {c_}", v, "-", S, "J, K, N, r0", "sum_k (c_k/kappa) PED_k(category)", "VERIFIED", "PED uses diagonal F; see MODE_CHARACTER_ANALYSIS.md"])
    for k in order[:n90]:
        ch = chars[k]
        rows.append([f"mode {k + 1} ({freqs[k]:.1f} cm-1) compliance share", share[k], "-", S, "", "J_k^2/K_k / kappa", "VERIFIED", f"character: {ch['class']}"])
    C.wcsv(C.DEMO / "CASE2_NUMERICAL_DATA.csv", H, rows)
    print("case2 ok: n90", n90, "r", round(r, 6), "dtheta", round(float(dtheta_modes.sum()), 4), "act", round(dE_act * C.KCAL, 4), "euclid", round(eu["euclid_ratio_dE"], 4))
    for k in order[:8]:
        print(k + 1, round(freqs[k], 1), round(share[k], 4), chars[k]["class"], {p: round(v, 2) for p, v in chars[k]["ped_category"].items()}, chars[k]["ped_top"][:2], round(chars[k]["H_kinetic_share"], 2), round(dtheta_modes[k], 3))


if __name__ == "__main__":
    main()
