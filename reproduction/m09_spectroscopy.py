"""Table 2, Fig. 2G-H, fig. S3: vibrational structure of the first photoelectron band of butadiene.

The ISR column is recomputed (class 1) from the archived neutral Hessian and analytic IP gradient with
physical isotopic masses: rigid-body-projected normal modes, Huang-Rhys factors, 0 K Poisson sticks and
the windowed first moment. The experimental column derives from a digitised third-party figure
(Holland et al., Phys. Chem. Chem. Phys. 26, 15130 (2024), ESI Fig. S2; article licensed CC BY-NC 4.0) that is NOT redistributed here; its archived extracted values
are listed as literature/experimental references (class 4) and compared with the archived summary.

Interpretation limits carried from the closed verification: the ~85 % ratio is a windowed first-moment
ratio, not the fraction of the complete relaxation energy recovered; the +-0.007 eV is background
sensitivity in one spectrum; the conventions differ (vertical-gradient model vs measured band); the edge
bias is unquantified.
"""
import numpy as np

from isr import spectroscopy as SP
from .common import BOHR_A, read

M = "m09_spectroscopy"
ISO = {"H": 1.00782503223, "C": 12.0}


def projected_modes(H, X_b, m):
    """Independent normal-mode analysis (archived common.projected_modes)."""
    n = len(m)
    sm = np.sqrt(np.repeat(m, 3))
    Hm = H / np.outer(sm, sm)
    X = X_b.reshape(-1, 3)
    Xc = X - (m[:, None] * X).sum(0) / m.sum()
    vecs = []
    for a in range(3):
        t = np.zeros((n, 3))
        t[:, a] = 1.0
        vecs.append((t * np.sqrt(m)[:, None]).ravel())
    for a in range(3):
        e = np.zeros(3)
        e[a] = 1.0
        vecs.append((np.cross(e[None, :], Xc) * np.sqrt(m)[:, None]).ravel())
    U, s, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
    U = U[:, s > 1e-6 * s.max()]
    P = np.eye(3 * n) - U @ U.T
    w, V = np.linalg.eigh(0.5 * (P @ Hm @ P + (P @ Hm @ P).T))
    idx = np.argsort(w)[-(3 * n - U.shape[1]):]
    return SP.frequencies_cm1(w[idx]), w[idx], V[:, idx], sm


def run(L):
    loc = "table S14; Results: Ionization reveals the motion that selectivity suppresses; Fig. 2G-H"
    z = read("stage23/setup/butadiene/system.npz")
    sym = read("stage23/setup/butadiene/system.json")["symbols"]
    m = np.array([ISO[s] for s in sym])
    freqs, K, Lm, sm = projected_modes(z["hessian"], z["r0"] / BOHR_A, m)
    J = Lm.T @ (z["gcart_ip_analytic"] / sm)
    r = SP.mode_relaxation(K, J, freqs)
    arch = read("spectroscopic_benchmarks/derived/POLYENE_IP_RECONSTRUCTION.json")["BD"]
    L.add("PES.nmodes", M, loc, "vibrational modes", len(K), "24", "", 1, "")
    L.add("PES.lam", M, loc, "total relaxation energy (all modes)", r["lambda_total_ev"], None, "eV", 1, "sum J^2/(2K)",
          archived=arch["lambda_total_eV"], archived_rtol=1e-6)
    S = r["huang_rhys"]
    L.add("PES.share18", M, loc, "bond-alternation share of calculated susceptibility", 100 * r["share"][17], "78.5", "%", 1, "mode 18")
    L.add("PES.S18", M, loc, "C=C one-quantum area relative to origin (ISR)", S[17], "0.572", "", 1, "Huang-Rhys factor of mode 18",
          archived=arch["modes"][17]["huang_rhys_S"], archived_rtol=1e-6)
    L.add("PES.S1213", M, loc, "C-C stretch + C-H bend area (ISR, modes 12+13)", S[11] + S[12], "0.140", "", 1, "")
    L.add("PES.S3", M, loc, "C-C-C bend area (ISR, mode 3)", S[2], "0.066", "", 1, "")
    sticks, act = SP.poisson_sticks(r["hbar_omega_ev"], S)
    arch_st = read("spectroscopic_benchmarks/derived/BD_ISR_PREDICTED_FC_STICKS_0K.csv")
    I0 = sticks[0][1]
    mine = np.array([(e, i / I0) for e, i, _ in sticks])
    hit = 0
    for row in arch_st:
        e, rel = float(row["excitation_eV"]), float(row["relative_intensity_origin_1"])
        j = np.argmin(np.abs(mine[:, 0] - e) + np.abs(mine[:, 1] - rel) / max(rel, 1e-12) * 1e-3)
        hit += abs(mine[j, 0] - e) < 2e-6 and abs(mine[j, 1] - rel) <= 1e-5 * max(rel, 1e-300) + 5e-7 * rel + 1e-12
    L.add("PES.sticks", M, "Table 1C; Fig. 2G-H; fig. S3", "archived 0 K sticks reproduced (energy and relative intensity)", hit, str(len(arch_st)), "", 1,
          "Poisson construction vs archived stick list (6 significant digits)")
    summ = read("spectroscopic_benchmarks/derived/BD_PES_EXPERIMENT_VS_ISR.json")["summary"]
    fm = summ["first_moment"]
    win = fm["window_upper_eV_above_E00"]
    pred = SP.stick_first_moment(sticks, win)
    L.add("PES.fm", M, loc, "predicted first moment within the window", pred, "0.141", "eV", 1,
          "0 K Poisson sticks, renormalised inside the window", archived=fm["isr_pred_first_moment_same_window_eV"], archived_rtol=1e-6)
    L.add("PES.win", M, loc, "window upper limit above the fitted origin", win, "0.63", "eV", 3, "archived fit of the digitised spectrum")
    L.add("PES.exp_fm", M, loc, "measured first moment (central)", fm["exp_central_eV"], "0.166", "eV", 4, "archived extraction from the digitised spectrum")
    L.add("PES.exp_fm_hr", M, loc, "measured first moment half-range (background sensitivity)", fm["exp_halfrange_eV"], "0.007", "eV", 4, "")
    L.add("PES.ratio", M, loc, "windowed first-moment ratio (not the fraction of the full relaxation energy)", 100 * pred / fm["exp_central_eV"], "85", "%", 2, "")
    cc = summ["nu4+ (+0.196)"]
    L.add("PES.exp_cc", M, loc, "measured C=C area (overlap-corrected)", cc["exp_S_CC_central_incl_overlap"], "0.58", "", 4, "")
    L.add("PES.exp_cc_hr", M, loc, "measured C=C half-range", cc["exp_S_CC_halfrange_incl_overlap"], "0.08", "", 4, "")
    for key, pub, pub_hr, isr_v, ratio in [("nu6+/nu7+ (+0.155)", "0.35", "0.03", S[11] + S[12], "2.5"), ("nu9+ (+0.060)", "0.19", "0.01", S[2], "2.9")]:
        e = summ[key]
        tag = key.split()[0].replace("/", "_").replace("+", "p")
        L.add(f"PES.exp_{tag}", M, loc, f"measured area {key}", e["exp_area_ratio_central"], pub, "", 4, "")
        L.add(f"PES.exp_{tag}_hr", M, loc, f"measured half-range {key}", e["exp_area_ratio_halfrange"], pub_hr, "", 4, "")
        L.add(f"PES.ratio_{tag}", M, loc, f"measured / predicted area {key}", e["exp_area_ratio_central"] / isr_v, ratio, "", 2, "")
    sh = summ["resolved_fundamentals_share"]
    L.add("PES.sh_exp", M, loc, "energy-weighted C=C share, spectrum", 100 * sh["exp_share_C=C_among_three"], "65", "%", 4, "")
    lam = r["lambda_ev"]
    isr_share = (lam[17] + lam[15]) / (lam[2] + lam[11] + lam[12] + lam[17] + lam[15])
    L.add("PES.sh_isr", M, loc, "energy-weighted C=C share, model", isr_share, "82", "%", 1, "lambda shares (modes 3; 12+13; 16+18)",
          archived=sh["isr_share_C=C_among_three"], archived_rtol=1e-5, scale=100)
    L.reference("PES.trace", M, "fig. S3", "digitised experimental trace", "not redistributed", "", 4,
                "third-party figure (Holland et al., PCCP 26, 15130 (2024), ESI Fig. S2; article CC BY-NC 4.0); extraction instructions in docs/THIRD_PARTY_DATA.md")
    L.reference("PES.edge", M, "Results: Ionization reveals the motion that selectivity suppresses; SI: Relaxation energy and spectral first moments",
                "effect of line shapes and edge treatment on the 85 % first-moment ratio", "unquantified", "", 8,
                "the manuscript states this explicitly; no archived record varies the window (ISR_BUTADIENE_SPECTROSCOPY_FINAL_VERIFICATION/03)")
