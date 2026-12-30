"""Fig. 5, figs. S2, tables S7-S9: field control in ketosteroid isomerase.

Scope (as in the manuscript): whole-complex MM mechanics with implicit solvent, and a coupled QM/MM
test of the 56-atom pocket with the other 3857 atoms fixed. This is not a whole-protein coupled
QM/MM calculation and not an experimental validation. No normal modes, density grids or
electrostatic potentials are generated here.
"""
import numpy as np

import isr
from isr import transfer as T
from .common import BOHR_A, KJ, read, unit

M = "m07_ksi"
K1 = "KSI_R1_Final_Coupled_Validation/"
FR = "ksi_pocket_field_gradients/"


def run(L):
    r = K1 + "retrieved/results/"
    loc = "Results: How the surrounding protein helps change an active-site field (Coupled pocket energetics); Fig. 5F; fig. S2B-C; table S9"
    X = read(r + "R1_XR1.npz")
    H = read(r + "R1_HESSIAN_xopt.npz")["H_sym"]
    gr = read(r + "R1_FIELD_GRADIENT.npz")
    g = gr["g_pocket_MVcm_per_bohr"].ravel()
    chi = isr.compliance(H, g) / KJ
    an = read(K1 + "analysis/R1_ANALYSIS.json")
    L.add("KSI.chi", M, loc, "coupled pocket susceptibility", chi, "5.00", "(MV/cm)^2/(kJ/mol)", 1, "g^T H^-1 g from archived coupled Hessian and gradient",
          archived=an["C_chi"]["chi_kJ"], archived_rtol=1e-8)
    L.add("KSI.chi_full", M, loc, "coupled pocket susceptibility (SI text)", chi, "4.9986", "(MV/cm)^2/(kJ/mol)", 1, "")
    L.add("KSI.E2", M, loc, "predicted strain for 2 MV/cm (coupled)", 4 / (2 * chi), "0.400", "kJ/mol", 1, "d^2/(2 chi)")
    g2 = read("KSI_HPC_Embedded_ISR_Results/analysis/G2_EMBEDDED_ISR_RESULTS.json")["derived"]
    L.add("KSI.chiMM", M, loc, "MM-Hessian embedded pocket susceptibility", g2["emb"]["chi_POCKET"], "5.81", "(MV/cm)^2/(kJ/mol)", 3, "archived G2 result")
    L.add("KSI.E2MM", M, loc, "predicted strain for 2 MV/cm (MM)", 4 / (2 * g2["emb"]["chi_POCKET"]), "0.344", "kJ/mol", 2, "from archived chi")
    L.add("KSI.rise", M, loc, "rise of predicted strain, MM -> coupled", 100 * (g2["emb"]["chi_POCKET"] / chi - 1), "16", "%", 2, "")
    sys3 = read(K1 + "remote/inputs/G3_SYSTEM.npz")
    ix = sorted(dict(sys3["real"]).values())
    xx = X["X_bohr"]
    d0 = (xx[ix] - sys3["x_bohr"].reshape(-1, 3)[ix]) * BOHR_A
    L.add("KSI.rms", M, loc, "pocket RMS displacement on coupled optimisation", np.sqrt(np.mean(np.sum(d0 ** 2, axis=1))), "0.070", "Angstrom", 2,
          "x_R1 vs x_R over the 56 mobile atoms")
    L.add("KSI.nmob", M, loc, "mobile pocket atoms", len(ix), "56", "", 1, "")
    L.add("KSI.nfix", M, loc, "fixed atoms", len(xx) - len(ix), "3857", "", 1, "")
    y = np.linalg.solve(H, g)
    d = y / (g @ y)
    val = read(r + "R1_VALIDATION_GEOMETRIES.npz")
    assert np.abs(d - val["d"]).max() < 1e-10
    ref = read(r + "sp/xR1.json")
    rec, dev = [], []
    E = {}
    for t in [-2.0, -1.0, -0.5, 0.5, 1.0, 2.0]:
        a = read(r + f"sp/V{t:+.1f}.json")
        f = a["F_emb"] - ref["F_emb"]
        en = (a["E"] - ref["E"]) * KJ
        rec.append(f / t)
        E[t] = en
        dev.append(abs(2 * chi * en / t ** 2 - 1))
    L.add("KSI.rec_lo", M, loc, "lowest recovery of signed targets", 100 * min(rec), "99.5", "%", 2, "fixed-geometry QM/MM single points")
    L.add("KSI.rec_hi", M, loc, "highest recovery of signed targets", 100 * max(rec), "100.4", "%", 2, "")
    L.add("KSI.dev", M, loc, "largest strain deviation from harmonic cost at requested change", 100 * max(dev), "0.8824", "%", 2, "")
    avg = [abs(chi * (E[t] + E[-t]) / t ** 2 - 1) for t in (0.5, 1.0, 2.0)]
    L.add("KSI.devavg", M, loc, "largest deviation after averaging opposite signs", 100 * max(avg), "0.0143", "%", 2, "")
    a2 = read(r + "sp/V+2.0.json")
    L.add("KSI.F0", M, loc, "projected embedded field at x_R1", ref["F_emb"], "-29.406", "MV/cm", 2, "")
    L.add("KSI.F2", M, loc, "projected field at +2 MV/cm geometry", a2["F_emb"], "-27.416", "MV/cm", 2, "")
    L.add("KSI.RT", M, loc, "strain of 2 MV/cm relative to RT at 298 K", (4 / (2 * chi)) / (8.314462618e-3 * 298.15), "0.16", "", 1, "")
    L.add("KSI.rmsF", M, loc, "classical harmonic RMS field fluctuation", isr.observables.thermal_property_rms(chi, 8.314462618e-3 * 298.15), "3.5", "MV/cm", 1,
          "sqrt(RT chi)")
    fdv = an["B_fd_validation"]["rows"]
    L.add("KSI.fd", M, loc, "largest |prediction/FD - 1| over six directions", 100 * max(abs(x["prediction"] / x["D_FD"] - 1) for x in fdv), "<0.1", "%", 2,
          f"{len(fdv)} directions")
    mods = an["E_models"]["models"]
    L.reference("KSI.overlap", M, loc, "MM vs QM/MM displacement overlaps (MM / coupled Hessian)", "0.9784 / 0.9817", "", 3,
                "archived in R1_ANALYSIS.json E_models (model keys " + ",".join(sorted(mods)) + "); not re-derived (requires the MM Hessian)")
    L.reference("KSI.newton", M, loc, "Hessian PD before final Newton step of 0.00055 bohr", "0.00055", "bohr", 3, "archived optimisation gate in R1_ANALYSIS.json")
    # whole-complex MM savings (G2)
    loc2 = "Results: How the surrounding protein helps change an active-site field (Mechanical accommodation beyond the pocket); fig. S2A; table S8"
    for key, pub in [("comp_s", "18.9"), ("emb", "25.3"), ("comp_u", "25.4")]:
        v = g2[key]
        L.add(f"KSI.sav_{key}", M, loc2, f"strain saving on releasing exterior ({key})", 1 - v["chi_POCKET"] / v["chi_FULL"], pub, "%", 2,
              "1 - chi_POCKET/chi_FULL from archived susceptibilities", scale=100, archived=v["saving_FULL_vs_POCKET"], archived_rtol=1e-8)
    L.add("KSI.clamp", M, loc2, "susceptibility reduction on clamping the exterior (enlarged pocket, zeroed exterior field derivatives)",
          100 * g2["emb"]["f_mech_M4_zeroed"], "10.5", "%", 3, "archived G2 value")
    L.add("KSI.clamp_nozero", M, "table S8 notes", "susceptibility loss on clamping before zeroing exterior derivatives",
          100 * g2["emb"]["f_mech_M4"], "16.3", "%", 3, "archived G2 value")
    # data/Fig5E.csv of the authoritative package prints the loss fractions at full double precision
    for cid, key, pub in [("KSI.fig5E.included", "f_mech_M4", "0.16328081780853843"), ("KSI.fig5E.zeroed", "f_mech_M4_zeroed", "0.10521491038563224")]:
        L.add(cid, M, "Fig. 5E; data/Fig5E.csv", f"Fig. 5E loss fraction ({key}) as written in data/Fig5E.csv", g2["emb"][key], pub, "", 3,
              "archived G2 value, compared at 1e-15 absolute (binary64 round trip)", tol=1e-15)
    for key, name, chi_p, sav_p, cost_p in [("comp_s", "screened additive", "5.89", "18.9", "0.340"),
                                            ("comp_u", "unscreened additive", "6.82", "25.41", "0.293"),
                                            ("emb", "embedded", "7.78", "25.31", "0.257")]:
        v = g2[key]
        L.add(f"KSI.S8.{key}.chi", M, "table S8", f"full-complex susceptibility, {name}", v["chi_FULL"], chi_p, "(MV/cm)^2/(kJ/mol)", 3, "archived G2 value")
        L.add(f"KSI.S8.{key}.sav", M, "table S8", f"saving, {name}", 1 - v["chi_POCKET"] / v["chi_FULL"], sav_p, "%", 2, "from archived susceptibilities", scale=100)
        L.add(f"KSI.S8.{key}.cost", M, "table S8", f"full-complex cost of 2 MV/cm, {name}", 4 / (2 * v["chi_FULL"]), cost_p, "kJ/mol", 2, "d^2/(2 chi)",
              archived=v["E_FULL_dF2_kJ"], archived_rtol=1e-6)
    L.add("KSI.S9.chiMM", M, "table S9", "pocket susceptibility, MM mechanics", g2["emb"]["chi_POCKET"], "5.8094", "(MV/cm)^2/(kJ/mol)", 3, "archived G2 value")
    L.add("KSI.S9.chiQM", M, "table S9", "pocket susceptibility, coupled mechanics", chi, "4.9986", "(MV/cm)^2/(kJ/mol)", 1, "recomputed above")
    for a_, mm, qm in [(0.5, "0.0215", "0.0250"), (1.0, "0.0861", "0.1000"), (2.0, "0.3443", "0.4001")]:
        L.add(f"KSI.S9.MM{a_}", M, "table S9", f"MM cost of {a_} MV/cm", a_ ** 2 / (2 * g2["emb"]["chi_POCKET"]), mm, "kJ/mol", 2, "a^2/(2 chi)")
        L.add(f"KSI.S9.QM{a_}", M, "table S9", f"QM/MM cost of {a_} MV/cm", a_ ** 2 / (2 * chi), qm, "kJ/mol", 1, "a^2/(2 chi)")
    L.add("KSI.S9.ratio_lo", M, "table S9 notes", "lowest signed field ratio", min(rec), "0.995", "", 2, "fixed-geometry QM/MM single points")
    L.add("KSI.S9.ratio_hi", M, "table S9 notes", "highest signed field ratio", max(rec), "1.004", "", 2, "")
    sdev = [2 * chi * E[t] / t ** 2 - 1 for t in E]
    L.add("KSI.S9.dev_lo", M, "table S9 notes", "most negative strain deviation", 100 * min(sdev), "-0.8538", "%", 2, "")
    L.add("KSI.S9.dev_hi", M, "table S9 notes", "most positive strain deviation", 100 * max(sdev), "0.8824", "%", 2, "")
    L.add("KSI.S9.avg", M, "table S9 notes", "largest absolute deviation of sign averages", 100 * max(avg), "0.014323", "%", 2, "")
    # gradient transfer (Stage C/D)
    loc3 = "Results: How the surrounding protein helps change an active-site field; Fig. 5D; fig. S2D-E; Eq. 5"
    z = read(FR + "Stage_D_Fresh_Gradient_ISR/data/STAGE_D_ARRAYS.npz")
    a, b = z["g_pocket_arch"].ravel(), z["g_pocket_fresh"].ravel()
    L.add("KSI.cart", M, loc3, "Cartesian cosine of transferred and local pocket gradients", isr.selectivity.cartesian_cosine(a, b), "0.978", "", 1, "")
    L.add("KSI.cartang", M, loc3, "Cartesian angle", np.degrees(np.arccos(isr.selectivity.cartesian_cosine(a, b))), "12", "deg", 1, "", tol=0.5)
    tr = read(FR + "Stage_D_Fresh_Gradient_ISR/data/STAGE_D_RESULTS.json")["transfer"]
    L.add("KSI.cosH_full", M, loc3, "inverse-Hessian cosine, whole complex mobile", tr["p|FULL"]["cos_H"], "0.638", "", 3, "archived Stage D (MM Hessian not released)")
    L.add("KSI.cosH_pocket", M, loc3, "inverse-Hessian cosine, pocket mobile", tr["p|POCKET"]["cos_H"], "0.754", "", 3, "")
    L.add("KSI.angH", M, "Discussion", "inverse-stiffness angle", tr["p|FULL"]["angle_H_deg"], "50", "deg", 3, "", tol=0.5)
    for key, pub in [("FULL", "43"), ("POCKET", "36")]:
        L.add(f"KSI.dchi_{key}", M, loc3, f"reduction of predicted additive-field susceptibility ({key})", -100 * tr[f"t|{key}"]["rel_change"], pub, "%", 3,
              "archived Stage D, total additive field (t)")
    gt = {r_["direction"]: r_ for r_ in read(FR + "Stage_C_Supplementary_H3_CAP/GRADIENT_TRANSFER_SENSITIVITY.csv")}
    for key, pub_obs, pub_pred, pub_f in [("FULL", "2.27923", "4.9013", "46.5"), ("POCKET", "2.89118", "4.9058", "58.9")]:
        o, p_ = float(gt[key]["D_DFT"]), float(gt[key]["D_archived"])
        L.add(f"KSI.slope_{key}", M, loc3, f"measured pocket-field slope ({key})", o, pub_obs, "MV/cm per step", 2, "finite-difference DFT slope")
        L.add(f"KSI.pred_{key}", M, loc3, f"slope predicted with transferred gradient ({key})", p_, pub_pred, "MV/cm per step", 3, "")
        L.add(f"KSI.frac_{key}", M, loc3, f"recovery ({key})", 100 * o / p_, pub_f, "%", 2, "Eq. 5 observed fraction")
        L.add(f"KSI.local_{key}", M, loc3, f"local-gradient slope error ({key})", 100 * abs(float(gt[key]["err_fresh_rel"])), "<0.01", "%", 2, "")
    sE = read(FR + "Stage_E_Fresh_ISR_DFT_Validation/DFT_VALIDATION_RESULTS.csv")
    fr = [float(x["composite_realised_fraction"]) for x in sE]
    L.add("KSI.E_n", M, "Results; table S8", "fixed geometries (Stage E)", len(sE), "16", "", 2, "")
    L.add("KSI.E_lo", M, "Results; table S8", "lowest recovered fraction of additive field", 100 * min(fr), "98.5", "%", 2, "")
    L.add("KSI.E_hi", M, "Results; table S8", "highest recovered fraction", 100 * max(fr), "100.4", "%", 2, "")
    L.reference("KSI.E_mm", M, "Results", "MM energies vs harmonic predictions", "within 3 %", "", 3,
                "MM single-point energies are archived in the Stage-E records (extended data volume); not among the Level-2 inputs")
    sF = read(FR + "Stage_F_Embedding_and_MM_Closure/EMBEDDING_VALIDATION_RESULTS.csv")
    big = [float(x["dF_embedded_total"]) / float(x["dF_composite"]) - 1 for x in sF if abs(float(x["target"])) >= 2]
    L.add("KSI.emb_lo", M, "Results: How the surrounding protein helps change an active-site field (Mechanical accommodation beyond the pocket)", "embedding enlargement of field change (smallest, |target| >= 2)", 100 * min(big), "9.2", "%", 2, "")
    L.add("KSI.emb_hi", M, "Results: How the surrounding protein helps change an active-site field (Mechanical accommodation beyond the pocket)", "embedding enlargement (largest)", 100 * max(big), "12.6", "%", 2, "")
    L.reference("KSI.S7", M, "table S7", "isolated active-site model failed rigid-body, soft-direction and orbital-overlap tests", "excluded", "", 3,
                "closed KSI audit record (extended data volume)")
    # table S7: isolated cluster (v1 repository records)
    cd = "repo:benchmarks/ksi_electrostatics/collective_isr/"
    Hc, gc = read(cd + "inputs/mobile_hessian.npy"), read(cd + "inputs/field_gradient.npy")
    chic = isr.compliance(Hc, gc)
    fs = {r["label"]: r for r in read(cd + "endpoints/final_summary.json")["rows"]}
    L.add("KSI.S7.chi", M, "table S7", "isolated cluster field susceptibility (all mobile)", chic, None, "(MV/cm)^2/Eh", 1, "g^T H^-1 g from v1 arrays",
          archived=fs["tv_unrestricted_-5"]["chi_MVcm2_per_Eh"], archived_rtol=1e-8)
    S7 = [("tv_unrestricted_-5", "-4.8174", "0.5923", "0.5962", True), ("tv_unrestricted_+5", "+5.1161", "0.5925", "0.6082", True),
          ("tv_unrestricted_-10", "-9.1497", "2.3695", "2.4504", True), ("tv_unrestricted_+10", "+10.3348", "2.3699", "2.5454", True),
          ("tv_probe_frozen_-5", "-4.7841", "1.1256", "1.1611", True), ("tv_probe_frozen_+5", "+5.0687", "1.1239", "1.1139", True),
          ("tv_bond_preserving_-5", "-3.2366", "1.5904", "2.2783", False), ("tv_bond_preserving_+5", "+6.3688", "1.5915", "2.1697", False)]
    for lab, f_p, isr_p, dft_p, ok_p in S7:
        r_ = fs[lab]
        t = lab.replace("tv_", "")
        L.add(f"KSI.S7.{t}.F", M, "table S7", f"{t}: DFT field change", r_["actual_delta_field_MVcm"], f_p, "MV/cm", 3, "archived endpoint record")
        L.add(f"KSI.S7.{t}.isr", M, "table S7", f"{t}: ISR cost", r_["predicted_energy_kcal_mol"], isr_p, "kcal/mol", 3,
              "archived prediction (includes the residual reference-gradient term)")
        L.add(f"KSI.S7.{t}.dft", M, "table S7", f"{t}: DFT cost", r_["actual_energy_kcal_mol"], dft_p, "kcal/mol", 3, "archived endpoint record")
        met = abs(r_["field_error_MVcm"]) <= max(1.0, 0.1 * abs(r_["target_MVcm"])) and abs(r_["energy_error_kcal_mol"]) <= 0.2 * r_["predicted_energy_kcal_mol"]
        L.add(f"KSI.S7.{t}.met", M, "table S7", f"{t}: both criteria met (re-applied)", float(met), "1" if ok_p else "0", "", 2,
              "field tolerance max(1, 10% of target); energy tolerance 20%",
              archived=float(r_["classification"] == "FIELD_AND_ENERGY_CRITERIA_MET"), archived_rtol=0)
    L.reference("KSI.exp", M, "Results", "Stark-calibrated field of wild-type KSI", "-144 +/- 6", "MV/cm", 4, "literature (Fried et al., Science 2014); not computed")
