"""Table 1, tables S1 and S10, fig. S1: comparisons with five published approaches.

CuCO+ relaxed compliances are recomputed from the archived finite-difference Hessians (class 1;
the analytic Hessian was not used because it failed a numerical check for this metal system).
Matched-response comparisons are re-derived from the archived QM endpoint records (class 2).
Published reference values are literature values (class 4).
"""
import numpy as np

from isr.matrix_free import projected_pseudo_inverse
from .common import read

M = "m08_benchmarks"
NB = "literature_and_scaling_benchmarks/phase4/"
CM_PER_N = 0.529177210903e-8 / 8.2387235038e-8   # (bohr/(Eh/bohr)) -> cm/N


def stretch(x, i, j):
    u = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j])
    b = np.zeros(x.size)
    b[3 * i:3 * i + 3] = u
    b[3 * j:3 * j + 3] = -u
    return b


def run(L):
    loc = "Table 1A-B; Results: Strain and holding force favor different structures; table S1; table S10"
    lit = read("literature_and_scaling_benchmarks/literature_reference_values.csv")
    for m, label, pub_cc, pub_co in [("b3lypd3zero", "B3LYP-D3", "0.7009", "0.0470"), ("tpssh", "TPSSh", "0.5949", "0.0487")]:
        p = NB + f"benchmark_A/CuCOp_{m}/"
        H = read(p + "hessian_fd_graded.npy")
        x = read(p + "geometry_bohr.npy").reshape(-1, 3)
        r = read(p + "result.json")["fd_graded"]["compliance"]["C_cm_per_N"]
        Hp = projected_pseudo_inverse(H, x)
        for key, (i, j), pub in [("MC|MC", (0, 1), pub_cc), ("CO|CO", (1, 2), pub_co)]:
            b = stretch(x, i, j)
            L.add(f"BM.cuco.{m}.{key}", M, loc, f"CuCO+ {label} relaxed compliance {key}", b @ Hp @ b * CM_PER_N, pub, "cm/N", 1,
                  "b^T (P H P)^+ b from archived FD Hessian", archived=r[key]["mp"], archived_rtol=1e-8)
            ref = [z for z in lit if z["system"] == "CuCO+" and z["method"] == label and z["unit"] == "cm/N" and z["value_type"] == "TABULATED"]
        L.reference(f"BM.cuco.{m}.lit", M, loc, f"CuCO+ {label} published compliances (Cu-C; C-O)",
                    "0.701; 0.047" if m == "b3lypd3zero" else "0.598; 0.049", "cm/N", 4, "Borgman et al. (literature_reference_values.csv; tabulated)")
    w = read("spectroscopic_benchmarks/derived/WATER_RECONSTRUCTION.json")["RHF_6-311++G(3df,2pd)"]
    L.add("BM.water.eck", M, loc, "water nuclear-relaxation polarizability, Eckart", w["eckart_iso"], "0.338", "a.u.", 3, "archived reconstruction")
    L.add("BM.water.euc", M, loc, "water nuclear-relaxation polarizability, Cartesian", w["euclid_iso"], "0.3802", "a.u.", 3, "")
    L.reference("BM.water.lit", M, "Table 1A", "published water polarizability, Cartesian projection (Table 1A, published theory)", "0.38", "a.u.", 4,
                "Luis et al. finite-field relaxation as printed in Table 1A (rc.1 carried the unprinted 0.3824)")
    L.reference("BM.water.vc5", M, loc, "ISR vs finite-field relaxation", "within 0.10 %", "", 3, "VC5 validation record (extended data volume)")
    a = read(NB + "benchmarkE_qm_validation/result.json")
    mf, ir = a["methods"]["published_minforce_unchanged"], a["methods"]["isr"]
    L.add("BM.anth.E", M, loc, "anthracene strain ratio ISR / minimum force", ir["E_def_T1_kcal"] / mf["E_def_T1_kcal"], "0.268", "", 2, "QM T1 energies")
    L.add("BM.anth.F", M, loc, "anthracene holding-force ratio", ir["QM_F_cart_nN"] / mf["QM_F_cart_nN"], "1.44", "", 2, "")
    L.add("BM.anth.Eisr", M, loc, "ISR strain on T1 surface", ir["E_def_T1_kcal"], "0.3862", "kcal/mol", 2, "")
    L.add("BM.anth.Emf", M, loc, "minimum-force strain on T1 surface", mf["E_def_T1_kcal"], "1.4401", "kcal/mol", 2, "")
    L.add("BM.anth.Fisr", M, loc, "ISR holding force", ir["QM_F_cart_nN"], "2.744", "nN", 2, "")
    L.add("BM.anth.Fmf", M, loc, "minimum-force holding force", mf["QM_F_cart_nN"], "1.900", "nN", 2, "")
    L.add("BM.anth.dxisr", M, loc, "largest atomic displacement, ISR", ir["max_atom_disp_A"], "0.0105", "Angstrom", 2, "")
    L.add("BM.anth.dxmf", M, loc, "largest atomic displacement, minimum force", mf["max_atom_disp_A"], "0.0484", "Angstrom", 2, "")
    L.add("BM.anth.mm0", M, loc, "S-T resonance mismatch at T1 minimum", a["control"]["dEres_kcal"], "-4.3009", "kcal/mol", 2, "")
    L.add("BM.anth.mmmf", M, loc, "mismatch at published geometry", mf["final"]["dEres_kcal"], "+0.0004", "kcal/mol", 2, "")
    L.add("BM.anth.mmisr", M, loc, "mismatch at ISR geometry", ir["final"]["dEres_kcal"], "+0.0017", "kcal/mol", 2, "")
    e = read(NB + "benchmarkE/RESULT_20261220T051652Z.json")["solutions_target_0"]
    L.add("BM.anth.Epred", M, loc, "triplet-Hessian prediction of ISR strain", e["isr_min_energy"]["E_def_T1_model_kcal"], "0.3819", "kcal/mol", 3, "archived model value")
    b = read(NB + "benchmark_B/result.json")
    for k, pe, pf in [("LGMF_pos", "0.81", "1.03"), ("LGMF_neg", "0.48", "1.13")]:
        i_, p_ = b["isr"][k]["endpoint_2"], b["published_geometries_new_evaluation"][k]
        L.add(f"BM.water.{k}.E", M, loc, f"water gap {k} strain ratio ISR / LGMF", i_["E_def_kcal"] / p_["E_def_kcal_vs_pubS0"], pe, "", 2, "QM endpoints")
        L.add(f"BM.water.{k}.F", M, loc, f"water gap {k} force ratio", i_["F_projected_nN"] / p_["F_projected_nN"], pf, "", 2, "")
    soft = read(NB + "is_eval_20261222T113030Z/T17_IS_matched_softness.csv")
    for phi, pub in [("20", "0.35"), ("30", "0.54")]:
        r_ = [z for z in soft if z["molecule"] == "1-fluoro-2-butyne" and z["phi_ref"] == phi][0]
        L.add(f"BM.soft.{phi}", M, loc, f"1-fluoro-2-butyne strain ratio ISR / CoGEF at {phi} deg", float(r_["E_ratio_ISR/CoGEF"]), pub, "", 3, "archived T17 table")
        L.add(f"BM.softF.{phi}", M, loc, f"distributed / pair force ratio at {phi} deg", float(r_["F_ratio_ISR/CoGEF"]), {"20": "4.3", "30": "5.2"}[phi], "", 3, "")
    for mol in ("2-pentyne", "2-butyne"):
        rows_ = [z for z in soft if z["molecule"] == mol and z["definition"].startswith("IS6c") and z["E_ratio_ISR/CoGEF"]]
        pubs = {"2-pentyne": {"20": ("0.28", "3.9"), "30": ("0.57", "5.5")}, "2-butyne": {"20": ("0.38", "5.1"), "30": ("1.14", "8.6")}}[mol]
        for phi in ("20", "30"):
            sel = [z for z in rows_ if z["phi_ref"] == phi]
            for k, z in enumerate(sel):
                L.add(f"BM.IS6c.{mol}.{phi}.{k}.E", M, "table S10", f"{mol} strain ratio ISR / CoGEF at {phi} deg, lowest stable states", float(z["E_ratio_ISR/CoGEF"]),
                      pubs[phi][0], "", 3, "archived T17 table (IS6c sensitivity)", note=f"{len(sel)} archived IS6c row(s) for this angle")
                L.add(f"BM.IS6c.{mol}.{phi}.{k}.F", M, "table S10", f"{mol} force ratio at {phi} deg, lowest stable states", float(z["F_ratio_ISR/CoGEF"]),
                      pubs[phi][1], "", 3, "archived T17 table (IS6c sensitivity)")
    L.reference("BM.alkyne", M, "Results; table S10", "C#C stretch share of strain (39-48 %); 2-butyne ISR cost +14 % at 30 deg", "39 to 48 %; 14 %", "", 3,
                "archived IS evaluation (extended data volume)")
    L.reference("BM.lgmfread", M, "table S10", "two of four LGMF reference values within curve-reading uncertainty", "2 of 4", "", 4, "digitised literature curves")
    for item, val, note in [("CuCO+ harmonic C-O frequency, TPSSh / B3LYP-D3(0)", "2273 / 2312", "archived frequencies (CUCO_RECONSTRUCTION.json)"),
                            ("CuCO+ fundamental in solid neon", "2234.4", "literature (Zhou & Andrews)"),
                            ("water bisector share from IR intensities", "89.3", "literature-derived"),
                            ("water bisector share RHF / B3LYP", "86.25 / 95.2", "archived reconstruction"),
                            ("water spectroscopic vibrational polarizability", "0.280 +/- 0.004", "literature (300 K)")]:
        L.reference("BM.spec." + item.split()[0] + str(len(val)), M, "Table 1C; Fig. 2E-F; table S13", item, val, "", 4 if "literature" in note else 3, note)
    cu = read("spectroscopic_benchmarks/derived/CUCO_RECONSTRUCTION.json")
    L.add("BM.cuco.freqB3", M, "Table 1C; Fig. 2E; table S13", "CuCO+ B3LYP-D3(0) harmonic C-O frequency", cu["cuco_b3lyp"]["archived_hessian_freq_cm1"], "2312", "cm-1", 3, "")
    L.add("BM.water.bisRHF", M, "Table 1C; Fig. 2F; table S13", "RHF Eckart bisector share", 100 * w["bisector_share_eckart"], "86.25", "%", 3, "")
