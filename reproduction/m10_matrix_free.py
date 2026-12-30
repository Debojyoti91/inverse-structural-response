"""Results 'Matrix-free ISR'; table S11; fig. 1A.

(a) The archived linear-algebra prototype is replayed with ``isr.matrix_free.conjugate_gradient`` on the
    archived Hessians and gradients (class 1): matvec counts at each tolerance must equal the archived
    counts exactly. The anthracene case is omitted because its Hessian is parsed from third-party logs.
(b) QM cost comparisons (core-hours, memory, errors) are read from the archived run records (class 3);
    reproducing them requires the PySCF workflow (Level 3).
"""
import numpy as np

from isr.matrix_free import conjugate_gradient, projected_pseudo_inverse, rigid_body_basis
from . import statements
from .common import read

M = "m10_matrix_free"
NB = "literature_and_scaling_benchmarks/"
P4 = NB + "phase4/"
KSI = "KSI_ISR_pilot/run_001/restart_hydrogen_01/post_audit_v2/ksi_isr_final_001/target_verification_001/KSI_ISR_Experimental_Benchmark/inputs/"


def stretch(x, i, j):
    x = x.reshape(-1, 3)
    u = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j])
    b = np.zeros(x.size)
    b[3 * i:3 * i + 3] = u
    b[3 * j:3 * j + 3] = -u
    return b


def cases():
    yield "H2O B3LYP/6-31G* (S1-S0 gap)", read(P4 + "benchmark_B/hessian_fd_graded.npy"), read(P4 + "benchmark_B/x0_bohr.npy"), read(P4 + "benchmark_B/g_gap.npy")
    for sysn in ["CuCOp_b3lypd3zero", "CuCOp_tpssh", "FeCO2p_b3lypd3zero", "FeCO2p_tpssh", "VCOm_b3lypd3zero", "VCOm_tpssh"]:
        p = P4 + f"benchmark_A/{sysn}/"
        try:
            r = read(p + "result.json")
        except Exception:
            continue
        if r.get("status") != "complete":
            continue
        x = read(p + "geometry_bohr.npy")
        yield f"{r['system']} {r['level']} (C-O stretch)", read(p + "hessian_fd_graded.npy"), x, stretch(x, 1, 2)
    for mol in ["1-fluoro-2-butyne", "2-butyne", "2-pentyne"]:
        p = P4 + f"benchmark_C/{mol}/"
        yield f"{mol} M06-2X (global softness S)", read(p + "hessian_fd_graded.npy"), read(p + "x0_bohr.npy"), read(p + "grad_S.npy")
    yield "KSI active-site cluster, 49 mobile atoms (archived mobile Hessian; electric field)", read(KSI + "mobile_hessian.npy"), None, read(KSI + "field_gradient.npy")


def run(L):
    loc = "Results: Computing and reusing a collective response; table S11 (linear-algebra prototype)"
    arch = read(P4 + "matrix_free/RESULT_20261220T051826Z.csv")
    idx = {(r["case"], r["solver"], float(r["tol_rel_residual"])): r for r in arch if r.get("tol_rel_residual")}
    n_ok = n_tot = 0
    ksi_dev, ksi_n = 0, 0
    for name, H, x, g in cases():
        n = len(H)
        Hs = 0.5 * (H + H.T)
        if x is None:
            P = np.eye(n)
            Hpinv = np.linalg.inv(Hs)
        else:
            T = rigid_body_basis(x)
            P = np.eye(n) - T @ T.T
            Hpinv = projected_pseudo_inverse(H, x)
        gp = P @ g
        xd = Hpinv @ gp
        kd = gp @ xd
        diag = np.clip(np.diag(P @ Hs @ P), 1e-3, None)
        for lab, Mp in (("CG", None), ("Jacobi-PCG", diag)):
            res = conjugate_gradient(lambda v: P @ (Hs @ (P @ v)), gp, levels=(1e-2, 1e-4, 1e-6, 1e-8), maxiter=500, preconditioner=Mp, strict=True)
            for tol in (1e-2, 1e-4, 1e-6, 1e-8):
                a = idx.get((name, lab, tol))
                if a is None or tol not in res.snapshots:
                    continue
                s = res.snapshots[tol]
                xk = P @ s.solution
                kerr = abs(gp @ xk - kd) / abs(kd)
                if name.startswith("KSI"):
                    # ill-conditioned 147-dimensional case: late iteration counts depend on BLAS rounding
                    ksi_n += 1
                    ksi_dev = max(ksi_dev, abs(s.iteration - int(a["matvecs"])))
                    continue
                n_tot += 1
                same = s.iteration == int(a["matvecs"])
                close = abs(kerr - float(a["kappa_rel_err"])) <= 1e-6 * max(1.0, abs(float(a["kappa_rel_err"]))) + 1e-12
                n_ok += same and close
    L.add("MF.proto", M, loc, "prototype cases whose matvec counts and kappa errors equal the archive", n_ok, str(n_tot), "", 1,
          "CG / Jacobi-PCG replay on archived Hessians (anthracene excluded)", note=f"{n_tot} case-solver-tolerance combinations compared exactly")
    L.add("MF.proto.ksi", M, loc, "KSI 49-atom cluster: largest deviation of CG matvec count from the archive", ksi_dev, "<3", "matvecs", 1,
          "replay; tolerance +-2 iterations", note=f"{ksi_n} combinations; counts at 1e-6/1e-8 vary by up to 2 iterations between numpy/BLAS builds "
          "(condition number ~1e5); exact in the archival environment (numpy 2.4.6)")
    loc2 = "Results: Computing and reusing a collective response; table S11 (QM scaling)"
    rat3, rat2, dE, err3, err2, exc = [], [], [], [], [], []
    for mol in ["C4H6", "C8H10", "C12H14"]:
        a = read(NB + f"scaling_benchmarks/matrix_free_qm/{mol}/result.json")
        dc = a["dense_reference"]["cost"]["core_h_alloc"]
        lv = {z["level"]: z for z in a["levels_result"]}
        rat3.append(dc / lv[1e-3]["cost"]["core_h_alloc"])
        rat2.append(dc / lv[1e-2]["cost"]["core_h_alloc"])
        Ed = {t["target_meV"]: t["E_def_kcal"] for t in a["dense_reference"]["targets"]}
        for t in lv[1e-3]["targets"]:
            dE.append(abs(t["E_def_kcal"] / Ed[t["target_meV"]] - 1))
        for t in lv[1e-2]["targets"]:
            exc.append(t["E_def_kcal"] / Ed[t["target_meV"]] - 1)
        if mol == "C12H14":
            L.add("MF.C12.dense", M, loc2, "C12H14 dense FD-ISR cost", dc, "6.27", "core-h", 3, "archived run record")
            L.add("MF.C12.mf3", M, loc2, "C12H14 matrix-free cost at 1e-3", lv[1e-3]["cost"]["core_h_alloc"], "1.99", "core-h", 3, "")
            L.add("MF.C12.mf2", M, loc2, "C12H14 matrix-free cost at 1e-2", lv[1e-2]["cost"]["core_h_alloc"], "1.04", "core-h", 3, "")
            L.add("MF.C12.memd", M, loc2, "C12H14 dense peak memory", a["dense_reference"]["peak_rss_MB"] / 1000, "8.1", "GB", 3, "")
            L.add("MF.C12.memmf", M, loc2, "C12H14 matrix-free peak memory", a["peak_rss_MB"] / 1000, "5.2", "GB", 3, "", note="top-level peak_rss_MB of the matrix-free run")
            L.add("MF.C12.err3", M, loc2, "maximum IP error (both methods, 1e-3)",
                  max(abs(t["final_error_meV"]) for t in lv[1e-3]["targets"] + a["dense_reference"]["targets"]), "0.009", "meV", 3, "")
            L.add("MF.C12.err2", M, loc2, "maximum IP error at 1e-2", max(abs(t["final_error_meV"]) for t in lv[1e-2]["targets"]), "0.0315", "meV", 3, "")
    L.add("MF.r3lo", M, loc2, "dense / matrix-free core-hours at 1e-3 (lowest)", min(rat3), "3.0", "", 3, "ratio of archived costs")
    L.add("MF.r3hi", M, loc2, "dense / matrix-free core-hours at 1e-3 (highest)", max(rat3), "3.8", "", 3, "")
    L.add("MF.r2lo", M, loc2, "dense / matrix-free core-hours at 1e-2 (lowest)", min(rat2), "5.2", "", 3, "")
    L.add("MF.r2hi", M, loc2, "dense / matrix-free core-hours at 1e-2 (highest)", max(rat2), "6.0", "", 3, "")
    L.add("MF.dE", M, loc2, "largest relative deformation-energy difference at 1e-3", max(dE), "1.50e-5", "", 3, "table S11 text: 1.50 x 10^-5")
    L.add("MF.exc_lo", M, loc2, "strain excess at 1e-2 (lowest)", 100 * min(exc), "0.2", "%", 3, "", tol=0.05)
    L.add("MF.exc_hi", M, loc2, "strain excess at 1e-2 (highest)", 100 * max(exc), "1.5", "%", 3, "", tol=0.05)
    # Table S11A remaining entries and the repeated-request series (archived run records, class 3)
    R = NB + "scaling_benchmarks/runs/"
    ch = lambda rel: read(R + rel + "/result.json")["cost"]["total"]["core_h_alloc"]
    locA = "Results: Computing and reusing a collective response; table S11A"
    mf8 = {z["level"]: z for z in read(NB + "scaling_benchmarks/matrix_free_qm/C8H10/result.json")["levels_result"]}
    d8 = read(NB + "scaling_benchmarks/matrix_free_qm/C8H10/result.json")
    L.add("MF.C8.dense", M, locA, "C8H10 dense ISR", ch("C8H10/isr"), "1.42", "core-h", 3, "archived run record")
    L.add("MF.C8.mf3", M, locA, "C8H10 matrix-free 1e-3", mf8[1e-3]["cost"]["core_h_alloc"], "0.471", "core-h", 3, "")
    L.add("MF.C8.mf2", M, locA, "C8H10 matrix-free 1e-2", mf8[1e-2]["cost"]["core_h_alloc"], "0.271", "core-h", 3, "")
    L.add("MF.C8.cold", M, locA, "C8H10 constrained optimisation, cold start", ch("C8H10/cco_cold"), "0.348", "core-h", 3, "")
    L.add("MF.C8.coldH", M, locA, "C8H10 constrained optimisation, exact-Hessian start", ch("C8H10/cco_coldH"), "0.430", "core-h", 3, "")
    L.add("MF.C12.cold_main", M, "Results: Computing and reusing a collective response", "C12H14 direct optimisation from the reference", ch("C12H14/cco_cold"), "0.63", "core-h", 3, "")
    L.add("MF.C12.cold_S11", M, locA, "C12H14 constrained optimisation, cold start (table S11A)", ch("C12H14/cco_cold"), "0.630", "core-h", 3, "",
          known_discrepancy="archived run record gives 0.6337 core-h (rounds to 0.634); table S11A prints 0.630, main text 0.63. "
                            "Proposed correction C1: table S11A 0.634 (PROPOSED_MANUSCRIPT_CORRECTIONS)")
    L.add("DS1.S11.D19", M, "Data S1 S11 Performance", "Data S1 'S11 Performance'!D19 as displayed (format 0.000)", ch("C12H14/cco_cold"), "0.630", "core-h", 3,
          "authoritative workbook stores 0.63", known_discrepancy="stored rounded to 0.63; full-precision run value displays 0.634 (corrected derivative, item D1)")
    L.add("DS1.S11.D20", M, "Data S1 S11 Performance", "Data S1 'S11 Performance'!D20 as displayed (format 0.000)", ch("C12H14/cco_coldH"), "1.720", "core-h", 3,
          "authoritative workbook stores 1.72", known_discrepancy="stored rounded to 1.72; full-precision run value 1.71877 displays 1.719 (corrected derivative, item D1)")
    L.add("MF.C12.coldH", M, locA, "C12H14 constrained optimisation, exact-Hessian start", ch("C12H14/cco_coldH"), "1.72", "core-h", 3, "")
    for key, rel, pub in [("rq.isr_same", "C4H6/rq_isr_same_gated", "0.336"), ("rq.cold_same", "C4H6/rq_cco_cold_same", "0.855"),
                          ("rq.warm_same", "C4H6/rq_cco_warm_same", "0.382"), ("rq.isr_mixed", "C4H6/rq_isr_mixed_gated", "0.346"),
                          ("rq.cold_mixed", "C4H6/rq_cco_cold_mixed", "0.524"), ("rq.warm_mixed", "C4H6/rq_cco_warm_mixed", "0.330")]:
        L.add("MF." + key, M, locA + "; Results", f"C4H6 32-request series: {rel.split('/')[1]}", ch(rel), pub, "core-h", 3,
              "archived run record (ISR uses the gated FD Hessian route)")
    locB = "table S11B"
    L.add("MF.C8.memd", M, locB, "C8H10 dense peak memory", d8["dense_reference"]["peak_rss_MB"] / 1000, "5.2", "GB", 3, "")
    L.add("MF.C8.memmf", M, locB, "C8H10 matrix-free peak memory", d8["peak_rss_MB"] / 1000, "2.8", "GB", 3, "")
    L.add("MF.C8.errd", M, locB, "C8H10 dense maximum IP error", max(abs(t["final_error_meV"]) for t in d8["dense_reference"]["targets"]), "0.053", "meV", 3, "")
    L.add("MF.C8.err3", M, locB, "C8H10 matrix-free 1e-3 maximum IP error", max(abs(t["final_error_meV"]) for t in mf8[1e-3]["targets"]), "0.052", "meV", 3, "")
    L.add("MF.C8.err2", M, locB, "C8H10 matrix-free 1e-2 maximum IP error", max(abs(t["final_error_meV"]) for t in mf8[1e-2]["targets"]), "0.068", "meV", 3, "")
    # Table S12: nine matched requests (v1 repository record, re-tallied)
    locS12 = "Results; table S12"
    rows = read("repo:benchmarks/molecular_response/data/audit/cco_denominator_detail.csv")
    isr_ok, sqp_ok, isr_ch, sqp_ch = {}, {}, {}, {}
    for r in rows:
        ok = r["full_certified"] == "True"
        cost = float(r["total_alloc_first_target_incl_setup"] or r["alloc_excl_setup"] or "nan")
        if r["method"].startswith("CCO"):
            sqp_ok[r["challenge"]] = ok
            sqp_ch[r["challenge"]] = cost
        else:
            isr_ok[r["challenge"]] = isr_ok.get(r["challenge"], False) or ok
            if ok or r["challenge"] not in isr_ch:
                isr_ch[r["challenge"]] = cost
    common_ok = [k for k in sqp_ok if sqp_ok[k] and isr_ok[k]]
    L.add("MF.S12.n", M, locS12, "matched requests", len(sqp_ok), "9", "", 2, "re-tallied from archived outcomes")
    L.add("MF.S12.sqp", M, locS12, "requests meeting original criteria, SQP", sum(sqp_ok.values()), "8", "", 2, "")
    L.add("MF.S12.isr", M, locS12, "requests meeting original criteria, ISR (highest order used)", sum(isr_ok.values()), "7", "", 2, "")
    L.add("MF.S12.common", M, locS12, "common successes", len(common_ok), "7", "", 2, "")
    L.add("MF.S12.fewer", M, locS12, "common successes where SQP used fewer allocated core-hours", sum(sqp_ch[k] < isr_ch[k] for k in common_ok), "6", "", 2,
          "original treatment of setup costs")
    for k, pi, ps in [("ethyl_coupled_p", "0.074", "0.087"), ("cyano_methyl_aminyl_coupled_m", "0.339", "0.240"), ("acrylonitrile_coupled_p", "0.521", "0.386"),
                      ("butadiene_coupled_p", "1.131", "0.826"), ("imidazole_coupled_p", "2.975", "1.842"), ("triazine124_coupled_p", "3.024", "2.613"),
                      ("1,2,3-triazine_coupled_p", "1.114", "0.385"), ("ethyloxidanyl_coupled_p", "0.385", "0.228"), ("vinylacetylene_coupled_p", "0.176", "0.290")]:
        tag = k.replace("_coupled_p", "").replace("_coupled_m", "").replace(",", "")
        L.add(f"MF.S12.{tag}.isr", M, "table S12", f"{tag}: ISR allocated core-hours", isr_ch[k], pi, "core-h", 3, "archived accounting")
        L.add(f"MF.S12.{tag}.sqp", M, "table S12", f"{tag}: SQP allocated core-hours", sqp_ch[k], ps, "core-h", 3, "")
    statements.s12_setup_count(L, M, locS12)
    L.reference("MF.S11.sumrule", M, "table S11 notes", "C12H14 analytic-Hessian sum-rule residual; CCO stopping residuals",
                "3.4e-4; (3.8-3.9)e-4; (4.7-5.3)e-5", "", 6, "Level-3 diagnostics in the extended raw records")
