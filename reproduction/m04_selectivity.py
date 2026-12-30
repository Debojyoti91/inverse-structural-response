"""Fig. 4, tables S2B-S2F: cost of widening the frontier gap at fixed vertical IP (BD, VA, MMN).

* Predicted penalties and cosines: recomputed from archived force constants and gradients (class 1).
* Optimised strains, IP shifts and orbital shifts: re-derived from archived optimiser records (class 2).
* Stationary-point classification: the projected Lagrangian Hessian is re-assembled from the archived
  finite-difference blocks and re-diagonalised; the resolution u is recomputed from the matrices
  except for the two step-sensitivity terms, which are read from the archived record (class 2).
"""
import numpy as np

import isr
from isr import selectivity as S
from .common import KCAL, read

M = "m04_selectivity"
FC = "paired_selectivity_constrained_minima/"
SYSP = {"BD": "stage23/setup/butadiene/", "VA": "stage28/phaseB/setup/vinylacetylene/", "MMN": "stage28/phaseB/setup/methylenemalononitrile/"}
PAIRED = {"BD": FC + "06_butadiene/BD_PAIRED_POS/FINAL_ENDPOINT.json", "VA": FC + "05_vinylacetylene/VA_PAIRED_POS/FINAL_ENDPOINT.json",
          "MMN": "ISR_FINAL_QM_SELECTIVITY_VALIDATION/05_MMN_PAIRED_POS/FINAL_ENDPOINT.json"}
PUB = {"BD": dict(c="0.9188", cart="0.9803", Pi="6.42", obs="6.32", exc="1.5", Es="0.093", add="0.494", dip="45.83", dH="8.48", dL="108.48", dM="58.48"),
       "VA": dict(c="0.9559", cart="0.9893", Pi="11.59", obs="10.69", exc="8.4", Es="0.107", add="1.034", dip="46.13", dH="8.21", dL="108.21", dM="58.21"),
       "MMN": dict(Pi="20.75")}


def endpoint(code, route):
    r = read(FC + f"07_endpoint_hessians/{code}_{route}/HESSIAN_RESULT.json")
    m = read(FC + f"07_endpoint_hessians/{code}_{route}/HESSIAN_MATRICES.npz")
    lam = r["lambda_Eh_per_eV"]
    lg, li = (lam[0], lam[1]) if len(lam) == 2 else (lam[0], 0.0)
    HE = 0.5 * (m["HE_raw"] + m["HE_raw"].T)
    HI = 0.5 * (m["HI_raw"] + m["HI_raw"].T)
    HL = S.projected_lagrangian_hessian(HE, [m["HG"], HI], [lg, li])
    w, V = np.linalg.eigh(HL)
    v0 = V[:, 0]
    asym = S.spectral_asymmetry_bound(m["HE_raw"], [m["HI_raw"]], [li])
    ss = r["step_sensitivity"][0]
    gvv = abs(v0 @ (HE - m["HE_val"]) @ v0)
    u = S.curvature_resolution(ss["spread"], ss["assembled_vs_direct_h"], gvv, asym)
    cls = S.classify_constrained_stationary_point(w, u, gates_passed=all(r["gates"].values()))
    return r, m, HL, HE, HI, w, V, u, cls, (lg, li)


def run(L):
    _run(L)
    tables_s2c_s2f(L)


def _run(L):
    loc = "Results: Similar ionization shifts can cost different amounts to suppress; Fig. 4A; table S2B-S2D"
    for code in ["BD", "VA", "MMN"]:
        z = read(SYSP[code] + "system.npz")
        j = read(SYSP[code] + "system.json")
        st = read(SYSP[code] + "r0_state.json")
        K, ga, gb = z["K"], z["J_gap"], z["J_ip"]
        c = S.energy_metric_cosine(K, ga, gb)
        Pi = S.selectivity_penalty(K, ga, gb)
        p = PUB[code]
        L.add(f"SEL.{code}.Pi", M, loc, f"{code} predicted strain ratio (ISR)", Pi, p["Pi"], "", 1, "Eq. 4 from archived K and J")
        if code == "MMN":
            L.add("SEL.MMN.ret", M, "Results: A planar structure releases strain by bending out of plane", "gap susceptibility retained at fixed IP", 100 * (1 - c * c), "4.8", "%", 1, "1 - c^2")
        else:
            L.add(f"SEL.{code}.c", M, loc, f"{code} inverse-stiffness cosine", c, p["c"], "", 1, "Eq. 2")
            cc = S.cartesian_cosine(z["gcart_gap"], z["gcart_ip_analytic"])
            L.add(f"SEL.{code}.cart", M, loc, f"{code} Cartesian cosine of gap and IP gradients", cc, p["cart"], "", 1,
                  "Euclidean cosine of archived Cartesian gradients (analytic IP)")
        E0 = st["E_neutral_Eh"]
        es = endpoint(code, "SCALAR")
        rs, cls_s = es[0], es[8]
        rp, m, HL, HE, HI, w, V, u, cls_p, (lg, li) = endpoint(code, "PAIRED")
        Es = (rs["centre"]["E_final_archived"] - E0) * KCAL
        Ep = (rp["centre"]["E_final_archived"] - E0) * KCAL
        assert rs["centre"]["reproduces_endpoint"] and rp["centre"]["reproduces_endpoint"]
        for route, (r_, cl_) in {"SCALAR": (rs, cls_s), "PAIRED": (rp, cls_p)}.items():
            L.add(f"SEL.{code}.{route}.class_match", M, "table S2C-S2D", f"{code} {route} classification re-derived = archived",
                  float(cl_.classification == r_["classification"]), "1", "", 2,
                  f"re-assembled projected Lagrangian, 3u rule; re-derived {cl_.classification}")
            L.add(f"SEL.{code}.{route}.lmin", M, "table S2C-S2D", f"{code} {route} lowest constrained curvature", cl_.lowest_curvature, None,
                  "Eh/bohr^2", 2, "eigh of re-assembled HL", archived=r_["lambda_min"], archived_rtol=1e-8)
            L.add(f"SEL.{code}.{route}.u", M, "table S2C-S2D", f"{code} {route} curvature resolution u", cl_.resolution, None, "Eh/bohr^2", 2,
                  "max of five estimates (two step terms archived)", archived=r_["lambda_min_uncertainty"], archived_rtol=1e-8)
        if code == "MMN":
            L.add("SEL.MMN.Ep", M, "Results: A planar structure releases strain by bending out of plane", "strain of planar paired structure", Ep, "1.9103", "kcal/mol", 2, "")
            L.add("SEL.MMN.Es", M, "Results: A planar structure releases strain by bending out of plane", "strain at gap-only minimum", Es, "0.1022", "kcal/mol", 2, "")
            L.add("SEL.MMN.bound", M, "Results: A planar structure releases strain by bending out of plane", "upper bound on minimum strain ratio", S.strain_ratio_bound_at_saddle(Ep, Es), "18.685", "", 2, "")
            L.add("SEL.MMN.over", M, "Results: A planar structure releases strain by bending out of plane", "harmonic estimate above bound", 100 * S.strain_ratio_excess(Pi, Ep / Es), "11", "%", 1, "")
            L.add("SEL.MMN.nneg", M, "Results: A planar structure releases strain by bending out of plane", "negative constrained eigenvalues", cls_p.negative_count, "1", "", 2, "")
            L.add("SEL.MMN.lmin", M, "Results; Fig. 4B; table S2F", "MMN lowest projected-Lagrangian eigenvalue", w[0], "-0.00562", "Eh/bohr^2", 2, "")
            L.add("SEL.MMN.u", M, "Results; Fig. 4B; table S2F", "MMN eigenvalue uncertainty", u, "0.00020", "Eh/bohr^2", 2, "")
            t = S.lagrangian_curvature_terms(V[:, 0], HE, [m["HG"], HI], [lg, li])
            L.add("SEL.MMN.kE", M, "Results; Fig. 4B; table S2F", "energy-only curvature along unstable mode", t["energy"], "0.04275", "Eh/bohr^2", 2, "")
            L.add("SEL.MMN.kG", M, "Results; table S2F", "gap term", t["contributions"][0], "0.02686", "Eh/bohr^2", 2, "-lambda_G v^T HG v")
            L.add("SEL.MMN.kI", M, "Results; table S2F", "ionization term", t["contributions"][1], "-0.07523", "Eh/bohr^2", 2, "-lambda_I v^T HI v")
            L.add("SEL.MMN.ksum", M, "table S2F", "sum of terms equals eigenvalue", t["total"] - w[0], "0", "Eh/bohr^2", 2, "identity check", tol=1e-10)
            continue
        L.add(f"SEL.{code}.Es", M, loc, f"{code} gap-only strain", Es, p["Es"], "kcal/mol", 2, "optimiser record")
        L.add(f"SEL.{code}.add", M, loc, f"{code} additional strain at fixed IP", Ep - Es, p["add"], "kcal/mol", 2, "")
        L.add(f"SEL.{code}.obs", M, loc, f"{code} optimised strain ratio", Ep / Es, p["obs"], "", 2, "")
        L.add(f"SEL.{code}.exc", M, loc, f"{code} ISR above optimised ratio", 100 * S.strain_ratio_excess(Pi, Ep / Es), p["exc"], "%", 2, "")
        L.add(f"SEL.{code}.dip", M, loc, f"{code} IP shift for gap alone", 1000 * (rs["centre"]["ip"] - j["value0"]["ip"]), p["dip"], "meV", 2, "")
        fin = read(PAIRED[code])
        f1 = fin["certification"]["path"][-1]["frontier"]
        f0 = st["frontier"]
        dH, dL = 1000 * (f1["e_homo_eV"] - f0["e_homo_eV"]), 1000 * (f1["e_lumo_eV"] - f0["e_lumo_eV"])
        L.add(f"SEL.{code}.dH", M, "Results; Fig. 4D; table S2E", f"{code} HOMO shift at paired minimum", dH, p["dH"], "meV", 2, "")
        L.add(f"SEL.{code}.dL", M, "Results; Fig. 4D; table S2E", f"{code} LUMO shift at paired minimum", dL, p["dL"], "meV", 2, "")
        L.add(f"SEL.{code}.dM", M, "Results; Fig. 4D; table S2E", f"{code} midpoint shift", 0.5 * (dH + dL), p["dM"], "meV", 2, "")
        L.add(f"SEL.{code}.dIP", M, "Results", f"{code} IP change at paired minimum (< 1 ueV)", 1e6 * abs(fin["achieved_delta_eV"]["ip"]), "<1", "ueV", 2, "")

# tables S2C-S2F printed in full (authoritative SI); values read from the released endpoint records and re-assembled Hessians
S2C = {("BD", "SCALAR"): ("0.092863", "99.999952", "45.834674", "2.784", "7.210"), ("BD", "PAIRED"): ("0.586833", "99.999957", "0.000089", "4.968", "11.984"),
       ("VA", "SCALAR"): ("0.106718", "99.999947", "46.126033", "5.253", "12.381"), ("VA", "PAIRED"): ("1.140993", "99.999333", "-0.000302", "6.527", "12.775"),
       ("MMN", "SCALAR"): ("0.102239", "99.999804", "45.267832", "3.610", "8.123"), ("MMN", "PAIRED"): ("1.910281", "100.000773", "0.000509", "11.388", "25.293")}
S2D = {("BD", "SCALAR"): ("23", "0.00291156", "0.00016764", "0"), ("BD", "PAIRED"): ("22", "0.00294679", "0.00015452", "0"),
       ("VA", "SCALAR"): ("17", "0.00548274", "0.00014420", "0"), ("VA", "PAIRED"): ("16", "0.00512297", "0.00012554", "0"),
       ("MMN", "SCALAR"): ("17", "0.00899177", "0.00023868", "0"), ("MMN", "PAIRED"): ("16", "-0.00561954", "0.00020066", "1")}
S2E = {"BD": ("-6.587976", "-1.187517", "-6.579494", "-1.079035", "8.482", "58.482", "108.482"),
       "VA": ("-6.954625", "-1.327045", "-6.946415", "-1.218836", "8.210", "58.209", "108.209"),
       "MMN": ("-8.776627", "-3.237373", "-8.783960", "-3.144706", "-7.333", "42.668", "92.668")}


def tables_s2c_s2f(L):
    for code in ["BD", "VA", "MMN"]:
        j = read(SYSP[code] + "system.json")
        st = read(SYSP[code] + "r0_state.json")
        E0 = st["E_neutral_Eh"]
        for route, lab in (("SCALAR", "gap"), ("PAIRED", "paired")):
            ep = endpoint(code, route)
            r, cls = ep[0], ep[8]
            c = r["centre"]
            pub = S2C[(code, route)]
            tag = f"SEL.S2C.{code}.{lab}"
            L.add(tag + ".E", M, "table S2C", f"{code} {lab}: strain at the curvature centre", (c["E"] - E0) * KCAL, pub[0], "kcal/mol", 2,
                  "centre energy of the endpoint record minus reference energy")
            L.add(tag + ".dgap", M, "table S2C", f"{code} {lab}: gap change", 1000 * (c["gap"] - j["value0"]["gap"]), pub[1], "meV", 2, "")
            L.add(tag + ".dip", M, "table S2C", f"{code} {lab}: IP change", 1000 * (c["ip"] - j["value0"]["ip"]), pub[2], "meV", 2, "")
            L.add(tag + ".rms", M, "table S2C", f"{code} {lab}: RMS Lagrangian gradient", 1e6 * r["kkt_recheck"]["lagr_grad_rms_recomputed"], pub[3],
                  "1e-6 Eh/bohr", 3, "archived KKT re-check (translations and rotations removed)")
            L.add(tag + ".max", M, "table S2C", f"{code} {lab}: largest Lagrangian-gradient component", 1e6 * r["kkt_recheck"]["lagr_grad_max_recomputed"], pub[4],
                  "1e-6 Eh/bohr", 3, "")
            pd = S2D[(code, route)]
            tag = f"SEL.S2D.{code}.{lab}"
            L.add(tag + ".dim", M, "table S2D", f"{code} {lab}: tangent dimension", ep[2].shape[0], pd[0], "", 2, "dimension of the re-assembled projected Lagrangian",
                  archived=r["tangent_dim"], archived_rtol=0)
            L.add(tag + ".lmin", M, "table S2D", f"{code} {lab}: lowest projected-Lagrangian curvature", cls.lowest_curvature, pd[1], "Eh/bohr^2", 2,
                  "eigh of re-assembled HL", archived=r["lambda_min"], archived_rtol=1e-8)
            L.add(tag + ".u", M, "table S2D", f"{code} {lab}: curvature resolution u", cls.resolution, pd[2], "Eh/bohr^2", 2, "five-estimate rule",
                  archived=r["lambda_min_uncertainty"], archived_rtol=1e-8)
            L.add(tag + ".neg", M, "table S2D", f"{code} {lab}: negative projected-Lagrangian eigenvalues", cls.negative_count, pd[3], "", 2, "3u rule")
        f0 = st["frontier"]
        f1 = endpoint(code, "PAIRED")[0]["centre"]["frontier"]
        pe = S2E[code]
        vals = [f0["e_homo_eV"], f0["e_lumo_eV"], f1["e_homo_eV"], f1["e_lumo_eV"], 1000 * (f1["e_homo_eV"] - f0["e_homo_eV"]),
                500 * (f1["e_homo_eV"] - f0["e_homo_eV"] + f1["e_lumo_eV"] - f0["e_lumo_eV"]), 1000 * (f1["e_lumo_eV"] - f0["e_lumo_eV"])]
        for k, (nm, u_), v, pv in zip(range(7), [("H0", "eV"), ("L0", "eV"), ("H1", "eV"), ("L1", "eV"), ("dH", "meV"), ("dM", "meV"), ("dL", "meV")], vals, pe):
            L.add(f"SEL.S2E.{code}.{nm}", M, "table S2E", f"{code}: {nm} (reference 0, paired 1)", v, pv, u_, 2,
                  "reference state record and paired curvature-centre frontier levels; shifts before rounding")
    # table S2F: MMN curvature budget along the unstable mode
    r, m, HL, HE, HI, w, V, u, cls, (lg, li) = endpoint("MMN", "PAIRED")
    t = S.lagrangian_curvature_terms(V[:, 0], HE, [m["HG"], HI], [lg, li])
    v = V[:, 0]
    rows = [("kE", "neutral-energy second derivative", t["energy"], "0.04275339", "Eh/bohr^2"),
            ("dG", "gap second derivative", float(v @ (0.5 * (m["HG"] + m["HG"].T)) @ v), "-0.48596028", "eV/bohr^2"),
            ("lamG", "gap multiplier", lg, "0.05527188", "Eh/eV"),
            ("cG", "gap contribution", t["contributions"][0], "0.02685994", "Eh/bohr^2"),
            ("dI", "IP second derivative", float(v @ HI @ v), "-0.63697008", "eV/bohr^2"),
            ("lamI", "IP multiplier", li, "-0.11811052", "Eh/eV"),
            ("cI", "IP contribution", t["contributions"][1], "-0.07523287", "Eh/bohr^2"),
            ("total", "projected Lagrangian curvature", w[0], "-0.00561954", "Eh/bohr^2")]
    for k, q, val, pv, u_ in rows:
        L.add(f"SEL.S2F.{k}", M, "table S2F", f"MMN unstable mode: {q}", val, pv, u_, 2 if k not in ("lamG", "lamI") else 3,
              "re-assembled from the archived Hessian blocks" if k not in ("lamG", "lamI") else "archived multiplier")
