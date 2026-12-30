"""Results 'Nonlinear ISR identifies a lower-strain torsion'; table S6.

Uses the v1 repository data (benchmarks/nonlinear_response, source_data/Figure4), which are
byte-preserved campaign records. The generalized spectrum, quadratic-constraint roots and pole rule
are recomputed with ``isr.second_order`` (class 1/2); QM closures and strains are archived (class 3).
No claim is made that second-order ISR predicted the MMN instability.
"""
import numpy as np

from isr import diagnostics
from isr import second_order as S2
from isr.units import HARTREE_TO_EV
from .common import read

M = "m06_nonlinear"
D = "repo:benchmarks/nonlinear_response/data/methylaminyl/"
F = "repo:source_data/Figure4/"


def run(L):
    loc = "Results: A torsion with little linear response; table S6"
    K, b, W = read(D + "K_modes.npy"), read(D + "b_omega_modes.npy"), read(D + "W_omega_modes.npy")
    freqs = [float(r["frequency_cm-1"]) for r in read(D + "frequencies_cm-1.csv")]
    w = b * b / K
    i_t = int(np.argmin(np.abs(np.array(freqs) - 257)))
    L.add("NL.tfreq", M, loc, "C-N torsion frequency", freqs[i_t], "257", "cm-1", 3, "archived frequency table")
    L.add("NL.tshare", M, loc, "torsion share of first-order susceptibility", 100 * w[i_t] / w.sum(), "0.07", "%", 1, "b^2/K")
    r = np.abs(np.diag(W) / K)
    a = np.sort(r)[::-1]
    L.add("NL.ratio", M, loc, "largest |W_ii/K_i| relative to next (torsion)", a[0] / a[1], "4.7", "", 1,
          "diagonal electronic curvature over stiffness per normal mode", note=f"largest is mode {int(np.argmax(r)) + 1} (the torsion)")
    for tag, t in (("m005", -0.05), ("p005", 0.05)):
        an = S2.second_order_analysis(K, W, b, t / HARTREE_TO_EV)
        q = read(D + f"targets/quadratic_{tag}.json")
        pr = an.production_root()
        L.add(f"NL.root.{tag}", M, loc, f"selected quadratic-constraint multiplier ({t:+.2f} eV)", pr.multiplier, None, "", 1,
              "second_order_analysis production root", archived=float(q["lambda"]), archived_rtol=1e-9)
    ep = read(F + "fig3_endpoints.csv")
    g = lambda t, m_: [r for r in ep if float(r["target_eV"]) == t and r["method"] == m_][0]
    L.add("NL.isr1tor", M, loc, "first-order methyl rotation (magnitude, - target)", abs(float(g(-0.05, "ISR-1")["mean_methyl_torsion_change_deg"])), "2", "deg", 3,
          "archived endpoint record", tol=0.5)
    for t, pub in [(-0.05, "0.3549"), (0.05, "1.8384")]:
        L.add(f"NL.isr1cl{t}", M, loc, f"first-order QM closure ({t:+.2f} eV) within 2 meV", float(g(t, "ISR-1")["qm_closure_meV"]), "<2", "meV", 3, "")
    L.add("NL.isr2tor_m", M, loc, "second-order rotation (- target)", abs(float(g(-0.05, "ISR-2")["mean_methyl_torsion_change_deg"])), "30.2", "deg", 3, "")
    L.add("NL.isr2tor_p", M, loc, "second-order rotation (+ target)", abs(float(g(0.05, "ISR-2")["mean_methyl_torsion_change_deg"])), "39.7", "deg", 3, "")
    L.add("NL.isr2err_m", M, loc, "second-order target error (- target)", float(g(-0.05, "ISR-2")["qm_closure_meV"]), "11.41", "meV", 3, "")
    L.add("NL.isr2err_p", M, loc, "second-order target error (+ target)", float(g(0.05, "ISR-2")["qm_closure_meV"]), "44.23", "meV", 3, "")
    c = g(-0.05, "nonlinear constrained QM")
    L.add("NL.opt_tor", M, loc, "constrained-optimisation methyl rotation", float(c["mean_methyl_torsion_change_deg"]), "60.4", "deg", 3, "")
    e1, e2 = float(g(-0.05, "ISR-1")["qm_energy_kcal"]), float(c["qm_energy_kcal"])
    L.add("NL.E1", M, loc, "deformation energy, first-order structure", e1, "3.993", "kcal/mol", 3, "")
    L.add("NL.E2", M, loc, "deformation energy, optimised structure", e2, "1.697", "kcal/mol", 3, "")
    # table S6 cells not printed in the main text
    for t, m_, col, pub, u_ in [(-0.05, "ISR-1", "qm_closure_meV", "0.35", "meV"), (-0.05, "ISR-1", "mean_methyl_torsion_change_deg", "2.2", "deg"),
                                (-0.05, "ISR-2", "qm_energy_kcal", "4.857", "kcal/mol"), (-0.05, "nonlinear constrained QM", "qm_closure_meV", "0.00", "meV"),
                                (0.05, "ISR-1", "qm_closure_meV", "1.84", "meV"), (0.05, "ISR-1", "qm_energy_kcal", "3.895", "kcal/mol"),
                                (0.05, "ISR-1", "mean_methyl_torsion_change_deg", "1.9", "deg"), (0.05, "ISR-2", "qm_energy_kcal", "11.105", "kcal/mol"),
                                (0.05, "nonlinear constrained QM", "qm_closure_meV", "0.00", "meV"), (0.05, "nonlinear constrained QM", "qm_energy_kcal", "3.497", "kcal/mol"),
                                (0.05, "nonlinear constrained QM", "mean_methyl_torsion_change_deg", "0.5", "deg")]:
        r_ = g(t, m_)
        L.add(f"NL.S6.{'m' if t < 0 else 'p'}.{m_.split()[0]}.{col.split('_')[1]}", M, "table S6", f"{m_} ({t:+.2f} eV): {col}", abs(float(r_[col])), pub, u_, 3,
              "archived endpoint record (magnitudes as printed)")
    L.add("NL.Eratio", M, loc, "optimised / first-order cost", 100 * e2 / e1, "42.5", "%", 3, "ratio of archived energies")
    rows = read(F + "fig3_pole_rule.csv")
    flags, failed, noroot = [], [], 0
    for r in rows:
        try:
            vals = [float(r[k]) for k in ("pole_margin", "condition_number", "q2_over_q1")]
        except (KeyError, ValueError):
            noroot += 1
            continue
        if not all(np.isfinite(vals)):
            noroot += 1
            continue
        flags.append(diagnostics.pole_locality_rule(*vals).unsafe)
        failed.append(r["outcome"].lower() != "pass")
    cc = diagnostics.confusion_counts(flags, failed)
    L.add("NL.n", M, loc, "additional signed requests in radicals", len(rows), "16", "", 2, "")
    L.add("NL.real", M, loc, "requests with a real quadratic root", len(rows) - noroot, "15", "", 2, "")
    L.add("NL.TP", M, loc, "failures flagged by the diagnostic", cc["TP"], "6", "", 2, "predefined pole/conditioning/size rule re-applied")
    L.add("NL.fail", M, loc, "predictions outside the criteria", cc["TP"] + cc["FN"], "9", "", 2, "")
    L.add("NL.TN", M, loc, "successes left unflagged", cc["TN"], "5", "", 2, "")
    L.add("NL.succ", M, loc, "successful predictions", cc["TN"] + cc["FP"], "6", "", 2, "")
