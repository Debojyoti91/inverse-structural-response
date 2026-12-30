"""Fig. 2A-D, tables S3-S4: electron redistribution at N2 of 1,2,4-triazine.

ISR quantities are recomputed from the archived normal modes, force constants and Fukui-gradient
(class 1). DFT outcomes are re-derived from the archived PySCF and Multiwfn output files by parsing
the final SCF energies and Hirshfeld charges (class 2), and checked against the campaign records.
"""
import re

import numpy as np

import isr
from . import statements
from .common import BOHR_A, EV, KCAL, read, unit

M = "m02_triazine"
SYS = "stage23/setup/triazine124/"


def angle_gradient(x, i, c, k):
    """Gradient (rad/bohr) of the angle i-c-k at Cartesian x (bohr)."""
    u, v = x[i] - x[c], x[k] - x[c]
    co = unit(u) @ unit(v)
    B = np.zeros_like(x)
    s = np.sqrt(1 - co ** 2)
    B[i] = (co * unit(u) - unit(v)) / np.linalg.norm(u) / s
    B[k] = (co * unit(v) - unit(u)) / np.linalg.norm(v) / s
    B[c] = -B[i] - B[k]
    return B.ravel()


def scf_energy(rel):
    return float(re.findall(r"converged SCF energy =\s*([-\d.]+)", read(rel))[-1])


def hirshfeld_n2(rel):
    return float(re.findall(r"Hirshfeld charge of atom\s+2\(N *\) is\s+([-\d.]+)", read(rel))[-1])


def fukui(mwfn_dir):
    return hirshfeld_n2(mwfn_dir + "/N-1.wfn.multiwfn_stdout.log") - hirshfeld_n2(mwfn_dir + "/N.wfn.multiwfn_stdout.log")


def run(L):
    z = read(SYS + "system.npz")
    j = read(SYS + "system.json")
    K, g, N, x = z["K"], z["J_fminus"], z["N"], z["r0"]
    freqs = z["freqs"]
    loc = "Results: Directing charge redistribution with one angle; Fig. 2B"
    chi = isr.compliance(K, g)
    w = g * g / K
    order = np.argsort(-w)
    L.add("TRZ.f0", M, "Results", "Hirshfeld f- at N2 (reference)", j["value0"]["fminus"], "0.19322", "e", 3,
          "archived reference value (system.json)", note="reference Fukui value is an archived SCF result")
    L.add("TRZ.nvib", M, loc, "number of vibrations", len(K), "21", "", 1, "count of archived normal modes")
    zero = np.abs(g) < 1e-6 * np.abs(g).max()
    L.add("TRZ.oop", M, loc, "modes with vanishing derivative (out of plane)", int(zero.sum()), "6", "", 1, "|J_i| < 1e-6 max|J|")
    f_zero = sorted(freqs[zero])
    L.add("TRZ.oop1", M, loc, "lowest out-of-plane frequency", f_zero[0], "319.6", "cm-1", 1, "archived frequencies")
    L.add("TRZ.oop2", M, loc, "second out-of-plane frequency", f_zero[1], "385.4", "cm-1", 1, "archived frequencies")
    L.add("TRZ.top6", M, "Fig. 2B caption; Results", "share of chi carried by six modes", 100 * w[order[:6]].sum() / chi, "90.0", "%", 1,
          "sum of six largest J^2/K over chi")
    L.add("TRZ.m635f", M, "Results; Fig. 2B", "frequency of leading mode", freqs[order[0]], "635", "cm-1", 1, "")
    L.add("TRZ.m635", M, "Results; Fig. 2B", "share of leading ring deformation", 100 * w[order[0]] / chi, "28.7", "%", 1, "J^2/K/chi")
    L.add("TRZ.m1601f", M, "Results; Fig. 2B", "frequency of second mode", freqs[order[1]], "1601", "cm-1", 1, "")
    L.add("TRZ.m1601", M, "Results; Fig. 2B", "share of 1601 cm-1 stretch", 100 * w[order[1]] / chi, "20.4", "%", 1, "J^2/K/chi")
    statements.ped_shares(L, M, "SI: From modes to the N1-N2-C3 angle")
    d = 0.010
    q = d * g / K / chi
    xb = x / BOHR_A
    dx = (N @ q).reshape(-1, 3) * BOHR_A
    E_star = d * d / (2 * chi) * KCAL
    L.add("TRZ.Estar", M, "Results; Fig. 2D; table S4", "minimum harmonic strain for +0.010 e", E_star, "0.3023", "kcal/mol", 1, "d^2/(2 chi)")
    hN2 = angle_gradient(xb, 0, 1, 2) @ N
    hN1 = angle_gradient(xb, 5, 0, 1) @ N
    L.add("TRZ.angN2", M, "Results; Fig. 2A", "opening of N1-N2-C3 in collective motion", np.degrees(hN2 @ q), "2.038", "deg", 1, "B-matrix angle derivative")
    L.add("TRZ.angN1", M, "Results; Fig. 2A", "change of angle at N1", np.degrees(hN1 @ q), "-1.696", "deg", 1, "C6-N1-N2 angle derivative")
    L.add("TRZ.N2move", M, "Results", "largest atomic displacement (N2)", np.linalg.norm(dx, axis=1).max(), "0.0187", "Angstrom", 1, "")
    xn = x + dx
    sym = j["symbols"]
    bonds = [(a, b) for a in range(len(sym)) for b in range(a + 1, len(sym)) if sym[a] != "H" and sym[b] != "H" and np.linalg.norm(x[a] - x[b]) < 1.6]
    L.add("TRZ.bond", M, "Results", "largest ring-bond change", max(abs(np.linalg.norm(xn[a] - xn[b]) - np.linalg.norm(x[a] - x[b])) for a, b in bonds),
          "0.0063", "Angstrom", 1, "finite displaced geometry")
    ret = isr.selectivity.energy_metric_cosine(K, hN2, g) ** 2
    L.add("TRZ.ret", M, "Results; Fig. 2C", "predicted retention of the N2 angle", 100 * ret, "79.6", "%", 1, "Eq. 3, r = c(b,g)^2")
    L.add("TRZ.ang2561", M, "Results; Fig. 2D", "recalibrated angle opening", np.degrees(hN2 @ q) / ret, "2.561", "deg", 1, "opening / r")
    L.add("TRZ.Eangle", M, "Results; Fig. 2D; table S4", "predicted strain through the angle", E_star / ret, "0.380", "kcal/mol", 1, "Eq. 3")
    # shortest Cartesian displacement in the orthonormal active frame
    gcm = np.linalg.pinv(N).T @ g
    Q, _ = np.linalg.qr(N)
    gq, Hq = Q.T @ gcm, Q.T @ z["hessian"] @ Q
    ratio = isr.observables.shortest_cartesian_strain_ratio(Hq, gq)
    L.add("TRZ.short", M, "Results; supplementary text", "strain of shortest Cartesian displacement", ratio * E_star, "0.4285", "kcal/mol", 1,
          "(g^T H g)(g^T H^-1 g)/(g^T g)^2 times E*, orthonormal active frame")
    statements.shortest_route_survey(L, M, "Results: Strain and holding force favor different structures; SI: Energy, displacement and force")
    # DFT at the collective geometries (class 2): parse archived outputs
    ref = "stage23/setup/triazine124/r0_qm/"
    E0 = scf_energy(ref + "n0.out")
    f0 = fukui(ref + "mwfn_r0")
    ip0 = j["value0"]["ip"]
    dip = {}
    for s, tag in [(1, "p"), (-1, "m")]:
        a = f"stage23/run/challenges/triazine124_scalar_{tag}/isr1/qm/"
        En, Ec = scf_energy(a + "s1.00_N.out"), scf_energy(a + "s1.00_Nm1.out")
        df = fukui(a + "s1.00_mwfn") - f0
        dip[s] = (Ec - En) * EV - ip0
        L.add(f"TRZ.df{tag}", M, "Results; table S3", f"DFT change at N2 for {s * 0.010:+.3f} e", df, {1: "+0.010055", -1: "-0.009843"}[s],
              "e", 2, "Hirshfeld (N-1) - (N) from archived Multiwfn logs")
        L.add(f"TRZ.dE{tag}", M, "Results; table S3", f"DFT deformation energy {tag}", (En - E0) * KCAL, "0.3023" if s > 0 else "0.3022", "kcal/mol", 2,
              "final SCF energies from archived PySCF outputs")
        L.add(f"TRZ.harmerr{tag}", M, "Results; table S3", f"|DFT - harmonic| / harmonic ({tag})", 100 * abs((En - E0) * KCAL - E_star) / E_star, "<0.2", "%", 2,
              "bound check", note="published bound covers six geometries; the four of the other heterocycles are not in the Level-2 inputs")
    L.add("TRZ.halfdIP", M, "Results", "half difference of IP shifts", 1000 * 0.5 * (dip[1] - dip[-1]), "-12.06", "meV", 2,
          "cation and neutral SCF energies; reference IP from system.json")
    L.add("TRZ.halfdIPpred", M, "Results", "first-order IP shift prediction", 1000 * (z["J_ip"] @ q), "-12.09", "meV", 1, "J_ip . q*")
    L.add("TRZ.meandIP", M, "Results", "mean of IP shifts", 1000 * 0.5 * (dip[1] + dip[-1]), "-6.80", "meV", 2, "")
    # angle fixed at the collective opening (stage25 isr_value) and at the recalibrated opening (stage25 full)
    b = "stage25/run/demo/triazine124_p_isr_value/"
    demo = read(b + "demo.json")
    En = scf_energy(b + "constrained_N.out")
    df = fukui(b + "constrained_mwfn") - f0
    L.add("TRZ.fixE", M, "Results; Fig. 2C", "strain with angle fixed at 2.038 deg", (En - E0) * KCAL, "0.2380", "kcal/mol", 2, "archived optimisation output",
          archived=demo["constrained_point"]["dE_kcal"], archived_rtol=2e-3)
    L.add("TRZ.fixdf", M, "Results; Fig. 2C", "change at N2 with angle fixed", df, "0.007885", "e", 2, "Multiwfn logs")
    L.add("TRZ.fixret", M, "Results; Fig. 2C", "target retained with angle fixed", 100 * df / d, "78.9", "%", 2, "")
    for s, tag, pub_pct, pub_E in [(1, "p", "98.7", "0.375"), (-1, "m", "100.0", "0.385")]:
        b = f"stage25/run/demo/triazine124_{tag}_full/"
        demo = read(b + "demo.json")
        En = scf_energy(b + "constrained_N.out")
        df = fukui(b + "constrained_mwfn") - f0
        L.add(f"TRZ.full{tag}", M, "Results; Fig. 2D; table S4", f"target attained at 2.561 deg ({tag})", 100 * df / (s * d), pub_pct, "%", 2, "")
        L.add(f"TRZ.fullE{tag}", M, "Results; Fig. 2D; table S4", f"strain at 2.561 deg ({tag})", (En - E0) * KCAL, pub_E, "kcal/mol", 2,
              "", archived=demo["constrained_point"]["dE_kcal"], archived_rtol=2e-3)
        L.add(f"TRZ.S4.full{tag}.df", M, "table S4", f"change at N2 with the angle fixed at {s * 2.561:+.3f} deg", df, "0.009872" if s > 0 else "-0.010004", "e", 2,
              "Multiwfn condensed Fukui logs")
        L.add(f"TRZ.S4.full{tag}.E", M, "table S4", f"energy with the angle fixed at {s * 2.561:+.3f} deg", (En - E0) * KCAL, "0.3750" if s > 0 else "0.3848",
              "kcal/mol", 2, "archived optimisation output")
    statements.heterocycle_energies(L, M, "Results: Directing charge redistribution with one angle; table S3")
