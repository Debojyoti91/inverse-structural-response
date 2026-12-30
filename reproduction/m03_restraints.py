"""Fig. 3, table S5: single distance restraints in acrolein and vinylacetylene (prospective stage-32 test).

Retentions are recomputed from the archived modes and IP gradients (class 1). QM outcomes are
re-derived from the archived per-run records of neutral and cation SCF energies (class 2) and
re-scored with the frozen 2 meV criterion.
"""
import numpy as np

import isr
from . import statements
from .common import BOHR_A, EV, KCAL, read, unit

M = "m03_restraints"
R = "stage32_isr_comparative_benchmark/"


def ip(p):
    return (p["cation_E_Eh"] - p["neutral_E_Eh"]) * EV


def run(L):
    pred = read(R + "phase2/FROZEN_PREDICTIONS.csv")
    res = {a["unit_id"]: a for a in read(R + "phase3/PROSPECTIVE_RESULTS.csv")}
    loc = "Results: Which distance should a host restrain?; Fig. 3; table S5"
    out = {}
    err_in, err_out = [], []
    for name in ["acrolein", "vinylacetylene"]:
        z = read(f"stage28/phaseB/setup/{name}/system.npz")
        x, N, K, g = z["r0"], z["N"], z["K"], z["J_ip"]
        ref = read(R + f"phase3/runs/REF_{name}/record.json")["points"]["endpoint"]
        chi = isr.compliance(K, g)
        for a in pred:
            if a["molecule"] != name:
                continue
            i, l = [int(m) - 1 for m in a["atoms_1based"].split(";")]
            B = np.zeros_like(x)
            B[i] = unit(x[i] - x[l])
            B[l] = -B[i]
            h = B.ravel() @ N * BOHR_A
            c = isr.selectivity.energy_metric_cosine(K, g, h)
            cid = a["candidate_id"]
            rec = read(R + f"phase3/runs/{cid}/record.json")["points"]
            t = float(a["target_IP_eV"])
            y = ip(rec["endpoint"]) - ip(ref)
            yh = ip(rec["half"]) - ip(ref)
            e_qm = (rec["endpoint"]["neutral_E_Eh"] - ref["neutral_E_Eh"]) * KCAL
            e_h = t * t * KCAL / (2 * c * c * chi)
            ok = abs(y - t) <= 0.002
            assert ok == (res[cid]["success"] == "True"), cid
            assert abs(c * c - float(a["retention"])) < 1e-7, cid
            (err_in if ok else err_out).append(100 * abs(e_qm - e_h) / e_h)
            out[cid] = dict(r=c * c, y=y, yh=yh, e_qm=e_qm, e_h=e_h, ok=ok, pair=a["atoms_1based"], t=t)
    L.add("RST.n", M, loc, "geometries evaluated", len(out), "16", "", 2, "count of prospective records")
    L.add("RST.nin", M, loc, "geometries within electronic tolerance", len(err_in), "10", "", 2, "|dIP - target| <= 2 meV, re-scored")
    allerr = np.array(err_in + err_out)
    L.add("RST.med", M, loc, "median |QM - harmonic| strain", np.median(allerr), "2.85", "%", 2, "")
    L.add("RST.maxin", M, loc, "largest strain error within tolerance", max(err_in), "3.50", "%", 2, "")
    L.add("RST.maxout", M, loc, "largest strain error outside tolerance", max(err_out), "11.17", "%", 2, "")
    v = lambda pair, s: out[f"vinylacetylene_d{pair}_{s}"]
    a_ = lambda pair, s: out[f"acrolein_d{pair}_{s}"]
    L.add("RST.VAall", M, loc, "vinylacetylene restraints meeting both targets", sum(v(p, "p")["ok"] and v(p, "m")["ok"] for p in ["1_2", "1_3", "2_3", "3_4"]),
          "4", "", 2, "")
    sav = [1 - v("1_2", s)["e_qm"] / v("2_3", s)["e_qm"] for s in "pm"]
    L.add("RST.VAsav_lo", M, loc, "strain saving C1=C2 vs C2-C3 (lower)", 100 * min(sav), "28", "%", 2, "QM strains")
    L.add("RST.VAsav_hi", M, loc, "strain saving C1=C2 vs C2-C3 (upper)", 100 * max(sav), "34", "%", 2, "QM strains")
    r12, r34 = v("1_2", "p")["r"], v("3_4", "p")["r"]
    L.add("RST.VAr12", M, loc, "retention C1=C2", r12, "0.473", "", 1, "Eq. 3")
    L.add("RST.VAr34", M, loc, "retention C3#C4", r34, "0.186", "", 1, "Eq. 3")
    L.add("RST.VAratio", M, loc, "predicted strain ratio C3#C4 / C1=C2", r12 / r34, "2.54", "", 1, "")
    rr = sorted(v("3_4", s)["e_qm"] / v("1_2", s)["e_qm"] for s in "pm")
    L.add("RST.VAratio_qm1", M, loc, "calculated ratio (one sign)", rr[0], "2.54", "", 2, "")
    L.add("RST.VAratio_qm2", M, loc, "calculated ratio (other sign)", rr[1], "2.55", "", 2, "")
    L.add("RST.ACRonly", M, loc, "acrolein restraints meeting both targets", sum(a_(p, "p")["ok"] and a_(p, "m")["ok"] for p in ["1_3", "1_4", "2_3", "3_4"]),
          "1", "", 2, "only C1...C3")
    r13 = a_("1_3", "p")["r"]
    L.add("RST.ACRr13", M, loc, "retention C1...C3", 100 * r13, "21.0", "%", 1, "")
    L.add("RST.ACRcost", M, loc, "cost relative to unrestricted strain", 1 / r13, "4.75", "", 1, "1/r")
    L.add("RST.ACR23p", M, loc, "C2-C3 shift (+ target)", 1000 * a_("2_3", "p")["y"], "+20.72", "meV", 2, "")
    L.add("RST.ACR23m", M, loc, "C2-C3 shift (- target)", 1000 * a_("2_3", "m")["y"], "-29.18", "meV", 2, "")
    L.add("RST.ACRhalf", M, loc, "half difference along C2-C3", 1000 * 0.5 * (a_("2_3", "p")["y"] - a_("2_3", "m")["y"]), "24.95", "meV", 2, "")
    L.add("RST.ACRmean", M, loc, "mean shift along C2-C3", 1000 * 0.5 * (a_("2_3", "p")["y"] + a_("2_3", "m")["y"]), "-4.23", "meV", 2, "")
    p4 = read(R + "phase4_mechanism_generalization/figures/FIGURE_P4_2_SOURCE_DATA.csv")
    for pair, label, pub in [("2_3", "C2–C3", "4.45"), ("1_3", "C1···C3", "0.53")]:
        v_ = [float(r["value_meV"]) for r in p4 if r["molecule"] == "acrolein" and r["actuator"] == label and r["estimator"].startswith("½(r₊+r₋)")][0]
        L.add(f"RST.quad{pair}", M, loc, f"magnitude of quadratic electronic IP contribution along {label}", abs(v_), pub, "meV", 3,
              "archived phase-4 endpoint even-residual estimator (FIGURE_P4_2_SOURCE_DATA.csv)",
              note="Level-2 re-derivation from the run records with a mass-weighted mode projection gave 4.40 / 0.16 meV; the archived estimator's "
                   "projection convention was not reconstructed, so the value is verified against the archive only. Archived sign is negative.")
    L.add("RST.predratio", M, loc, "ratio of predicted strains C2-C3 / C1...C3", a_("2_3", "p")["e_h"] / a_("1_3", "p")["e_h"], "1.26", "", 1,
          "harmonic predictions after calibration", note="ratio orientation inferred from the text")
    L.reference("RST.rank", M, loc, "same first choice by retention and derivative", "18 of 20", "", 3,
                "ranking survey over 20 molecule-property comparisons recorded in the stage-32 selection files (FROZEN_PREDICTIONS ranks); full survey file not released at Level 2")
    # table S5 in full: changes (meV) and QM costs (kcal/mol), minus sign first
    for mol, pair, lab, pubs in [("acrolein", "1_3", "C1...C3", ("-24.904", "25.527", "0.3864", "0.3618")),
                                 ("acrolein", "2_3", "C2-C3", ("-29.182", "20.721", "0.5071", "0.4378")),
                                 ("vinylacetylene", "1_2", "C1=C2", ("-24.992", "25.000", "0.0592", "0.0615")),
                                 ("vinylacetylene", "2_3", "C2-C3", ("-25.246", "24.762", "0.0902", "0.0856"))]:
        o = {s_: out[f"{mol}_d{pair}_{s_}"] for s_ in "mp"}
        tag = f"RST.S5.{mol[:3].upper()}{pair}"
        L.add(tag + ".dm", M, "table S5", f"{mol} {lab}: IP change, - target", 1000 * o["m"]["y"], pubs[0], "meV", 2, "archived neutral and cation SCF energies")
        L.add(tag + ".dp", M, "table S5", f"{mol} {lab}: IP change, + target", 1000 * o["p"]["y"], pubs[1], "meV", 2, "")
        L.add(tag + ".Em", M, "table S5", f"{mol} {lab}: QM cost, - target", o["m"]["e_qm"], pubs[2], "kcal/mol", 2, "neutral energy at the restrained endpoint")
        L.add(tag + ".Ep", M, "table S5", f"{mol} {lab}: QM cost, + target", o["p"]["e_qm"], pubs[3], "kcal/mol", 2, "")
    statements.acrolein_restraints(L, M, loc)
