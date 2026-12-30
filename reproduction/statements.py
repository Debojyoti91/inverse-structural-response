"""Level-2 checks for nine statements that rc.1 could not verify from released inputs (v2.0.0-rc.2).

Each function adds ledger rows to the module that owns the statement. Everything is computed from archived
arrays and records (no electronic-structure calculation):

  ped_shares            1,2,4-triazine compliance shares by internal-coordinate category (Pulay-Fogarasi PED, diagonal F)
  shortest_route_survey shortest Cartesian route / minimum harmonic strain over 25 molecule-property combinations
  heterocycle_energies  table S3 rows for 1,2,3-triazine and 1,2,5-thiadiazole (archived DFT energies, recomputed harmonic energies)
  acrolein_restraints   angle opening and its share of the C1...C3 extension; predicted-vs-relaxed overlap (energy metric)
  frontier_cosines      Pi(mu, eta) and |cos(I, -e_HOMO)| from the archived frontier-orbital stencils (inverse-Hessian metric)
  s12_setup_count       table S12 cost count with and without each procedure's own reference-derivative setup
"""
from __future__ import annotations

import json

import numpy as np

from .common import BOHR_A, read

MM = "repo:benchmarks/coordinate_selection/archive_mirror/"


def _kcos(a, b, w):
    """Cosine in the metric diag(w): a^T W b / sqrt(a^T W a  b^T W b)."""
    return float(a @ (w * b) / np.sqrt((a @ (w * a)) * (b @ (w * b))))


def _ang(R, i, j, k):
    u, v = R[i] - R[j], R[k] - R[j]
    return float(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))


def _dih(R, i, j, k, l):
    b0, b1, b2 = R[i] - R[j], R[k] - R[j], R[l] - R[k]
    n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ n) * n, b2 - (b2 @ n) * n
    return float(np.arctan2(np.cross(n, v) @ w, v @ w))


# ------------------------------------------------------------------------------------------------ 1,2,4-triazine PED
def ped_shares(L, M, loc):
    z = read("stage23/setup/triazine124/system.npz")
    sym = read("stage23/setup/triazine124/system.json")["symbols"]
    K, J, N, r0 = z["K"], z["J_fminus"], z["N"], z["r0"]
    ring = list(range(6))
    rb = [(i, (i + 1) % 6) for i in range(6)]
    ra = [((i - 1) % 6, i, (i + 1) % 6) for i in range(6)]
    chb = [(min(ring, key=lambda a: np.linalg.norm(r0[a] - r0[h])), h) for h, s in enumerate(sym) if s == "H"]

    def internals(R):
        s, c = [], []
        for a, b in rb:
            s.append(np.linalg.norm(R[a] - R[b])); c.append("ring stretch")
        al = [_ang(R, *t) for t in ra]
        s += [(al[0] - al[1] + al[2] - al[3] + al[4] - al[5]) / np.sqrt(6),
              (2 * al[0] - al[1] - al[2] + 2 * al[3] - al[4] - al[5]) / np.sqrt(12), (al[1] - al[2] + al[4] - al[5]) / 2]
        c += ["ring deformation"] * 3
        for cc, h in chb:
            nb = [x for x in ring if x != cc and np.linalg.norm(R[x] - R[cc]) < 1.6]
            s.append(np.linalg.norm(R[cc] - R[h])); c.append("C-H stretch")
            s.append((_ang(R, h, cc, nb[0]) - _ang(R, h, cc, nb[1])) / np.sqrt(2)); c.append("C-H in-plane bend")
        for cc, h in chb:
            nb = [x for x in ring if x != cc and np.linalg.norm(R[x] - R[cc]) < 1.6]
            nn = np.cross(R[nb[0]] - R[cc], R[nb[1]] - R[cc]); nn /= np.linalg.norm(nn)
            e = (R[h] - R[cc]) / np.linalg.norm(R[h] - R[cc])
            s.append(np.arcsin(np.clip(nn @ e, -1, 1))); c.append("out-of-plane")
        t = [_dih(R, i, (i + 1) % 6, (i + 2) % 6, (i + 3) % 6) for i in range(6)]
        s += [(t[0] - t[1] + t[2] - t[3] + t[4] - t[5]) / np.sqrt(6), (t[0] - t[2] + t[3] - t[5]) / 2,
              (-t[0] + 2 * t[1] - t[2] - t[3] + 2 * t[4] - t[5]) / np.sqrt(12)]
        c += ["out-of-plane"] * 3
        return np.array(s), c

    cats = internals(r0)[1]
    eps = 1e-5
    A = np.column_stack([(internals(r0 + eps * N[:, k].reshape(-1, 3) * BOHR_A)[0] - internals(r0 - eps * N[:, k].reshape(-1, 3) * BOHR_A)[0])
                         / (2 * eps) for k in range(N.shape[1])])
    Ai = np.linalg.inv(A)
    P = np.diag(Ai.T @ np.diag(K) @ Ai)[:, None] * A ** 2
    P = P / P.sum(0)
    share = J ** 2 / K / float(J @ (J / K))
    agg = {}
    for j, c in enumerate(cats):
        agg[c] = agg.get(c, 0.0) + float(share @ P[j])
    arch = read(MM + "stage31/consolidation/isr_three_demonstrations/results/case2.json")["compliance_by_PED_category"]
    meth = "Pulay-Fogarasi PED (diagonal F, 21 natural ring internals) weighted by J_k^2/K_k/chi"
    for cid, cat, pub in [("TRZ.ringdef", "ring deformation", "45.2"), ("TRZ.ringdef.str", "ring stretch", "42.3"),
                          ("TRZ.ringdef.chbend", "C-H in-plane bend", "12.1"), ("TRZ.ringdef.chstr", "C-H stretch", "0.4")]:
        L.add(cid, M, loc, f"share of the susceptibility assigned to {cat} (approximate PED)", 100 * agg[cat], pub, "%", 1, meth,
              archived=100 * arch[cat], archived_rtol=1e-8, note="coordinate-set dependent, as the SI states")


# ------------------------------------------------------------------------------------------------ 25-case survey
SURVEY = {"triazine124": "stage23/setup/triazine124", "imidazole": "stage23/setup/imidazole", "acrylonitrile": "stage23/setup/acrylonitrile",
          "butadiene": "stage23/setup/butadiene", "pyrimidine": "stage31/reference/pyrimidine/isr_setup/pyrimidine",
          "1,2,3-triazine": "stage28/phaseB/setup/1,2,3-triazine", "1,2,5-thiadiazole": "stage28/phaseB/setup/1,2,5-thiadiazole",
          "acrolein": "stage28/phaseB/setup/acrolein", "methylenemalononitrile": "stage28/phaseB/setup/methylenemalononitrile",
          "vinylacetylene": "stage28/phaseB/setup/vinylacetylene"}


def shortest_route_survey(L, M, loc):
    arch = read(MM + "stage31/consolidation/counterfactual/MATCHED_METHOD_RESULTS.json")["M4_metric_counterfactual"]
    ratios, dev, mols = [], 0.0, set()
    for name, rel in SURVEY.items():
        z = read(rel + "/system.npz")
        N, K = z["N"], z["K"]
        G = N.T @ N                                   # Euclidean metric of the vibrational subspace in mode coordinates
        for prop, key in (("fminus", "gcart_fminus"), ("gap", "gcart_gap"), ("ip", "gcart_ip_analytic")):
            if key not in z or not np.all(np.isfinite(z[key])) or np.linalg.norm(z[key]) < 1e-14:
                continue                              # f- gradient not stored for the five domain-B molecules
            J = N.T @ z[key]
            y = np.linalg.solve(G, J)
            Q = y / (J @ y)                           # minimum-norm Cartesian step per unit target
            r = float(Q @ (K * Q) * (J @ (J / K)))    # (1/2 Q^T K Q) / (1/(2 chi))
            ratios.append(r)
            mols.add(name)
            a = arch[name][prop]["ratio_euclidean_over_isr"]
            dev = max(dev, abs(r - a) / a)
    r = np.array(ratios)
    note = f"recomputed with G^-1 in mode space; max relative deviation from MATCHED_METHOD_RESULTS.json {dev:.1e}"
    L.add("TRZ.short_survey", M, loc, "smallest shortest-Cartesian / ISR strain ratio (25 combinations)", r.min(), "1.10", "", 1,
          "min-norm Cartesian route, harmonic", note=note)
    L.add("TRZ.short_survey.max", M, loc, "largest shortest-Cartesian / ISR strain ratio", r.max(), "2.24", "", 1, "")
    L.add("TRZ.short_survey.median", M, loc, "median shortest-Cartesian / ISR strain ratio", float(np.median(r)), "1.27", "", 1, "")
    L.add("TRZ.short_survey.n", M, loc, "molecule-property combinations", len(r), "25", "", 1, "")
    L.add("TRZ.short_survey.nmol", M, loc, "molecules", len(mols), "10", "", 1, "")


# ------------------------------------------------------------------------------------------------ table S3 heterocycles
def heterocycle_energies(L, M, loc):
    worst, n_ok = 0.0, 0
    pubs = {("1,2,3-triazine", "p"): ("+0.009433", "1.0015"), ("1,2,3-triazine", "m"): ("-0.010407", "0.9981"),
            ("1,2,5-thiadiazole", "p"): ("+0.009963", "0.9990"), ("1,2,5-thiadiazole", "m"): ("-0.010019", "1.0019")}
    for (mol, sg), (pub_e, pub_r) in pubs.items():
        z = read(f"stage28/phaseB/setup/{mol}/system.npz")
        rec = read(f"stage28/phaseB/run/challenges/{mol}_scalar_{sg}/isr1/s23_result.json")
        d = 0.010 if sg == "p" else -0.010
        dE_h = d * d / (2 * float(z["J_fminus"] @ (z["J_fminus"] / z["K"])))
        ratio = rec["dE_QM_Eh"] / dE_h
        tag = {"1,2,3-triazine": "TRZ123", "1,2,5-thiadiazole": "TDZ"}[mol] + sg
        L.add(f"TRZ.S3.{tag}.dq", M, "table S3", f"{mol} ({sg}): evaluated change at the predicted geometry", rec["achieved_delta"]["fminus"], pub_e, "e", 3,
              "archived DFT (Stage 28 ISR-1 certification record)")
        L.add(f"TRZ.S3.{tag}.ratio", M, "table S3", f"{mol} ({sg}): DFT / harmonic deformation energy", ratio, pub_r, "", 2,
              "archived DFT energy / recomputed d^2/(2 chi)", archived=rec["energy_ratio"], archived_rtol=1e-12)
        worst = max(worst, abs(ratio - 1))
        n_ok += abs(rec["closure_error"]["fminus"]) <= 0.08 * abs(d)
    L.add("TRZ.hetero", M, loc, "signed requests in the two additional heterocycles within the 8 % electronic tolerance", n_ok, "4", "", 2,
          "archived certification records; closure |error| <= 0.08 |target|")
    L.add("TRZ.hetero.E", M, loc, "largest |DFT/harmonic - 1| in the two additional heterocycles", 100 * worst, "<0.2", "%", 2,
          "1,2,4-triazine rows: TRZ.harmerrp, TRZ.harmerrm")


# ------------------------------------------------------------------------------------------------ acrolein restraints (stage 32)
def _kabsch(ref, x, m):
    a = ref - np.average(ref, axis=0, weights=m)
    b = x - np.average(x, axis=0, weights=m)
    u, _, vt = np.linalg.svd(b.T @ (m[:, None] * a))
    d = np.eye(3); d[-1, -1] = np.sign(np.linalg.det(u @ vt))
    return b @ (u @ d @ vt) - a


def _dist_row(x, i, j):
    e = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j])
    row = np.zeros(x.size); row[3 * i:3 * i + 3] = e; row[3 * j:3 * j + 3] = -e
    return row


def acrolein_restraints(L, M, loc):
    st = read(MM + "stage32_isr_comparative_benchmark/phase2/FROZEN_STUDY.json")["models"]["acrolein"]
    z = read("stage28/phaseB/setup/acrolein/system.npz")
    R0 = np.array(st["geometry_A"])
    N, K, m = z["N"], z["K"], z["masses"].ravel()
    mv = np.repeat(m, 3)
    arch = {r["unit_id"]: float(r["Kcos_actual_vs_predicted"]) for r in
            read(MM + "stage32_isr_comparative_benchmark/phase4_mechanism_generalization/ACROLEIN_RESPONSE_DATA.csv")}
    cos = {}
    for unit, (i, j) in {"acrolein_d1_3_p": (0, 2), "acrolein_d1_3_m": (0, 2), "acrolein_d2_3_p": (1, 2), "acrolein_d2_3_m": (1, 2)}.items():
        X = np.array(read(f"stage32_isr_comparative_benchmark/phase3/runs/{unit}/record.json")["points"]["endpoint"]["geometry_A"])
        qp = (N.T @ _dist_row(R0 / BOHR_A, i, j)) / K          # relaxed-clamp prediction, direction K^-1 b
        qa = N.T @ (mv * (_kabsch(R0, X, m) / BOHR_A).reshape(-1))
        cos[unit] = abs(_kcos(qa, qp, K))
        if unit == "acrolein_d1_3_p":
            th0, th1 = _ang(R0, 0, 1, 2), _ang(X, 0, 1, 2)
            r12, r23, d0 = (np.linalg.norm(R0[0] - R0[1]), np.linalg.norm(R0[1] - R0[2]), np.linalg.norm(R0[0] - R0[2]))
            parts = {"bend": r12 * r23 * np.sin(th0) / d0 * (th1 - th0),
                     "C2-C3": (r23 - r12 * np.cos(th0)) / d0 * (np.linalg.norm(X[1] - X[2]) - r23),
                     "C1=C2": (r12 - r23 * np.cos(th0)) / d0 * (np.linalg.norm(X[0] - X[1]) - r12)}
            L.add("RST.ACRangle", M, loc, "opening of C1-C2-C3 at the +25 meV C1...C3 endpoint", np.degrees(th1 - th0), "3.28", "deg", 2,
                  "realised endpoint geometry (stage 32 record) vs R0")
            L.add("RST.ACRangle.share", M, loc, "share of the C1...C3 extension supplied by the angle (first order)", 100 * parts["bend"] / sum(parts.values()),
                  "68", "%", 2, "law-of-cosines Jacobian at R0 (about 68 % in the text)")
    note = "; ".join(f"{u.replace('acrolein_', '')} {c:.5f} (archived {arch[u]:.5f})" for u, c in cos.items())
    L.add("RST.overlap", M, loc, "smallest energy-metric overlap of predicted and relaxed motions (C1...C3, C2-C3, both signs)", min(cos.values()),
          ">0.996", "", 2, "q^T K q' / norms; Kabsch-aligned endpoint", note=note,
          archived=min(arch[u] for u in cos), archived_rtol=1e-10)


# ------------------------------------------------------------------------------------------------ frontier cosines
FRONTIER = {"BD": "stage23/setup/butadiene", "VA": "stage28/phaseB/setup/vinylacetylene", "ACR": "stage28/phaseB/setup/acrolein",
            "AN": "stage23/setup/acrylonitrile", "MMN": "stage28/phaseB/setup/methylenemalononitrile"}
PI_HOMO = ["BD", "VA", "AN", "MMN"]                    # HOMO of pi character; acrolein's HOMO is the oxygen lone pair


def _frontier(rel):
    z = read(rel + "/system.npz")
    h = 0.003 / BOHR_A                                   # archived Cartesian central-difference step (0.003 Angstrom), per bohr
    n3 = z["r0"].size
    gH, gL = np.zeros(n3), np.zeros(n3)
    for c in range(n3):
        mp = json.loads(str(read(f"{rel}/stencil/c{c:02d}_p.npz")["meta"]))
        mn = json.loads(str(read(f"{rel}/stencil/c{c:02d}_m.npz")["meta"]))
        gH[c] = (mp["homo_eV"] - mn["homo_eV"]) / (2 * h)
        gL[c] = (mp["lumo_eV"] - mn["lumo_eV"]) / (2 * h)
    N, Ki = z["N"], 1 / z["K"]
    JH, JL, JI, JG = N.T @ gH, N.T @ gL, N.T @ z["gcart_ip_analytic"], N.T @ z["gcart_gap"]
    c_me = _kcos(0.5 * (JH + JL), JG, Ki)
    return {"Pi_mu_eta": 1 / (1 - c_me ** 2), "c_I_minusH": abs(_kcos(-JH, JI, Ki)),
            "gap_check": float(np.max(np.abs((gL - gH) - z["gcart_gap"])) / np.max(np.abs(z["gcart_gap"])))}


def frontier_cosines(L, M, loc_mid, loc_pi):
    f = {k: _frontier(v) for k, v in FRONTIER.items()}
    arch = {r["molecule"]: r for r in read("ISR_FINAL_ELECTRONIC_MECHANISM_RECONCILIATION/05_descriptor_dependence/DESCRIPTOR_CLOSED_SHELL_CROSS.csv")}
    chk = max(v["gap_check"] for v in f.values())
    pm = {k: v["Pi_mu_eta"] for k, v in f.items()}
    meth = "frontier gradients from the archived 0.003 A stencil; inverse-Hessian metric"
    L.add("CMP.midpoint", M, loc_mid, "smallest predicted penalty for shifting the midpoint at fixed separation (five systems)", min(pm.values()), "1.2", "", 1,
          meth, archived=min(float(arch[k]["Pi_mu_eta"]) for k in pm), archived_rtol=1e-9,
          note=f"stencil gap gradient equals archived gap gradient to {chk:.1e} (relative)")
    L.add("CMP.midpoint.max", M, loc_mid, "largest predicted midpoint penalty (five systems)", max(pm.values()), "2.1", "", 1, meth,
          archived=max(float(arch[k]["Pi_mu_eta"]) for k in pm), archived_rtol=1e-9)
    ci = {k: f[k]["c_I_minusH"] for k in PI_HOMO}
    L.add("CMP.piHOMO", M, loc_pi, "smallest |cos| of I and occupied-frontier-energy gradients (four pi-HOMO molecules)", min(ci.values()), "0.986", "", 1, meth,
          archived=min(float(arch[k]["c_homo_ip"]) for k in ci), archived_rtol=1e-9,
          note=f"'pi subset' = BD, VA, AN, MMN; acrolein (n HOMO) gives {f['ACR']['c_I_minusH']:.3f} (wording clarification proposed)")
    L.add("CMP.piHOMO.max", M, loc_pi, "largest |cos| of I and occupied-frontier-energy gradients (four pi-HOMO molecules)", max(ci.values()), "0.994", "", 1, meth,
          archived=max(float(arch[k]["c_homo_ip"]) for k in ci), archived_rtol=1e-9)


# ------------------------------------------------------------------------------------------------ table S12 cost count
def s12_setup_count(L, M, loc):
    bc = read("repo:benchmarks/heterocycle_energetics/archive_records/stage25/BASELINE_COMPARISON.csv")
    dd = read("repo:benchmarks/molecular_response/data/audit/cco_denominator_detail.csv")
    pick = {"cyano_methyl_aminyl_coupled_m": ("ISR (Stage 23)", "CCO (Stage 25)"), "butadiene_coupled_p": ("ISR (Stage 23)", "CCO (Stage 25)"),
            "imidazole_coupled_p": ("reduced ISR-2", "CCO (Stage 23"), "triazine124_coupled_p": ("ISR (Stage 23)", "CCO (Stage 25)")}
    fewer = []
    for ch, (mi, mc) in pick.items():
        ri = next(x for x in bc if x["challenge_id"] == ch and x["method"].startswith(mi))
        rc = next(x for x in bc if x["challenge_id"] == ch and x["method"].startswith(mc))
        ei = float(ri["total_alloc_first_target"]) - float(ri["setup_alloc"])
        ec = float(rc["total_alloc_first_target"]) - float(rc["setup_alloc"])
        fewer.append(ec < ei)
    for ch in ("1,2,3-triazine_coupled_p", "ethyloxidanyl_coupled_p", "vinylacetylene_coupled_p"):
        ri = next(x for x in dd if x["challenge"] == ch and x["method"].startswith("ISR"))
        rc = next(x for x in dd if x["challenge"] == ch and x["method"].startswith("CCO"))
        fewer.append(float(rc["alloc_excl_setup"]) < float(ri["alloc_excl_setup"]))
    L.add("MF.S12.four", M, loc, "common successes where SQP is cheaper when both receive reference derivatives", sum(fewer), "4", "", 2,
          "each procedure's own reference-derivative setup removed (Stage 25 setup_alloc); Stage-28 rows are printed without setup",
          note="the three Stage-28 rows of table S12 already exclude setup, so the 'original treatment' is mixed across rows (count unaffected)")
