"""No-QM tests for P4 (no SCF). Writes run/NOQM_TESTS.json; synthetic-record tests use a scratch directory, never run/."""
import copy, inspect, json, re, sys, tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P        # noqa: E402
import p4_build as B  # noqa: E402

R = {}


def check(n, c, d=""):
    R[n] = {"pass": bool(c), "detail": str(d)[:300]}
    print(("PASS " if c else "FAIL ") + n, "" if c else d)


def src(path, name):
    t = Path(path).read_text()
    m = re.search(rf"^def {name}\(.*?(?=^def |^class |^# -{{5,}}|^[A-Z_]+ = |\Z)", t, re.S | re.M)
    return m.group(0).rstrip() if m else None


check("identity:hessian_thermo", src(P.ROOT / "stage28/phaseA/s28a.py", "hessian_thermo") == inspect.getsource(P.hessian_thermo).rstrip())
check("identity:qrrho_dG", src(P.ROOT / "stage28/phaseA/s28a_report.py", "qrrho_dG") == inspect.getsource(P.qrrho_dG).rstrip())
check("identity:attach_is_frozen_p2", inspect.getsource(P.P2M.attach) == inspect.getsource(sys.modules["p2"].attach))
check("delta_tz", abs(P.DELTA_TZ - (-11.07199)) < 1e-3, P.DELTA_TZ)
check("theta0", abs(P.TH0 - 118.41495533453173) < 1e-9, P.TH0)
check("constants", (P.TAU, P.S_B, P.DTHETA, P.CEIL, P.STOP) == (-6.66, -5.3034, 2.56143, 15.0, 14.5))

# starts: rigid tBu rotation, graph preserved, intended rotamers
for c in ("L21", "L23"):
    sym, x1 = P.G.read_xyz(P.BUILD / f"{c}_neutral_s1.xyz")
    _, x2 = P.G.read_xyz(P.BUILD / f"{c}_neutral_s2.xyz")
    _, xp = P.G.read_xyz(P.ROOT / f"stage30/p0/library/{c}/neutral_start1.xyz")
    check(f"{c}_s1_is_P0_start1", np.allclose(x1, xp, atol=1e-7))
    D = lambda x: np.linalg.norm(x[:, None] - x[None], axis=-1)
    tb = B.tbu_atoms(c) + [B.CQ]
    rest = [i for i in range(len(sym)) if i not in B.tbu_atoms(c)]
    check(f"{c}_rotation_rigid", np.allclose(D(x1)[np.ix_(tb, tb)], D(x2)[np.ix_(tb, tb)], atol=1e-6) and np.allclose(x1[rest], x2[rest]))
    check(f"{c}_graph_s2", P.G.graph(sym, x2) == P.G.graph(sym, x1))
    check(f"{c}_rotamers", (P.tbu_label(x1)[0], P.tbu_label(x2)[0]) == ("syn-N4", "syn-N2"), (P.tbu_label(x1), P.tbu_label(x2)))
    check(f"{c}_core_map", sym[:6] == ["N", "N", "C", "N", "C", "C"] and sym[6] == "C")
    for s, k in P.SITES.items():
        s2, xx = P.P2M.attach(list(sym), x1, k, "H")
        dist = np.linalg.norm(xx[-1] - xx[k])
        other = min(np.linalg.norm(xx[-1] - xx[i]) for i, e in enumerate(s2[:-1]) if e != "H" and i != k)
        check(f"{c}_attach_{s}", abs(dist - 1.02) < 1e-9 and other > 1.5, (dist, other))
_, x23 = P.G.read_xyz(P.BUILD / "L23_neutral_s1.xyz")
_, xm = P.G.read_xyz(P.ROOT / "stage28/phaseA/run/sp/M/opt.xyz")
# ring-methyl phase of L23 s1 = Stage-28 M lowest phase (one in-plane H syn to the adjacent ring N on each methyl)
ph = lambda x, a, b, c, hs: min(abs(B.dihedral(x, a, b, c, h)) for h in hs)
check("L23_methyl_phase_matches_M", ph(x23, 3, 4, 10, (21, 22, 23)) < 5 and ph(x23, 0, 5, 11, (24, 25, 26)) < 5
      and ph(xm, 3, 4, 7, (9, 10, 11)) < 10 and ph(xm, 0, 5, 8, (12, 13, 14)) < 10,
      (ph(x23, 3, 4, 10, (21, 22, 23)), ph(x23, 0, 5, 11, (24, 25, 26)), ph(xm, 3, 4, 7, (9, 10, 11)), ph(xm, 0, 5, 8, (12, 13, 14))))

# prediction record
pr = P.G.rj(P.BUILD / "PREDICTION.json")["prediction"]["L21_additive"]
check("prediction_L21", abs(pr["dtheta_par"] - 1.8559) < 1e-3 and abs(pr["N_par"] - (-13.682)) < 1e-2 and abs(pr["gamma_pred"] - 0.719) < 1e-3, pr)
mm = P.G.rj(P.BUILD / "PREDICTION.json")["prediction"]["matched_L21_minus_L23"]["equals_P5_minus_M"]
check("matched_P5_minus_M", abs(mm["N"] - (-2.9696)) < 1e-3 and abs(mm["dtheta"] - 0.9799) < 1e-3, mm)

# cost gate as recorded
est = P.G.rj(P.BUILD / "COST_ESTIMATE.json")
check("gate_essential_central_fits", est["gate"]["essential_central"] <= 14.5, est["gate"])
check("estimates_cover_all_units", all(u in P.estimates() for u in ["T1_L21_s1", "T2_L23_N2_s2", "HS_L21_N1", "CF_L21_N2", "PB_L21_N1", "RP_L21_N2", "HS_L23_N1"]))


# ---------------------------------------------------------------------- synthetic-record tests of the outcome logic (scratch run dir)
def fake(uid, theta, e_le, charge=0, rot="syn-N4", site=None, pbe0=None, clamp=None):
    r = {"uid": uid, "status": "DONE", "charge": charge, "theta_N1N2C3_deg": theta, "E_Lgeo_Eh": 0.0, "clamp_deg": clamp,
         "L_geo_stability": {"internal_stable": True, "external_stable": True}, "L_E": {"E_Eh": e_le, "converged": True, "homo_lumo_gap_eV": 4.0},
         "L_M": {"E_Eh": pbe0} if pbe0 is not None else None, "graph_preserved": True, "ring_planarity_A": 0.001, "tBu_rotamer": rot,
         "ring_angles_deg": {}, "alloc_core_h": 0.1, "wall_s": 90.0, "cpu_s": 340.0, "threads": 4, "cpu_over_wall": 3.8, "pucker_A": None}
    if site is not None:
        r["mapping"] = {"proton_on_site": True, "d_site_A": 1.02, "d_nearest_other_heavy_A": 2.0}
    return r


def setup(tmp, theta21, N21, with_hess=True, decomp=None, extras=False):
    P.RUN = Path(tmp) / "run"
    (P.RUN / "units").mkdir(parents=True, exist_ok=True)
    K = P.HARTREE_KJ
    recs = [fake("T1_L21_s1", theta21, -500.0), fake("T1_L21_s2", theta21 + 0.01, -499.999),
            fake("T1_L23_s1", 119.3, -460.0), fake("T1_L23_s2", 119.3, -459.999)]
    d21 = (N21 + P.DELTA_TZ) / K
    recs += [fake("T2_L21_N1_s1", 116.0, -501.0, 1, site=0, pbe0=-501.0), fake("T2_L21_N2_s1", 126.0, -501.0 + d21, 1, site=1, pbe0=-501.0 + d21)]
    recs += [fake("T2_L23_N1_s1", 116.0, -461.0, 1, site=0), fake("T2_L23_N2_s1", 126.0, -461.0 + (-10.7 + P.DELTA_TZ) / K, 1, site=1)]
    for r in recs:
        P.G.wj(P.RUN / "units" / r["uid"] / "result.json", r)
    if with_hess:
        for u, s in (("HS_L21_neutral", "T1_L21_s1"), ("HS_L21_N1", "T2_L21_N1_s1"), ("HS_L21_N2", "T2_L21_N2_s1")):
            th = {"imag_cm1": [], "lowest_real_cm1": [40.0], "real_freqs_cm1": [40.0, 200.0], "Gcorr_Eh": 0.1,
                  "by_T": {f"{T:.2f}": {"Gcorr_Eh": 0.1} for T in P.TEMPS}}
            P.G.wj(P.RUN / "units" / u / "result.json", {"uid": u, "status": "DONE", "species_uid": s, "minimum": "VERIFIED_MINIMUM", "imag_gt_30i": [],
                                                         "thermo": th, "alloc_core_h": 0.1, "cpu_over_wall": 3.8})
    if decomp:
        A, C = decomp
        sCF = C + P.DELTA_TZ_S
        sX = A + sCF
        for u, th, e in (("CS_L21_N1", theta21, -501.0), ("CS_L21_N2", theta21, -501.0 + sX / K),
                         ("CF_L21_N1", P.TH0, -501.0), ("CF_L21_N2", P.TH0, -501.0 + sCF / K), ("CF_L21_neutral", P.TH0, -499.99)):
            P.G.wj(P.RUN / "units" / u / "result.json", fake(u, th, e, 1, pbe0=e, clamp=th))
    if extras:
        P.G.wj(P.RUN / "units" / "PB_L21_N1" / "result.json", {"uid": "PB_L21_N1", "status": "DONE", "L_M": {"E_Eh": -501.0}})
        P.G.wj(P.RUN / "units" / "PB_L21_N2" / "result.json", {"uid": "PB_L21_N2", "status": "DONE", "L_M": {"E_Eh": -501.0 + (N21 + P.DELTA_TZ_PBE0) / K}})
        P.G.wj(P.RUN / "units" / "RP_L21_N2" / "result.json", fake("RP_L21_N2", 126.0, -501.0 + d21 + 1e-6, 1, site=1))
    (P.RUN / "ledger.jsonl").write_text(json.dumps({"uid": "x", "alloc_core_h": 1.0, "cpu_s": 3600.0, "cpu_over_wall": 3.8}) + "\n")
    P.report()
    return P.G.rj(P.RUN / "P4_RESULTS.json")


RUN0 = P.RUN
with tempfile.TemporaryDirectory() as t:
    o = setup(t, P.TH0 + 1.9, -13.0)
    L = o["species"]["L21"]
    check("syn_N_par", abs(L["N_par"] - (-13.0)) < 1e-6, L.get("N_par"))
    check("syn_kept_lowest_start", L["neutral"]["uid"] == "T1_L21_s1")
    check("syn_flag_E1cand", L.get("flag") == "E1_CANDIDATE_UNCERTIFIED", L.get("flag"))
    check("syn_not_certified_without_C", o["E1_verdict"] == "E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE" and "V2" in o["unperformed_certification"], o["E1_verdict"])
    check("syn_additivity_geom", o["additivity"]["theta_L21_parent_frame"]["class"] == "ADDITIVE")
with tempfile.TemporaryDirectory() as t:
    o = setup(t, P.TH0 + 1.0, -13.0)
    check("syn_rho_fail_is_NOT_E1", o["E1_verdict"] == "NOT_E1" and "V1" in o["E1_failed_criteria"], (o["E1_verdict"], o["E1_failed_criteria"]))
    check("syn_subadditive", o["additivity"]["theta_L21_parent_frame"]["class"] == "SUBADDITIVE")
with tempfile.TemporaryDirectory() as t:
    o = setup(t, P.TH0 + 1.9, -13.0, decomp=(-9.5, -1.0), extras=True)
    d = o["decomposition"]
    check("syn_decomposition_exact", abs(d["sum"] - d["N_par"]) < 1e-6 and abs(d["A_par"] - (-9.5)) < 1e-6 and abs(d["C_par"] - (-1.0)) < 1e-6, d)
    check("syn_V2_agree", d["V2_AGREE"] is True and d["V4"] is True)
    check("syn_still_not_E1_without_V6", o["E1_verdict"] == "E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE" and "V6" in o["unperformed_certification"], o["unperformed_certification"])
with tempfile.TemporaryDirectory() as t:
    o = setup(t, P.TH0 + 1.9, -13.0, decomp=(-3.0, -1.0), extras=True)
    check("syn_V2_disagree_is_NOT_E1", o["E1_verdict"] == "NOT_E1" and "V2" in o["E1_failed_criteria"], (o["E1_verdict"], o["E1_failed_criteria"]))
P.RUN = RUN0
check("run_dir_untouched_by_tests", not (RUN0 / "P4_RESULTS.json").exists())
P.RUN.mkdir(parents=True, exist_ok=True)
P.G.wj(P.RUN / "NOQM_TESTS.json", {"n": len(R), "n_pass": sum(v["pass"] for v in R.values()), "results": R})
print(f"{sum(v['pass'] for v in R.values())}/{len(R)} PASS")
