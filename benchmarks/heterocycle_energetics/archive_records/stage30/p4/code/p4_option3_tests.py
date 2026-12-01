"""No-QM tests for the Amendment-3 Option-3 driver. Writes run/NOQM_TESTS_OPTION3.json; synthetic tests use scratch copies of run/."""
import copy, hashlib, json, shutil, sys, tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P            # noqa: E402
import p4_option3 as O    # noqa: E402

R = {}
K = P.HARTREE_KJ


def check(n, c, d=""):
    R[n] = {"pass": bool(c), "detail": str(d)[:400]}
    print(("PASS " if c else "FAIL ") + n, "" if c else d)


sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
RUN0 = P.RUN
P4RES_SHA = sha(RUN0 / "P4_RESULTS.json")
check("constants", (O.CEIL, O.STOP, O.LANES) == (39.10, 38.60, 2) and (P.TAU, P.S_B, P.DTHETA, P.DELTA_TZ_S) == (-6.66, -5.3034, 2.56143, -3.44))
check("spent_is_option2_total", abs(P.spent() - 23.0966) < 0.001, P.spent())
check("no_option3_unit_yet", not any((RUN0 / "units" / u).exists() for u in O.OPT3))
check("option2_P4_RESULTS_sha", P4RES_SHA.startswith("905c1d59"), P4RES_SHA)
r = O.rates()
check("rates_from_L21_direct_units", r["sources"]["cation"] == ["T2_L21_N1_s1", "T2_L21_N2_s1", "T2_L21_N2_s2"] and 50 < r["cation_step_s"] < 56
      and 370 < r["cation_sp_s"] < 385, r)
pj = O.project()
check("C_block_fits_central_and_high", all(pj["C_block_fits_central_high"]), pj["blocks"]["C"])
check("option3_central_fits_stop", pj["cumulative"][0] <= O.STOP, pj["cumulative"])
check("A_pred", abs(O.a_pred() - (-8.9668)) < 1e-3, O.a_pred())
check("parent_delta_s_exact", abs(O.TZ_S_EXACT() - (-3.44288)) < 1e-4, O.TZ_S_EXACT())


def fake(uid, src, E, **kw):
    rr = json.loads((RUN0 / "units" / src / "result.json").read_text())
    rr.update({"uid": uid, "L_E": {**rr["L_E"], "E_Eh": E}, **kw})
    P.G.wj(P.RUN / "units" / uid / "result.json", rr)


def scenario(A, rot="syn-N2", fail=None, extra=False, rep_dE=0.001):
    """Fake C units with delta_s(X) = -20 and delta_s(CF) = -20 - A; PBE0 copies; optionally fake P, HP, RP."""
    e1 = P.kept_cation("L21", "N1")["L_E"]["E_Eh"]
    lm = lambda E: {"E_Eh": E + 0.01, "converged": True, "nbf": 443, "incore": False, "homo_lumo_gap_eV": 4.5, "wall_s": 1}
    sX, sCF = -20.0, -20.0 - A
    for uid, src, E in (("CS_L21_N1", "T2_L21_N1_s1", e1 + 0.002), ("CS_L21_N2", "T2_L21_N2_s1", e1 + 0.002 + sX / K),
                        ("CF_L21_neutral", "T1_L21_s2", P.kept_neutral("L21")["L_E"]["E_Eh"] + 0.001),
                        ("CF_L21_N1", "T2_L21_N1_s1", e1 + 0.003), ("CF_L21_N2", "T2_L21_N2_s1", e1 + 0.003 + sCF / K)):
        fake(uid, src, E, L_M=lm(E), tBu_rotamer=rot if uid == "CF_L21_N1" else "syn-N2",
             status="FAILED_TECHNICAL" if uid == fail else "DONE")
    if extra:
        c1, c2 = P.kept_cation("L21", "N1"), P.kept_cation("L21", "N2")
        for uid, c in (("PB_L21_N1", c1), ("PB_L21_N2", c2)):
            P.G.wj(P.RUN / "units" / uid / "result.json", {"uid": uid, "status": "DONE", "L_M": lm(c["L_E"]["E_Eh"] + (P.DELTA_TZ_PBE0 - P.DELTA_TZ) / K * (uid[-1] == "2"))})
        hs = P.res("HS_L21_N1")
        for sp in ("tzH1", "tzH2"):
            s27 = P.G.rj(P.S27 / sp / "result.json")
            th = copy.deepcopy(hs["thermo"])
            th["Gcorr_Eh"] = s27["thermo"]["Gcorr_Eh"]
            for T in th["by_T"]:
                th["by_T"][T]["Gcorr_Eh"] = s27["thermo"]["Gcorr_Eh"]
            P.G.wj(P.RUN / "units" / f"HP_{sp}" / "result.json", {"uid": f"HP_{sp}", "status": "DONE", "thermo": th, "minimum": "VERIFIED_MINIMUM",
                                                                  "dGcorr298_vs_stage27_kJ": 0.0})
        fake("RP_L21_N2", "T2_L21_N2_s1", P.kept_cation("L21", "N2")["L_E"]["E_Eh"] + rep_dE / K)


for name, A, rot, fail, expect in (("A-10_pass", -10.0, "syn-N2", None, ("CONTINUE", True, True)),
                                   ("A-8_V4fail", -8.0, "syn-N2", None, ("STOP", False, True)),
                                   ("A-12_V2disagree", -12.0, "syn-N2", None, ("CONTINUE", True, False)),
                                   ("rotamer_change", -10.0, "syn-N4", None, ("STOP", None, None)),
                                   ("failed_unit", -10.0, "syn-N2", "CF_L21_N2", ("STOP", None, None))):
    with tempfile.TemporaryDirectory() as t:
        P.RUN = Path(t) / "run"
        shutil.copytree(RUN0 / "units", P.RUN / "units")
        shutil.copy(RUN0 / "ledger.jsonl", P.RUN / "ledger.jsonl")
        scenario(A, rot, fail)
        g = O.gate()
        ok = g["decision"] == expect[0] and g.get("V4_pass") == expect[1] and g.get("V2_AGREE") == expect[2]
        if g["determinate"]:
            d = g["decomposition"]
            ok = ok and abs(d["A_par"] - A) < 1e-6 and abs(d["sum_ACR"] - d["N_par"]) < 1e-9
        check(f"gate_{name}", ok, {k: g.get(k) for k in ("decision", "V4_pass", "V2_AGREE", "determinate", "gamma")})
for name, rep_dE, expect in (("all_pass", 0.001, "E1 (PASS)"), ("replica_0.10", 0.10, "NOT_E1 (FAIL)")):
    with tempfile.TemporaryDirectory() as t:
        P.RUN = Path(t) / "run"
        shutil.copytree(RUN0 / "units", P.RUN / "units")
        shutil.copy(RUN0 / "ledger.jsonl", P.RUN / "ledger.jsonl")
        shutil.copy(RUN0 / "P4_RESULTS.json", P.RUN / "P4_RESULTS.json")
        before = sha(P.RUN / "P4_RESULTS.json")
        scenario(-10.0, extra=True, rep_dE=rep_dE)
        O.report()
        out = P.G.rj(P.RUN / "P4_OPTION3_RESULTS.json")
        check(f"report_{name}", out["E1_verdict"] == expect and sha(P.RUN / "P4_RESULTS.json") == before and (P.RUN / "P4_OPTION3_BASE.json").exists(),
              {k: out[k] for k in ("E1_verdict", "E1_failed_criteria", "unperformed_or_indeterminate")})
with tempfile.TemporaryDirectory() as t:                                  # report before any Option-3 unit: NOT_DETERMINABLE, nothing failed
    P.RUN = Path(t) / "run"
    shutil.copytree(RUN0 / "units", P.RUN / "units")
    shutil.copy(RUN0 / "ledger.jsonl", P.RUN / "ledger.jsonl")
    O.report()
    out = P.G.rj(P.RUN / "P4_OPTION3_RESULTS.json")
    check("report_no_option3_units", out["E1_verdict"] == "E1_NOT_DETERMINABLE" and not out["E1_failed_criteria"], out["unperformed_or_indeterminate"])
P.RUN = RUN0
check("real_run_dir_untouched", not any((RUN0 / "units" / u).exists() for u in O.OPT3) and sha(RUN0 / "P4_RESULTS.json") == P4RES_SHA
      and not (RUN0 / "P4_OPTION3_BASE.json").exists())
P.G.wj(RUN0 / "NOQM_TESTS_OPTION3.json", {"n": len(R), "n_pass": sum(v["pass"] for v in R.values()), "results": R})
print(f"{sum(v['pass'] for v in R.values())}/{len(R)} PASS")
