"""No-QM tests for Amendment 4 (p4_conf.py). Writes run/NOQM_TESTS_CONF.json; synthetic tests use scratch copies of run/."""
import hashlib, json, shutil, sys, tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P           # noqa: E402
import p4_conf as CF     # noqa: E402

R = {}
K = P.HARTREE_KJ
RUN0 = P.RUN
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
SHA0 = {f: sha(RUN0 / f) for f in ("P4_RESULTS.json", "P4_OPTION3_RESULTS.json", "P4_OPTION3_BASE.json")}


def check(n, c, d=""):
    R[n] = {"pass": bool(c), "detail": str(d)[:400]}
    print(("PASS " if c else "FAIL ") + n, "" if c else d)


check("constants", (CF.CEIL, CF.STOP) == (45.10, 44.60) and abs(CF.COMPETITIVE - 5.708) < 0.01, CF.COMPETITIVE)
check("spent_is_option3_total", abs(P.spent() - 35.3075) < 0.001, P.spent())
check("no_conf_unit_yet", not any((RUN0 / "units" / u).exists() for u in CF.UNITS))
sym, x, ch, site, clamp, kind = CF.conf_input(CF.CV)
lab, dih = P.tbu_label(x)
s0, x0 = P.G.read_xyz(RUN0 / "units" / "T2_L21_N1_s1" / "opt.xyz")
check("start_is_synN4_N1H", lab == "syn-N4" and ch == 1 and site == 0 and sym[-1] == "H" and abs(np.linalg.norm(x[-1] - x[0]) - 1.02) < 1e-9, (lab, dih))
check("same_identity_and_map_as_original_N1H", sym == s0 and P.G.graph(sym, x) == P.G.graph(s0, x0))
check("clamps", CF.conf_input(CF.CVS)[4] == P.kept_neutral("L21")["theta_N1N2C3_deg"] and CF.conf_input(CF.CVF)[4] == P.TH0 and clamp is None)
pj = CF.project()
check("converged_branch_within_6", pj["branches_new_spend"]["converged_or_not_competitive"][1] <= 6.0, pj["branches_new_spend"])
check("lower_branch_central_fits", pj["branches_cumulative"]["lower"][0] <= CF.STOP, pj["branches_cumulative"])


def fake(uid, src, dE, rot, extra=None):
    r = json.loads((RUN0 / "units" / src / "result.json").read_text())
    base = P.res(src)
    pb = P.res("PB_L21_N1")["L_M"] if src == "T2_L21_N1_s1" else (base.get("L_M") or P.res("PB_L21_N1")["L_M"])
    r.update({"uid": uid, "L_E": {**r["L_E"], "E_Eh": r["L_E"]["E_Eh"] + dE / K}, "L_M": {**pb, "E_Eh": pb["E_Eh"] + dE / K}, "tBu_rotamer": rot,
              "E_Lgeo_Eh": r["E_Lgeo_Eh"] + dE / K, **(extra or {})})
    P.G.wj(P.RUN / "units" / uid / "result.json", r)


def scratch():
    t = tempfile.mkdtemp()
    P.RUN = Path(t) / "run"
    shutil.copytree(RUN0 / "units", P.RUN / "units")
    for f in ("ledger.jsonl", "P4_OPTION3_RESULTS.json"):
        shutil.copy(RUN0 / f, P.RUN / f)
    return t


for name, dE, rot, expect, comp in (("converged", 0.003, "syn-N2", "CONVERGED_TO_ORIGINAL", False), ("higher_comp", 2.0, "syn-N4", "DISTINCT_HIGHER", True),
                                    ("higher_noncomp", 7.0, "syn-N4", "DISTINCT_HIGHER", False), ("lower", -1.0, "syn-N4", "DISTINCT_LOWER", True)):
    t = scratch()
    fake(CF.CV, "T2_L21_N1_s1", dE, rot)
    c = CF.classify()
    check(f"classify_{name}", c["class"] == expect and c["competitive"] == comp and abs(c["dE_LE_kJ"] - dE) < 1e-6, c)
    CF.report()
    o = P.G.rj(P.RUN / "P4_CONF_RESULTS.json")
    if name in ("converged", "higher_comp", "higher_noncomp"):
        check(f"report_{name}", o["revised_conclusion"].startswith("E1_CONCLUSION_CONFORMATIONALLY_VALIDATED") and o["unchanged_vs_historical"], o["revised_conclusion"])
    else:
        check("report_lower_without_pair_unresolved", o["revised_conclusion"].startswith("E1_UNRESOLVED") and P.kept_cation("L21", "N1")["uid"] == "T2_L21_N1_s1", o["revised_conclusion"])
        fake(CF.CVS, "CS_L21_N1", -1.0, "syn-N4")
        fake(CF.CVF, "CF_L21_N1", -1.0, "syn-N4")
        hs = json.loads((RUN0 / "units" / "HS_L21_N1" / "result.json").read_text())
        hs["uid"] = CF.CVH
        P.G.wj(P.RUN / "units" / CF.CVH / "result.json", hs)
        CF.report()
        o = P.G.rj(P.RUN / "P4_CONF_RESULTS.json")
        d = o["conformer_consistent"]
        check("report_lower_full", o["revised_conclusion"] == "REVISED_E1_PASS" and abs(d["N_par"] - (-17.2787 + 1.0)) < 1e-3
              and abs(d["A_par"] - (-9.3287)) < 1e-3 and abs(d["sum"] - d["N_par"]) < 1e-9, (o["revised_conclusion"], d and {k: d[k] for k in ("N_par", "A_par", "gamma")}))
    shutil.rmtree(t)
P.RUN = RUN0
check("real_run_untouched", not any((RUN0 / "units" / u).exists() for u in CF.UNITS) and all(sha(RUN0 / f) == v for f, v in SHA0.items())
      and not (RUN0 / "P4_CONF_RESULTS.json").exists())
P.G.wj(RUN0 / "NOQM_TESTS_CONF.json", {"n": len(R), "n_pass": sum(v["pass"] for v in R.values()), "results": R})
print(f"{sum(v['pass'] for v in R.values())}/{len(R)} PASS")
