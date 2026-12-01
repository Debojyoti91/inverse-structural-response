"""No-QM tests for the Amendment-2 resume driver. Writes run/NOQM_TESTS_RESUME.json; synthetic gate tests use a scratch directory."""
import json, shutil, sys, tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4 as P            # noqa: E402
import p4_resume as RS    # noqa: E402

R = {}


def check(n, c, d=""):
    R[n] = {"pass": bool(c), "detail": str(d)[:300]}
    print(("PASS " if c else "FAIL ") + n, "" if c else d)


check("constants", (RS.CEIL, RS.STOP) == (25.0, 24.5) and (P.TAU, P.S_B, P.DTHETA) == (-6.66, -5.3034, 2.56143))
check("spent_is_tier1", abs(P.spent() - 6.8961599257257244) < 1e-9, P.spent())
check("no_T2_yet", not any((P.RUN / "units" / u).exists() for u in RS.T2 + RS.HS))
check("kept_neutrals_synN2", [P.kept_neutral(c)["uid"] for c in ("L21", "L23")] == ["T1_L21_s2", "T1_L23_s2"])
check("second_N2_start_triggered", P.needs_second_n2("L21") and P.needs_second_n2("L23"))
check("second_seed_is_synN4", P.cation_seed("L21", "T2_L21_N2_s2")["uid"] == "T1_L21_s1" and P.cation_seed("L23", "T2_L23_N2_s2")["uid"] == "T1_L23_s1")
pr = {u: RS.projection(u) for u in RS.T2 + RS.HS}
tot = P.spent() + sum(pr.values())
check("option2_central_fits_stop", tot <= RS.STOP, (tot, pr))
g0 = 2 * P.S_B * (P.kept_neutral("L21")["theta_N1N2C3_deg"] - P.TH0)
check("window_lower_bound", abs(g0 - (-17.93)) < 0.01, g0)
# synthetic gate decisions (scratch copy of the run dir with fake L21 cations)
K = P.HARTREE_KJ
RUN0 = P.RUN
for N, expect in ((-12.0, True), (-5.0, False), (-19.0, False), (+2.0, False)):
    with tempfile.TemporaryDirectory() as t:
        P.RUN = Path(t) / "run"
        shutil.copytree(RUN0 / "units", P.RUN / "units")
        e1 = -554.8
        for uid, e, site in (("T2_L21_N1_s1", e1, 0), ("T2_L21_N2_s1", e1 + (N + P.DELTA_TZ) / K, 1)):
            r = json.loads((RUN0 / "units" / "T1_L21_s2" / "result.json").read_text())
            r.update({"uid": uid, "charge": 1, "L_E": {**r["L_E"], "E_Eh": e}, "mapping": {"proton_on_site": True, "d_site_A": 1.02, "d_nearest_other_heavy_A": 2.0}})
            P.G.wj(P.RUN / "units" / uid / "result.json", r)
        g = RS.gate()
        check(f"gate_N{N}", g["pass"] is expect and abs(g["N_par"] - N) < 1e-6, g)
P.RUN = RUN0
check("run_dir_untouched", not any((P.RUN / "units" / u).exists() for u in RS.T2 + RS.HS))
P.G.wj(P.RUN / "NOQM_TESTS_RESUME.json", {"n": len(R), "n_pass": sum(v["pass"] for v in R.values()), "results": R, "projections": pr, "projected_total": tot})
print(f"{sum(v['pass'] for v in R.values())}/{len(R)} PASS; projected Option-2 total {tot:.2f}")
