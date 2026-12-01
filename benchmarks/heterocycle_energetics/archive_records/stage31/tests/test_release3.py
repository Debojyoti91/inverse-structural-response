"""Release-3 tests (zero QM; scratch directories; the real run/pilot and run/release2 are only read).
  rl_cdftrsp python -B stage31/tests/test_release3.py [out.json]     (default output: stage31/run/release3/tests/RELEASE3_TESTS.json)"""
import json
import shutil
import sys
import tempfile
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(S31))
from isr31 import config as K, dryrun as DR, release2 as R2, release3 as R3, units as U  # noqa: E402
from isr31.io import read_jsonl, read_xyz, rj, sha256, wj, write_xyz  # noqa: E402
from isr31.qm import MockBackend  # noqa: E402

RES = {}
REF0 = K.REF
AC = lambda: {"ok": True, "ac": True, "pct": 100, "lid_closed": False}


def check(name, cond, detail=""):
    RES[name] = {"pass": bool(cond), "detail": str(detail)[:600]}
    print(("PASS " if cond else "FAIL ") + name, "" if cond else str(detail)[:600])


def launcher(rd):
    def launch(spec):
        wj(rd / "specs" / f"{spec['uid']}.json", spec)
        U.run_unit(spec, MockBackend(actuator=(1, 2, 3)) if spec["family"] == "pyrimidine" else MockBackend(), rd)
        return None
    return launch


def run_blocks(rd, bl, ub=0.1, stop=31.5):
    return R2.BlockRunner(rd, bl, {s["uid"]: ub for _, sp in bl for s in sp}, stop + 0.5, stop, launcher(rd), power=AC, poll_s=0,
                          sleeper=lambda s: None, live_pid=lambda a, b: None).run()


def tree(d):
    return {str(p.relative_to(d)): sha256(p) for p in Path(d).rglob("*") if p.is_file()}


# ---------------------------------------------------------------------- real plan (read-only)
bl = R3.blocks3()
uids = [s["uid"] for _, sp in bl for s in sp]
check("S1_real_plan_12_units_T01_T02_only", len(uids) == 12 and {s["candidate"] for _, sp in bl for s in sp} == {"T01", "T02"}, uids)
check("S2_specs_equal_frozen_t3cert_specs", all(R2.strip_provenance(s) == f for (g, c), (_, sp) in zip(R3.ORDER3, bl)
                                                 for s, f in zip(sp, R3.campaign3(g).t3cert_specs(c))))
check("S3_seed_geometry_is_release1_record", all(read_xyz(K.ROOT / s["start"]["from_dir"] / "opt.xyz")[1].tolist()
                                                  == read_xyz(R2.PILOT / "units" / s["start"]["from_unit"] / "opt.xyz")[1].tolist() for _, sp in bl for s in sp))
g = R3.guard_table3()
check("S4_bounded_total_ub_within_threshold", sum(g["block_ub"].values()) <= 31.5 and all(v["ub_core_h"] >= v["central_core_h"] * 0.5 for v in g["units"].values()),
      g["block_ub"])
sens = R3.q06_spec()
check("S5_q06_s1_specs_from_frozen_json", [s["uid"] for s in R3.q06_s1(sens)] == ["T2S_Q06_N3_s2", "T2S_Q06_N1_s2"]
      and all(s["start"]["from_unit"] == "T1_Q06_s2" for s in R3.q06_s1(sens)))
check("S6_q06_not_in_certification_plan", not any("Q06" in u for u in uids))

# ---------------------------------------------------------------------- approvals
with tempfile.TemporaryDirectory() as t:
    for name, tier, order in (("APPROVAL_R3.json", "3b", R3.ORDER3), ("APPROVAL_Q06SENS.json", "Q06-SENS", R3.QORDER)):
        try:
            R3.approval(t, name, tier, order)
            check(f"A_{name}_refused_without_file", False)
        except SystemExit as e:
            check(f"A_{name}_refused_without_file", "no approval" in str(e))
    wj(Path(t) / "APPROVAL_R3.json", {"tier": "3b", "scope": {"order": [["G1", "T01"], ["G1", "T02"], ["G1", "T03"]]}})
    try:
        R3.approval(t, "APPROVAL_R3.json", "3b", R3.ORDER3)
        check("A_scope_mismatch_refused", False)
    except SystemExit as e:
        check("A_scope_mismatch_refused", "does not match" in str(e))

# ---------------------------------------------------------------------- E2E on the mock backend (mock pilot, mock Release 2, then Release 3)
with tempfile.TemporaryDirectory() as t:
    DR.run("G2", t)
    DR.run("G1", t)
    pilot, r2, r3, qd = Path(t) / "pilot", Path(t) / "release2", Path(t) / "release3", Path(t) / "q06_sens"
    out2 = run_blocks(r2, R2.blocks(pilot))
    h_pilot, h_r2 = tree(pilot), tree(r2)
    bl3 = R3.blocks3(pilot, r2)
    check("E1_mock_plan_equals_frozen", all(R2.strip_provenance(s) == f for (gg, c), (_, sp) in zip(R3.ORDER3, bl3)
                                             for s, f in zip(sp, R3.campaign3(gg, pilot, r2, None).t3cert_specs(c))))
    out3 = run_blocks(r3, bl3)
    st = {s["uid"]: rj(r3 / "units" / s["uid"] / "result.json")["status"] for _, sp in bl3 for s in sp}
    check("E1_all_tier3b_units_done", out2 == out3 == "DONE" and set(st.values()) == {"DONE"}, (out2, out3, st))
    ev = R3.evaluate(pilot, r2, r3, write=False)
    for c in ("T01", "T02"):
        r = ev["candidates"][c]
        un = [k for k, v in r["criteria"].items() if v["status"] == "UNPERFORMED"]
        check(f"E1_{c}_every_criterion_performed", not un and r["N_pbe0"] is not None and r["thermo"] and r["replica_dE_kJ"] is not None
              and len(r["hessians"]) == 3, (un, r["verdict"]))
        check(f"E1_{c}_certified_only_if_all_pass", r["certified_E1"] == all(v["status"] == "PASS" for v in r["criteria"].values()), r["verdict"])
        check(f"E1_{c}_conformer_report", "N_population_electronic_298" in r["conformers"])
    check("E1_release1_and_release2_untouched", tree(pilot) == h_pilot and tree(r2) == h_r2)
    n = len(read_jsonl(r3 / "ledger.jsonl"))
    out3b = run_blocks(r3, bl3)
    check("E1_rerun_repeats_nothing", out3b == "DONE" and len(read_jsonl(r3 / "ledger.jsonl")) == n)

    # ---- Q06-SENS on the mock: S1, the S2 rule in both branches, isolation
    s1 = []
    for s in R3.q06_s1(sens):
        s["start"]["from_dir"] = str(pilot / "units" / "T1_Q06_s2")
        s1.append(s)
    h_pilot, h_r2 = tree(pilot), tree(r2)
    out = run_blocks(qd, [("S1", s1)], stop=3.5)
    check("Q1_s1_done_in_own_directory", out == "DONE" and all((qd / "units" / s["uid"] / "result.json").exists() for s in s1)
          and not (pilot / "units" / "T2S_Q06_N3_s2").exists())
    camp = R2.campaign_at("G2", pilot)
    fam = camp.fam
    # force the branches with synthetic L_E energies on copies (the frozen s1 units are never modified)
    for branch, shift in (("changed", -50.0), ("unchanged", +50.0)):
        qd2 = Path(t) / f"q_{branch}"
        for site in ("N3", "N1"):
            src = qd / "units" / f"T2S_Q06_{site}_s2"
            dst = qd2 / "units" / f"T2S_Q06_{site}_s2"
            shutil.copytree(src, dst)
            r = rj(dst / "result.json")
            base = rj(pilot / "units" / f"T2_Q06_{site}_s1" / "result.json")["L_E"]["E_Eh"]
            r["L_E"]["E_Eh"] = base + (shift if site == "N3" else 50.0) / K.HARTREE_KJ
            wj(dst / "result.json", r)
            sym, x = read_xyz(dst / "opt.xyz")
            x[-1] = x[-1] + 0.3                                          # distinct structure from the s1 minimum
            write_xyz(dst / "opt.xyz", sym, x, "synthetic")
        sp, dec = R3.q06_s2_specs(pilot, qd2)
        if branch == "changed":
            o = camp.t2_outcome("Q06")
            cs = next(s for s in sp if s["uid"] == "SENS_CS_Q06_N3")
            cf = next(s for s in sp if s["uid"] == "SENS_CF_Q06_N3")
            cfn = next(s for s in sp if s["uid"] == "SENS_CFN_Q06_s2")
            check("Q2_rule_triggers_on_changed_site_only", dec["changed_sites"] == ["N3"] and len(sp) == 3, dec)
            check("Q2_s2_specs_follow_frozen_t3c_logic", cs["start"]["from_unit"] == "T1_Q06_s2" and abs(cs["clamp"]["value"] - o["c"]) < 1e-12
                  and cf["start"]["from_unit"] == "SENS_CFN_Q06_s2" and abs(cf["clamp"]["value"] - fam.c0) < 1e-12 and cfn["charge"] == 0
                  and all(s["sp"] == ["b3lyp", "pbe0"] and s["stability"] for s in sp))
            out = run_blocks(qd2, [("S1", [json.loads(json.dumps(x)) for x in s1]), ("S2", sp)], stop=3.5)
            wj(qd2 / "S2_DECISION.json", {**dec, "s2_units": [s["uid"] for s in sp]})
            qe = R3.q06_evaluate(pilot, r2, qd2, write=False)
            check("Q3_changed_branch_evaluated", qe["status"] == "DONE" and qe["reading_rotamer_artefact"] in ("CONFIRMED", "NOT_CONFIRMED")
                  and isinstance(qe.get("S2_decomposition"), dict) and qe.get("reading_A") in ("A-stable", "A-sensitive"), qe.get("S2_decomposition"))
        else:
            check("Q2_rule_silent_when_unchanged", dec["changed_sites"] == [] and sp == [], dec)
            wj(qd2 / "S2_DECISION.json", {**dec, "s2_units": []})
            qe = R3.q06_evaluate(pilot, r2, qd2, write=False)
            check("Q3_unchanged_branch_reading", qe["status"] == "DONE" and qe["reading_rotamer_artefact"] == "NOT_CONFIRMED"
                  and qe["reading_A"].startswith("NOT_APPLICABLE"), qe.get("reading_A"))
    check("Q4_label_outside_group2", "outside every Group-2 classification" in qe["label"])
    check("Q4_frozen_records_untouched", tree(pilot) == h_pilot and tree(r2) == h_r2)
K.REF = REF0

out_f = Path(sys.argv[1]) if len(sys.argv) > 1 else S31 / "run/release3/tests/RELEASE3_TESTS.json"
wj(out_f, {"n": len(RES), "n_pass": sum(v["pass"] for v in RES.values()), "results": RES})
print(f"{sum(v['pass'] for v in RES.values())}/{len(RES)} PASS")
