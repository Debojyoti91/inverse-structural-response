"""D1 zero-QM test suite. Writes only ../run/TESTS_D1.json (and temporary directories under the system temp dir).

  rl_cdftrsp python -B d1_tests.py"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_common as C  # noqa: E402
import d1_specs as SP  # noqa: E402
import d1_analyse as AN  # noqa: E402

sys.path.insert(0, str(C.S31))
R = {}


def check(name, ok, detail=""):
    R[name] = {"pass": bool(ok), "detail": detail}


pred = C.rj(C.RUN / "PREDICTIONS_D1.json")
specs = C.rj(C.RUN / "SPECS_D1.json")["specs"]
screen_tz = C.rj(C.ROOT / "stage25/run/ACTUATOR_SCREEN.json")["triazine124"]
screen_py = C.rj(C.S31 / "reference/pyrimidine/ACTUATOR.json")

# T1 retentions reproduce the frozen screens
for name, scr in (("triazine124", screen_tz["top_single"]), ("pyrimidine", screen_py["top_single"])):
    fr = {t["label"]: t["retention"] for t in scr}
    for c in pred["parents"][name]["harmonic"]["coords"]:
        check(f"T1_retention_{name}_{c['label']}", c["label"] in fr and abs(c["retention"] - fr[c["label"]]) < 1e-9, f"{c['retention']} vs {fr.get(c['label'])}")
# T2 top settings reproduce the frozen ones
tz_top = next(c for c in pred["parents"]["triazine124"]["harmonic"]["coords"] if c["role"].startswith("ISR_TOP"))
py_top = next(c for c in pred["parents"]["pyrimidine"]["harmonic"]["coords"] if c["role"].startswith("ISR_TOP"))
check("T2_triazine_top_dcstar", abs(tz_top["dc_star"] - math.degrees(screen_tz["best_single_setting"]["clamp_change_full_target"][0])) < 1e-9 and abs(tz_top["dc_star"] - 2.56143) < 1e-5,
      tz_top["dc_star"])
check("T2_pyrimidine_top_dcstar", abs(py_top["dc_star"] - screen_py["dc_star"]) < 1e-9, py_top["dc_star"])
# T3/T4 strain identity and property check; T5 compliance identity (independent Cartesian route)
for name, P in pred["parents"].items():
    for c in P["harmonic"]["coords"]:
        check(f"T3_strain_identity_{name}_{c['label']}", abs(c["harmonic_strain_kcal"] - c["strain_check_dE1_over_r_kcal"]) < 1e-9 * max(1, c["harmonic_strain_kcal"]))
        check(f"T4_property_check_{name}_{c['label']}", abs(c["property_change_check"] - C.FMINUS_TARGET) < 1e-12)
        ic = c["identity_check"]
        check(f"T5_compliance_identity_{name}_{c['label']}", ic["rel_diff_dc"] < 1e-3 and ic["rel_diff_strain"] < 1e-3 and ic["abs_diff_retention"] < 1e-3, ic)
# T6 top ladders reproduce frozen values
check("T6_triazine_ladder", abs(pred["parents"]["triazine124"]["top_ladder_measured"]["L_E"]["ddelta_plus"] - (-13.31)) < 0.005)
ref = C.rj(C.S31 / "reference/pyrimidine/REFERENCE.json")
check("T6_pyrimidine_ladder", abs(pred["parents"]["pyrimidine"]["top_ladder_measured"]["L_E"]["ddelta_plus"] - ref["response"]["B3LYP"]["ddelta_plus"]) < 1e-9)
# T7 specs
uids = [s["uid"] for s in specs]
check("T7_unit_count", len(specs) == 50 and sum(s["arm"] == "descriptor" for s in specs) == 14 and sum(s["arm"] == "functional" for s in specs) == 36, len(specs))
check("T7_unique_uids", len(set(uids)) == len(uids))
check("T7_no_existing_units_repeated", not any(s["arm"] == "functional" and s["role"].startswith("ISR_TOP") for s in specs)
      and not any(s["arm"] == "descriptor" and s["parent"] == "triazine124" and s["role"].startswith("ISR_TOP") for s in specs))
check("T7_discriminating_frozen", pred["discriminating_frozen"] == {"triazine124": ["Angle(N2-N1-C6)", "Separation(N1...N4)"], "pyrimidine": []}, pred["discriminating_frozen"])
# T8 functional-arm starts and constraint texts (zero QM)
from isr31.qm import constraint_text  # noqa: E402
from isr31.units import resolve_start  # noqa: E402
ok8 = True
for s in specs:
    if s["arm"] != "functional":
        continue
    sym, x = resolve_start(s, C.RUN)
    t = constraint_text(s["clamp"]["atoms"], s["clamp"]["kind"], s["clamp"]["value"])
    want = ("angle" if s["clamp"]["kind"] == "angle" else "distance") + " " + " ".join(str(a + 1) for a in s["clamp"]["atoms"])
    ok8 &= sym[-1] == "H" and t.startswith("$set\n" + want) and abs(float(t.split()[-1]) - s["clamp"]["value"]) < 1e-7
    import numpy as np
    ok8 &= float(np.linalg.norm(x[-1] - x[s["site"]])) < 1.05
check("T8_functional_starts_and_constraints", ok8)
# T9 descriptor clamp values recomputed through the Stage-25 coordinate routine (fresh process per parent, temp run root)
for name in C.PARENTS:
    with tempfile.TemporaryDirectory() as td:
        code = ("import sys,os,json; sys.path.insert(0,%r); import d1_common as C; P=C.PARENTS[%r]; os.environ['STAGE23_SETUP_ROOT']=str(C.ROOT/P['setup_root']); "
                "os.environ['STAGE23_RUN_ROOT']=%r; sys.path.insert(0,str(C.ROOT/'stage23/scripts')); import s23_core as X; X.C_SET=tuple(X.C_SET)+(P['isr_name'],); "
                "sys.path.insert(0,str(C.ROOT/'stage25')); import s25_qm as Q25; import d1_desc_unit as D; S=X.system(P['isr_name']); "
                "sp=[s for s in json.load(open(str(C.RUN/'SPECS_D1.json')))['specs'] if s['arm']=='descriptor' and s['parent']==%r]; "
                "print(json.dumps([[s['uid'], D.coord_any(Q25,X,S,s['label'],S['r0'])[0]+s['sign']*s['dc_star']-s['clamp']['value']] for s in sp]))") % (str(HERE), name, td, name)
        p = subprocess.run([C.PY_QM, "-B", "-c", code], capture_output=True, text=True)
        try:
            diffs = json.loads(p.stdout.strip().splitlines()[-1])
            check(f"T9_descriptor_clamps_{name}", all(abs(d) < 1e-6 for _, d in diffs), diffs)
        except Exception as ex:                                         # noqa: BLE001
            check(f"T9_descriptor_clamps_{name}", False, p.stderr[-800:] + str(ex))


# T10 decision rules on synthetic outcomes (temporary run directories; nothing touches ../run)
def synth(td, ratio_fn, strain_scale=1.0, fminus_scale=1.0, fail=(), eff_boost=None):
    rd = Path(td)
    for s in specs:
        wd = rd / "units" / s["uid"]
        wd.mkdir(parents=True, exist_ok=True)
        if s["uid"] in fail:
            C.wj(wd / "result.json", {"uid": s["uid"], "status": "FAILED_TECHNICAL"}); continue
        P = pred["parents"][s["parent"]]
        h = next(c for c in P["harmonic"]["coords"] if c["label"] == s["label"])
        if s["arm"] == "descriptor":
            de = h["harmonic_strain_kcal"] * strain_scale * (eff_boost.get(s["label"], 1.0) if eff_boost else 1.0)
            C.wj(wd / "result.json", {"uid": s["uid"], "status": "DONE", "clamp_target": s["clamp"]["value"], "clamp_achieved": s["clamp"]["value"],
                                      "point": {"delta": {"fminus": s["sign"] * C.FMINUS_TARGET * fminus_scale, "ip": s["sign"] * h["pred_d_ip_eV"]}, "dE_kcal": de,
                                                "hole_from_homo": True, "S2_cation": 0.76},
                                      "structure_vs_R0": {"rms_displacement_A": h["pred_cart_rms_A"]}})
        else:
            top = P["top_ladder_measured"]["L_E"]["ddelta_plus"]
            dd = top * ratio_fn(s["parent"], h)
            val = {"minus": -dd, "zero": 0.0, "plus": dd}[s["ladder_point"]]
            par = C.PARENTS[s["parent"]]
            e = (val / C.HARTREE_KJ) if s["site_label"] == par["target_label"] else 0.0
            topm = P["top_ladder_measured"]["L_M"]["ddelta_plus"] / top
            C.wj(wd / "result.json", {"uid": s["uid"], "status": "DONE", "actuator": s["clamp"]["value"], "graph_preserved": True, "ring_planarity_A": 0.0,
                                      "L_geo_stability": {"internal_stable": True, "external_stable": True},
                                      "L_E": {"E_Eh": e, "converged": True, "homo_lumo_gap_eV": 5.0}, "L_M": {"E_Eh": e * topm, "converged": True},
                                      "mapping": {"proton_on_site": True}})
    return rd


def lam_ratio(parent, h):
    top = next(c for c in pred["parents"][parent]["harmonic"]["coords"] if c["role"].startswith("ISR_TOP"))
    return h["Lambda_deg"] / top["Lambda_deg"]


tz = C.rj(C.ROOT / "stage25/run/demo/triazine124_p_full/demo.json")["constrained_point"]
top_tz_unit = {"delta_fminus": C.FMINUS_TARGET, "dE_kcal": tz_top["harmonic_strain_kcal"]}      # synthetic: exact attainment for the comparator
scen = {"DESC": (lambda p, h: 1.0, "DESCRIPTOR_MEDIATION_FAVOURED"), "LPA": (lam_ratio, "LOCAL_ANGLE_FAVOURED"),
        "MID": (lambda p, h: 0.5 * (1 + lam_ratio(p, h)), "COMBINED"), "NEITHER": (lambda p, h: 2.2, "NEITHER_MODEL")}
for k, (fn, want) in scen.items():
    with tempfile.TemporaryDirectory() as td:
        out = AN.analyse(pred, specs, synth(td, fn), top_tz=top_tz_unit)
        check(f"T10_mech_{k}", out["E3_MECH"]["verdict"] == want, out["E3_MECH"]["verdict"])
        if k == "DESC":
            check("T10_hmap_supported", out["E1_H_MAP"]["verdict"] == "H_MAP_SUPPORTED", out["E1_H_MAP"]["n_pass"])
            check("T10_hsel_supported_under_DESC", all(v["verdict"].startswith("H_SEL_SUPPORTED") for v in out["E2_H_SEL"].values()), {k2: v["verdict"] for k2, v in out["E2_H_SEL"].items()})
with tempfile.TemporaryDirectory() as td:
    fail = [s["uid"] for s in specs if s["arm"] == "functional" and s["label"] in ("Angle(N2-N1-C6)",) and s["ladder_point"] == "plus"][:1]
    out = AN.analyse(pred, specs, synth(td, lam_ratio, fail=fail), top_tz=top_tz_unit)
    check("T10_failure_makes_inconclusive", out["E3_MECH"]["verdict"] == "INCONCLUSIVE" and out["E3_MECH"]["n_discriminating_determinate"] == 1, out["E3_MECH"]["verdict"])
with tempfile.TemporaryDirectory() as td:
    out = AN.analyse(pred, specs, synth(td, lambda p, h: 1.0, strain_scale=1.6), top_tz=top_tz_unit)
    check("T10_hmap_not_supported_on_strain", out["E1_H_MAP"]["verdict"] == "H_MAP_NOT_SUPPORTED", out["E1_H_MAP"]["n_pass"])
with tempfile.TemporaryDirectory() as td:   # heuristic coordinate made much cheaper -> more efficient than the top -> H_SEL_FAIL (pyrimidine)
    out = AN.analyse(pred, specs, synth(td, lambda p, h: 1.0, eff_boost={"Angle(C2-N3-C4)": 0.5}), top_tz=top_tz_unit)
    check("T10_hsel_fail_detected", out["E2_H_SEL"]["pyrimidine"]["verdict"] == "H_SEL_FAIL", out["E2_H_SEL"]["pyrimidine"]["verdict"])
# T11 driver refuses without approval / preflight
p = subprocess.run([C.PY_QM, "-B", str(HERE / "d1_run.py"), "run"], capture_output=True, text=True, cwd=str(C.S31), env={**os.environ, "PYTHONPATH": str(C.S31)})
check("T11_driver_refuses", p.returncode != 0 and "REFUSED" in (p.stdout + p.stderr), (p.stdout + p.stderr)[-300:])
check("T11_no_approval_file", not (C.RUN / "APPROVAL_D1.json").exists())
check("T11_no_unit_results", not (C.RUN / "units").exists())
# T12 compile
for f in ("d1_common.py", "d1_predict.py", "d1_specs.py", "d1_desc_unit.py", "d1_run.py", "d1_analyse.py", "d1_preflight.py"):
    try:
        compile((HERE / f).read_text(), f, "exec"); check(f"T12_compile_{f}", True)
    except Exception as ex:                                             # noqa: BLE001
        check(f"T12_compile_{f}", False, str(ex))

n_pass = sum(v["pass"] for v in R.values())
C.wj(Path(os.environ.get("D1_TESTS_OUT", str(C.RUN / "TESTS_D1.json"))), {"n": len(R), "n_pass": n_pass, "results": R})
print(f"{n_pass}/{len(R)} PASS")
for k, v in R.items():
    if not v["pass"]:
        print("FAIL", k, str(v["detail"])[:400])
