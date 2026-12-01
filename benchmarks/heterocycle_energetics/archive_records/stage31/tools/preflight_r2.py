"""Release-2 preflight and post-run verification (zero QM; reads everything, writes only under stage31/run/release2/).
  pre   (1) freeze chain FREEZE_SHA256 -> R1 -> R1B2 (-> R2 if present): every file matches the latest manifest that lists it
        (2) tools/integrity31.py verify (Stages 0-30)
        (3) Release-1 report: patched copies of run/pilot/report/collect_r1.py and account_r1.py (outputs redirected) reproduce
            RELEASE1_REPORT.json; the corrected sleep parse (isr31.ops2) reproduces its 'sleep_corrected' block; headline numbers in
            RELEASE1_REPORT.md are recomputed from the ledgers and units
        (4) restart / mechanics suites: patched copies of tests/test_regression.py and tests/test_pipeline_dryrun.py (outputs redirected,
            so the R1-B2-frozen run/tests/*.json are not rewritten) and tests/test_release2.py
        (5) snapshot of every file under run/pilot -> run/release2/R1_PILOT_SNAPSHOT.json (written once)
        (6) machine state: power, lid, swap, no Stage-31 unit process running
        -> run/release2/preflight/PREFLIGHT.json; PREFLIGHT_OK.json only if every check passes
  post  run/pilot unchanged against the snapshot, freeze chain, integrity -> run/release2/preflight/POST_<time>.json"""
import hashlib
import json
import math
import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
ROOT = S31.parent
sys.path.insert(0, str(S31))
from isr31 import config as K, ops2 as O  # noqa: E402
from isr31.io import read_jsonl, rj, wj  # noqa: E402

R2 = S31 / "run/release2"
PF = R2 / "preflight"
PY = K.PY_QM
CHECKS = {}


def h(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check(name, ok, detail=""):
    CHECKS[name] = {"pass": bool(ok), "detail": detail}
    print(("PASS " if ok else "FAIL ") + name, "" if ok else str(detail)[:400])


def freeze_chain():
    order = ["FREEZE_SHA256.json", "FREEZE_SHA256_R1.json", "FREEZE_SHA256_R1B2.json", "FREEZE_SHA256_R2.json"]
    latest, src = {}, {}
    for f in order:
        p = S31 / "freeze" / f
        if p.exists():
            for k, v in rj(p)["files"].items():
                latest[k], src[k] = v, f
    bad = [k for k, v in latest.items() if not (ROOT / k).exists() or h(ROOT / k) != v]
    return {"n_files": len(latest), "manifests": [f for f in order if (S31 / "freeze" / f).exists()], "mismatch": bad,
            "by_manifest": {f: sum(1 for k in src if src[k] == f) for f in order}}


def close(a, b, tol=1e-9):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k], tol) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        try:
            return math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol)
        except (TypeError, ValueError):
            return False
    return a == b


def run_patched(src: Path, out_dir: Path, replacements: dict, args=()):
    """Copy a script with its output path(s) redirected; run it with the frozen interpreter; return (returncode, stdout+stderr)."""
    txt = src.read_text()
    for a, b in replacements.items():
        if a not in txt:
            raise RuntimeError(f"pattern not found in {src.name}: {a}")
        txt = txt.replace(a, b)
    out_dir.mkdir(parents=True, exist_ok=True)
    cp = out_dir / f"_patched_{src.name}"
    cp.write_text(txt)
    p = subprocess.run([PY, "-B", str(cp), *args], cwd=str(S31), capture_output=True, text=True, env={"PYTHONPATH": str(S31), "PATH": "/usr/bin:/bin:/usr/sbin:/sbin"})
    return p.returncode, p.stdout[-4000:] + p.stderr[-4000:]


def r1_report():
    stored = rj(S31 / "run/pilot/RELEASE1_REPORT.json")
    d = PF / "r1_repro"
    rc1, o1 = run_patched(S31 / "run/pilot/report/collect_r1.py", d, {'OUT = Path(__file__).parent / "r1_collect.json"': f'OUT = Path("{d}/r1_collect.json")'})
    rc2, o2 = run_patched(S31 / "run/pilot/report/account_r1.py", d, {'OUT = Path(__file__).parent / "r1_account.json"': f'OUT = Path("{d}/r1_account.json")'})
    check("R1_collect_script_runs", rc1 == 0, o1)
    check("R1_account_script_runs", rc2 == 0, o2)
    if rc1 == 0:
        col = json.loads((d / "r1_collect.json").read_text())
        check("R1_report_collect_reproduced", close(col["groups"], stored["collect"]["groups"]))
    if rc2 == 0:
        acc = json.loads((d / "r1_account.json").read_text())
        keys = ("by_phase", "total", "first_start", "last_end", "guard", "spent_all_ledgers", "low_cpu_over_wall", "battery_units")
        check("R1_report_accounting_reproduced", all(close(acc[k], stored["accounting"][k]) for k in keys),
              [k for k in keys if not close(acc[k], stored["accounting"][k])])
    # corrected sleep parse (ops2) against the stored sleep_corrected block
    sc = stored["sleep_corrected"]
    arch = R2 / "pmset_2026-10-22.log"                          # archived by tools/r1_sleep_correction.py (pmset logs rotate)
    t_rep = datetime.fromtimestamp((S31 / "run/pilot/RELEASE1_REPORT.json").stat().st_mtime)
    iv = [x for x in O.sleep_intervals(O.parse_pmset(arch.read_text() if arch.exists() else O.pmset_text()))
          if x[0] >= datetime(2026, 10, 22, 11, 0) and x[1] <= t_rep]   # the window of the stored Release-1 parse (11:00 to the report)
    F = "%Y-%m-%dT%H:%M:%S"
    iv_s = [(a.strftime(F), b.strftime(F)) for a, b, _ in iv]
    check("R1_sleep_intervals_reproduced_by_ops2", iv_s == [(a, b) for a, b, _ in sc["intervals"]], (iv_s, sc["intervals"]))
    led = read_jsonl(S31 / "run/pilot/ledger.jsonl")
    units, tot = [], 0.0
    for x in led:
        if x["wall_s"] <= 0:
            continue
        ov = O.overlap_s(datetime.strptime(x["start_time"], F), datetime.strptime(x["end_time"], F), iv)
        if ov > 0:
            units.append([x["uid"], int(ov), int(x["wall_s"]), round(x["cpu_over_wall"], 2), round(x["alloc_core_h"], 3), round(x["cpu_core_h"], 3)])
            tot += ov / 3600 * x["threads"]
    check("R1_sleep_overlap_reproduced_by_ops2", units == sc["units"] and abs(tot - sc["alloc_during_sleep"]) < 1e-9, (units, tot, sc["alloc_during_sleep"]))
    # headline numbers in the Markdown report, recomputed
    md = (S31 / "RELEASE1_REPORT.md").read_text()
    ref = read_jsonl(K.REF / "pyrimidine" / "isr_run" / "ledger.jsonl")
    alloc = sum(x["alloc_core_h"] for x in led) + sum(x["alloc_core_h"] for x in ref)
    cpu = sum(x["cpu_core_h"] for x in led) + sum(x["cpu_core_h"] for x in ref)
    res = {p.parent.name: rj(p)["status"] for p in (S31 / "run/pilot/units").glob("*/result.json")}
    heads = {"alloc_65.895": f"{alloc:.3f}" == "65.895" and "65.895" in md, "cpu_58.598": f"{cpu:.3f}" == "58.598" and "58.598" in md,
             "ledger_rows_112": len(led) + len(ref) == 112 and "112 ledger rows" in md,
             "no_failed_or_not_run": not any(s in ("FAILED_TECHNICAL", "NOT_RUN_BUDGET", "NOT_APPLICABLE") for s in res.values()),
             "sleep_charge_3.23": f"{tot:.2f}" == "3.23" and "3.23 allocated core-h" in md}
    col = json.loads((d / "r1_collect.json").read_text()) if rc1 == 0 else stored["collect"]
    for grp in ("G1", "G2"):
        for c, r in col["groups"][grp]["candidates"].items():
            N = r["tier2"].get("N")
            if N is not None:
                s = f"{N:+.2f}".replace("-", "−") if N < 0 else f"+{N:.2f}"
                heads[f"N_{c}"] = f"**{s}**" in md
    check("R1_report_headline_numbers", all(heads.values()), {k: v for k, v in heads.items() if not v})
    return {"alloc": alloc, "cpu": cpu, "rows": len(led) + len(ref), "sleep_alloc": tot, "heads": heads}


def suites():
    d = PF / "suites"
    out = {}
    for name, repl in (("test_regression.py", {'S31 / "run/tests/REGRESSION.json"': f'Path("{d}/REGRESSION.json")'}),
                       ("test_pipeline_dryrun.py", {'S31 / "run/tests/DRYRUN.json"': f'Path("{d}/DRYRUN.json")'})):
        txt_repl = {"S31 = Path(__file__).resolve().parents[1]": f'S31 = Path("{S31}")', **repl}
        rc, o = run_patched(S31 / "tests" / name, d, txt_repl)
        m = re.search(r"(\d+)/(\d+) PASS", o)
        out[name] = {"rc": rc, "result": m.group(0) if m else None}
        check(f"suite_{name}", rc == 0 and m and m.group(1) == m.group(2), o[-1500:])
    p = subprocess.run([PY, "-B", str(S31 / "tests/test_release2.py"), str(R2 / "tests/RELEASE2_TESTS.json")], cwd=str(S31), capture_output=True, text=True)
    m = re.search(r"(\d+)/(\d+) PASS", p.stdout)
    out["test_release2.py"] = {"rc": p.returncode, "result": m.group(0) if m else None}
    check("suite_test_release2.py", p.returncode == 0 and m and m.group(1) == m.group(2), p.stdout[-1500:] + p.stderr[-1500:])
    return out


def pilot_manifest():
    base = S31 / "run/pilot"
    return {str(p.relative_to(ROOT)): h(p) for p in sorted(base.rglob("*")) if p.is_file() and not p.is_symlink()}


def machine():
    st = O.power_state2()
    sw = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout.strip()
    ps = subprocess.run(["ps", "-axo", "pid=,command="], capture_output=True, text=True).stdout
    live = [l.strip() for l in ps.splitlines() if "isr31.cli unit" in l or "isr31.release" in l]
    lpm = subprocess.run(["pmset", "-g"], capture_output=True, text=True).stdout
    m = re.search(r"powermode\s+(\d)", lpm) or re.search(r"lowpowermode\s+(\d)", lpm)
    return {"power": st, "swap": sw, "stage31_processes": live, "low_power_mode": m.group(1) if m else None}


def integrity():
    p = subprocess.run([PY, "-B", str(S31 / "tools/integrity31.py"), "verify"], cwd=str(S31), capture_output=True, text=True)
    m = re.search(r'"verdict": "(\w+)"', p.stdout)
    return (m.group(1) if m else None), p.stdout[-1500:]


def pre():
    PF.mkdir(parents=True, exist_ok=True)
    fc = freeze_chain()
    check("freeze_chain_latest_hashes_match", not fc["mismatch"], fc)
    v, o = integrity()
    check("integrity31_verify", v == "PASS", o)
    r1 = r1_report()
    su = suites()
    snap = R2 / "R1_PILOT_SNAPSHOT.json"
    man = pilot_manifest()
    if not snap.exists():
        wj(snap, {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "n_files": len(man), "sha256": man,
                  "ledger_lines": len(read_jsonl(S31 / "run/pilot/ledger.jsonl"))})
    check("R1_pilot_snapshot_matches", rj(snap)["sha256"] == man, "run/pilot differs from the snapshot")
    mc = machine()
    check("no_stage31_process_running", not mc["stage31_processes"], mc["stage31_processes"])
    check("swap_unused", "used = 0.00M" in mc["swap"], mc["swap"])
    check("low_power_mode_off", mc["low_power_mode"] in ("0", None), mc["low_power_mode"])
    out = {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "checks": CHECKS, "freeze_chain": fc, "release1": r1, "suites": su, "machine": mc,
           "verdict": "PASS" if all(c["pass"] for c in CHECKS.values()) else "FAIL"}
    wj(PF / "PREFLIGHT.json", out)
    if out["verdict"] == "PASS":
        wj(R2 / "PREFLIGHT_OK.json", {"written": out["written"], "n_checks": len(CHECKS), "preflight": "run/release2/preflight/PREFLIGHT.json"})
    print("PREFLIGHT", out["verdict"], f"{sum(c['pass'] for c in CHECKS.values())}/{len(CHECKS)}")


def post():
    fc = freeze_chain()
    check("freeze_chain_latest_hashes_match", not fc["mismatch"], fc)
    v, o = integrity()
    check("integrity31_verify", v == "PASS", o)
    snap = rj(R2 / "R1_PILOT_SNAPSHOT.json")["sha256"]
    man = pilot_manifest()
    diff = {"changed": [k for k in snap if k in man and man[k] != snap[k]], "missing": [k for k in snap if k not in man], "added": [k for k in man if k not in snap]}
    check("R1_pilot_unchanged", not any(diff.values()), diff)
    out = {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "checks": CHECKS, "freeze_chain": fc, "pilot_diff": diff,
           "verdict": "PASS" if all(c["pass"] for c in CHECKS.values()) else "FAIL"}
    wj(PF / f"POST_{time.strftime('%Y%m%dT%H%M%S')}.json", out)
    print("POST", out["verdict"])


if __name__ == "__main__":
    {"pre": pre, "post": post}[sys.argv[1]]()
