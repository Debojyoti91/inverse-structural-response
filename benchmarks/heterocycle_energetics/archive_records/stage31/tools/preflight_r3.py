"""Release-3 / Q06-SENS preflight and post-run verification (zero QM; reads everything, writes only under run/release3/ and the two OK markers).
  pre   (1) freeze chain FREEZE_SHA256 -> R1 -> R1B2 -> R2 -> R3   (2) integrity31 verify
        (3) Release-1 report reproduction (frozen tools/preflight_r2.r1_report, output redirected to run/release3/preflight)
        (4) Release-2 results: release2.evaluate recomputed == RELEASE2_RESULTS.json (all fields except 'written')
        (5) suites as patched copies: regression, dry-run, Release-2 tests, Release-3 tests (outputs under run/release3/preflight)
        (6) run/pilot == run/release2/R1_PILOT_SNAPSHOT.json; run/release2 snapshot -> run/release3/R2_SNAPSHOT.json (written once)
        (7) machine state
        -> run/release3/preflight/PREFLIGHT_R3.json; PREFLIGHT_OK_R3.json and run/q06_sens/PREFLIGHT_OK_Q06SENS.json only if all pass
  post  freeze chain, integrity, run/pilot and run/release2 unchanged -> run/release3/preflight/POST_<time>.json"""
import hashlib
import json
import re
import subprocess
import sys
import time
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
ROOT = S31.parent
sys.path.insert(0, str(S31))
sys.path.insert(0, str(S31 / "tools"))
import preflight_r2 as P2  # noqa: E402  (frozen R2 preflight; only its functions are used, with outputs redirected)
from isr31 import config as K  # noqa: E402
from isr31.io import rj, wj  # noqa: E402

R3 = S31 / "run/release3"
QD = S31 / "run/q06_sens"
PF = R3 / "preflight"
PY = K.PY_QM
CHECKS = {}
ORDER = ["FREEZE_SHA256.json", "FREEZE_SHA256_R1.json", "FREEZE_SHA256_R1B2.json", "FREEZE_SHA256_R2.json", "FREEZE_SHA256_R3.json"]


def h(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check(name, ok, detail=""):
    CHECKS[name] = {"pass": bool(ok), "detail": detail}
    print(("PASS " if ok else "FAIL ") + name, "" if ok else str(detail)[:400])


def freeze_chain():
    latest, src = {}, {}
    for f in ORDER:
        p = S31 / "freeze" / f
        if p.exists():
            for k, v in rj(p)["files"].items():
                latest[k], src[k] = v, f
    bad = [k for k, v in latest.items() if not (ROOT / k).exists() or h(ROOT / k) != v]
    return {"n_files": len(latest), "manifests": [f for f in ORDER if (S31 / "freeze" / f).exists()], "mismatch": bad,
            "by_manifest": {f: sum(1 for k in src if src[k] == f) for f in ORDER}}


def tree(base):
    return {str(p.relative_to(ROOT)): h(p) for p in sorted(Path(base).rglob("*")) if p.is_file() and not p.is_symlink()}


def r2_results():
    from isr31 import release2 as R2
    new = R2.evaluate(write=False)
    old = rj(S31 / "run/release2/RELEASE2_RESULTS.json")
    new.pop("written"), old.pop("written")
    same = P2.close(json.loads(json.dumps(new, default=str)), old)
    check("R2_results_reproduced", same, "release2.evaluate differs from RELEASE2_RESULTS.json")


def suites():
    d = PF / "suites"
    out = {}
    for name, repl in (("test_regression.py", {'S31 / "run/tests/REGRESSION.json"': f'Path("{d}/REGRESSION.json")'}),
                       ("test_pipeline_dryrun.py", {'S31 / "run/tests/DRYRUN.json"': f'Path("{d}/DRYRUN.json")'})):
        rc, o = P2.run_patched(S31 / "tests" / name, d, {"S31 = Path(__file__).resolve().parents[1]": f'S31 = Path("{S31}")', **repl})
        m = re.search(r"(\d+)/(\d+) PASS", o)
        out[name] = m.group(0) if m else None
        check(f"suite_{name}", rc == 0 and m and m.group(1) == m.group(2), o[-1500:])
    for name in ("test_release2.py", "test_release3.py"):
        p = subprocess.run([PY, "-B", str(S31 / "tests" / name), str(d / name.replace(".py", ".json"))], cwd=str(S31), capture_output=True, text=True)
        m = re.search(r"(\d+)/(\d+) PASS", p.stdout)
        out[name] = m.group(0) if m else None
        check(f"suite_{name}", p.returncode == 0 and m and m.group(1) == m.group(2), p.stdout[-1500:] + p.stderr[-1500:])
    return out


def pre():
    PF.mkdir(parents=True, exist_ok=True)
    fc = freeze_chain()
    check("freeze_chain_latest_hashes_match", not fc["mismatch"] and "FREEZE_SHA256_R3.json" in fc["manifests"], fc)
    v, o = P2.integrity()
    check("integrity31_verify", v == "PASS", o)
    P2.PF = PF                                                         # redirect the frozen R1-report reproduction away from run/release2
    P2.CHECKS = CHECKS
    P2.check = check
    r1 = P2.r1_report()
    r2_results()
    su = suites()
    snap1 = rj(S31 / "run/release2/R1_PILOT_SNAPSHOT.json")["sha256"]
    check("R1_pilot_unchanged_since_R2_snapshot", tree(S31 / "run/pilot") == snap1)
    s2f = R3 / "R2_SNAPSHOT.json"
    cur2 = tree(S31 / "run/release2")
    if not s2f.exists():
        wj(s2f, {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "n_files": len(cur2), "sha256": cur2})
    check("R2_directory_matches_snapshot", rj(s2f)["sha256"] == cur2)
    mc = P2.machine()
    check("no_stage31_process_running", not mc["stage31_processes"], mc["stage31_processes"])
    check("swap_unused", "used = 0.00M" in mc["swap"], mc["swap"])
    check("low_power_mode_off", mc["low_power_mode"] in ("0", None), mc["low_power_mode"])
    out = {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "checks": CHECKS, "freeze_chain": fc, "release1": r1, "suites": su, "machine": mc,
           "verdict": "PASS" if all(c["pass"] for c in CHECKS.values()) else "FAIL"}
    wj(PF / "PREFLIGHT_R3.json", out)
    if out["verdict"] == "PASS":
        for f in (R3 / "PREFLIGHT_OK_R3.json", QD / "PREFLIGHT_OK_Q06SENS.json"):
            wj(f, {"written": out["written"], "n_checks": len(CHECKS), "preflight": "run/release3/preflight/PREFLIGHT_R3.json"})
    print("PREFLIGHT_R3", out["verdict"], f"{sum(c['pass'] for c in CHECKS.values())}/{len(CHECKS)}")


def post():
    fc = freeze_chain()
    check("freeze_chain_latest_hashes_match", not fc["mismatch"], fc)
    v, o = P2.integrity()
    check("integrity31_verify", v == "PASS", o)
    snap1 = rj(S31 / "run/release2/R1_PILOT_SNAPSHOT.json")["sha256"]
    check("R1_pilot_unchanged", tree(S31 / "run/pilot") == snap1)
    check("R2_directory_unchanged", tree(S31 / "run/release2") == rj(R3 / "R2_SNAPSHOT.json")["sha256"])
    out = {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "checks": CHECKS, "freeze_chain": fc,
           "verdict": "PASS" if all(c["pass"] for c in CHECKS.values()) else "FAIL"}
    wj(PF / f"POST_{time.strftime('%Y%m%dT%H%M%S')}.json", out)
    print("POST_R3", out["verdict"])


if __name__ == "__main__":
    {"pre": pre, "post": post}[sys.argv[1]]()
