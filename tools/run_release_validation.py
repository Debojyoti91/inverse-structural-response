"""Run the documented Level-1/Level-2 checks with a given interpreter and record the outcomes.

Intended for a clean environment created as documented in README.md. Writes the JSON summary to --out
(by default validation/FINAL_RELEASE_VALIDATION_RUN.json). No quantum chemistry is run.

Usage: python tools/run_release_validation.py [--python <interpreter>] [--figures] [--out <json>]
"""
import argparse
import json
import os
import platform
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(cmd, env):
    t = time.time()
    r = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True)
    return {"cmd": " ".join(str(c) for c in cmd), "returncode": r.returncode, "seconds": round(time.time() - t, 1),
            "stdout_tail": r.stdout[-2500:], "stderr_tail": r.stderr[-1500:]}


def pytest_counts(text):
    m = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|errors?|deselected|xfailed)", text)}
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--figures", action="store_true")
    ap.add_argument("--out", type=Path, default=ROOT / "validation/FINAL_RELEASE_VALIDATION_RUN.json")
    ap.add_argument("--figure-out", type=Path, default=ROOT / "build/figures")
    a = ap.parse_args()
    py = a.python
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    steps = {}
    steps["versions"] = run([py, "-c", "import sys,numpy,scipy,isr;print(sys.version.split()[0],numpy.__version__,scipy.__version__,isr.__version__,isr.__file__)"], env)
    steps["unit_tests"] = run([py, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests", "-m", "not regression"], env)
    steps["regression_tests"] = run([py, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests", "-m", "regression"], env)
    for k in ("unit_tests", "regression_tests"):
        steps[k]["counts"] = pytest_counts(steps[k]["stdout_tail"])
    for ex in sorted((ROOT / "examples").glob("*.py")):
        steps[f"example:{ex.name}"] = run([py, str(ex.relative_to(ROOT))], env)
    steps["numerical_reproduction"] = run([py, "tools/reproduce_manuscript_numbers.py"], env)
    steps["l21_audit"] = run([py, "benchmarks/heterocycle_energetics/l21_dependency_audit.py", "--out", str(a.figure_out.parent / "l21_check.json")], env)
    if a.figures:
        steps["figures"] = run([py, "figures/reproduce_figures.py", "--out", str(a.figure_out)], env)
        fj = a.figure_out / "FIGURE_REPRODUCTION.json"
        if fj.exists():
            d = json.loads(fj.read_text())
            steps["figures"]["comparisons"] = {k: v["comparison"]["status"] for k, v in d["figures"].items()}
    out = {"repository_root_basename": ROOT.name, "platform": platform.platform(), "python": py.split("/")[-3:] if "/" in py else py,
           "date": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "steps": steps,
           "all_returncodes_zero": all(s["returncode"] == 0 for s in steps.values())}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    for k, s in steps.items():
        extra = s.get("counts") or s.get("comparisons") or ""
        print(f"{k:45s} rc={s['returncode']} {s['seconds']:6.1f}s {extra if extra else ''}")
    return 0 if out["all_returncodes_zero"] else 1


if __name__ == "__main__":
    sys.exit(main())
