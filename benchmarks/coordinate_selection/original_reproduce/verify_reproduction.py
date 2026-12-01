"""Minimal zero-QM reproduction check for the release package. Writes only into the directory given by --scratch.

1. Mirror integrity: every archive_mirror file matches manifests/ARCHIVE_MIRROR_SHA256.json.
2. Stage-32 primary endpoint: re-runs the frozen evaluator in-process (raw-log verification on) on the mirrored
   QM records and compares every unit outcome and the summary with the archived evaluation RUN_001.json.
   (The evaluator's command-line entry point also re-hashes 621 archive files across Stages 10-31; only the full
   archive satisfies that check, so the in-process call is used here.)
3. Figures: re-renders the main and Extended Data figures from SOURCE_DATA into --scratch and compares the PNGs
   with FINAL_FIGURES (byte identity, else pixel identity; PDFs carry creation timestamps and are not compared).
Usage: python -B verify_reproduction.py --scratch /path/to/empty_dir
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

PKG = Path(__file__).resolve().parents[1]
PF = PKG.parent
MIR = PKG / "archive_mirror"
S32 = MIR / "stage32_isr_comparative_benchmark"
FIGS = [("ms_fig2_closure.py", "Figure2_full_ISR_closure"), ("ms_fig3_mechanism.py", "Figure3_collective_mechanism"),
        ("ms_fig4_limits.py", "Figure4_nonlinear_limits"), ("fig5_plot.py", "Figure5_prospective_heterocycles"),
        ("fig5_plot.py", "ExtendedData_selection_replay"), ("fig1_schematic.py", "Figure1_ISR_schematic")]
PUBLISHED_SUFFIX = {"Figure4_nonlinear_limits": "_v2", "Figure5_prospective_heterocycles": "_v2"}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check_mirror():
    man = json.loads((PKG / "manifests/ARCHIVE_MIRROR_SHA256.json").read_text())
    bad = [r for r, h in man["archive_mirror_files_sha256"].items() if not (MIR / r).is_file() or sha(MIR / r) != h]
    return {"files": len(man["archive_mirror_files_sha256"]), "mismatched": bad, "pass": not bad}


def check_evaluator():
    sys.path.insert(0, str(S32 / "phase2/analysis"))
    import evaluate_results as ev
    assert ev.ROOT == MIR, ev.ROOT
    study = json.loads((S32 / "phase2/FROZEN_STUDY.json").read_text())
    records = json.loads((S32 / "phase3/runs/records.json").read_text())
    fresh = ev.evaluate(study, records)
    archived = json.loads((S32 / "phase3/evaluation/RUN_001.json").read_text())
    diffs = []
    for a, b in zip(fresh["units"], archived["units"]):
        for k in ("unit_id", "outcome", "success", "failures"):
            if a.get(k) != b.get(k):
                diffs.append((b["unit_id"], k, a.get(k), b.get(k)))
    s_keys = [k for k in archived["summary"] if not isinstance(archived["summary"][k], (dict, list))]
    for k in s_keys:
        x, y = fresh["summary"].get(k), archived["summary"][k]
        if (isinstance(y, float) and abs(x - y) > 1e-9) or (not isinstance(y, float) and x != y):
            diffs.append(("summary", k, x, y))
    return {"units": len(fresh["units"]), "primary_verdict": fresh["summary"].get("primary_verdict"),
            "evidence_scope": fresh["evidence_scope"], "differences": diffs, "pass": not diffs and len(fresh["units"]) == len(archived["units"])}


def check_figures(scratch):
    from matplotlib.image import imread
    env = dict(os.environ, ISR_FIG_OUT=str(scratch), ISR_FIG_SUFFIX="", MPLBACKEND="Agg")
    out = {}
    for script in dict.fromkeys(s for s, _ in FIGS):
        r = subprocess.run([sys.executable, "-B", script], cwd=PKG / "figure_code", env=env, capture_output=True, text=True)
        if r.returncode:
            out[script] = {"error": r.stderr[-800:]}
    for _, stem in FIGS:
        new, old = scratch / f"{stem}.png", PF / "FINAL_FIGURES" / f"{stem}{PUBLISHED_SUFFIX.get(stem, '')}.png"
        if not new.exists():
            out[stem] = {"pass": False, "reason": "not produced"}; continue
        if sha(new) == sha(old):
            out[stem] = {"pass": True, "match": "byte-identical"}; continue
        a, b = imread(new), imread(old)
        same = a.shape == b.shape and np.array_equal(a, b)
        out[stem] = {"pass": bool(same), "match": "pixel-identical" if same else f"differs (shape {a.shape} vs {b.shape}, max {np.abs(a - b).max() if a.shape == b.shape else 'n/a'})"}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", type=Path, required=True)
    a = ap.parse_args()
    a.scratch.mkdir(parents=True, exist_ok=True)
    res = {"mirror": check_mirror(), "stage32_evaluator": check_evaluator(), "figures": check_figures(a.scratch.resolve())}
    res["all_pass"] = res["mirror"]["pass"] and res["stage32_evaluator"]["pass"] and all(v.get("pass") for v in res["figures"].values())
    (a.scratch / "REPRODUCTION_CHECK.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
