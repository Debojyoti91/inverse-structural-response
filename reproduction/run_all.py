"""Level-2 reproduction of the Science manuscript numbers (no quantum chemistry, no network, no HPC).

Usage:  python -m reproduction.run_all --out <new empty directory>

Writes RESULTS.csv (one row per manuscript quantity), RESULTS_SUMMARY.json, INPUT_SHA256.csv, MODULE_INPUTS.csv and
REPORT.md. Output files are deterministic (no timestamps); RUN_INFO.json records the environment.
Exit status is 0 only if no check FAILs.
"""
import argparse
import csv
import hashlib
import json
import platform
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from . import common
from . import (m01_framework, m02_triazine, m03_restraints, m04_selectivity, m05_compatibility, m06_nonlinear, m07_ksi,
               m08_benchmarks, m09_spectroscopy, m10_matrix_free)

MODULES = [m01_framework, m02_triazine, m03_restraints, m04_selectivity, m05_compatibility, m06_nonlinear, m07_ksi,
           m08_benchmarks, m09_spectroscopy, m10_matrix_free]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True, help="new or empty output directory")
    a = ap.parse_args(argv)
    out = Path(a.out).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit(f"output directory {out} is not empty")
    if common.REPO in out.parents or out == common.REPO:
        sys.exit("refusing to write inside the repository; choose an external output directory")
    out.mkdir(parents=True, exist_ok=True)
    np.seterr(all="raise")
    L = common.Ledger()
    errors = []
    for m in MODULES:
        common.set_current_module(m.__name__.rsplit(".", 1)[-1])
        try:
            m.run(L)
        except Exception as exc:  # recorded, never hidden
            errors.append((m.__name__, repr(exc)))
    # authoritative manuscript locations (manuscript-version data; the module's own string is kept as module_location)
    loc_file = common.PKG / "AUTHORITATIVE_LOCATIONS.csv"
    auth = {r["check_id"]: r for r in csv.DictReader(loc_file.open(newline=""))} if loc_file.exists() else {}
    for r in L.rows:
        r["module_location"] = r["manuscript_location"]
        if r["check_id"] in auth:
            r["manuscript_location"] = auth[r["check_id"]]["authoritative_location"]
    unlocated = [r["check_id"] for r in L.rows if r["check_id"] not in auth]
    fields = list(L.rows[0])
    with open(out / "RESULTS.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(L.rows)
    with open(out / "INPUT_SHA256.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["input", "sha256"])
        w.writerows(common.reads().items())
    with open(out / "MODULE_INPUTS.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["module", "input", "sha256"])
        allr = common.reads()
        for mod, lst in common.reads_by_module().items():
            w.writerows([mod, rel, allr[rel]] for rel in lst)
    res = Counter(r["result"] for r in L.rows)
    cls = Counter(r["status_class_name"] for r in L.rows)
    summ = {"n_rows": len(L.rows), "results": dict(sorted(res.items())), "status_classes": dict(sorted(cls.items())),
            "module_errors": errors, "failed_checks": [r["check_id"] for r in L.rows if r["result"] == "FAIL"],
            "documented_discrepancies": [r["check_id"] for r in L.rows if r["result"] == "DISCREPANCY"],
            "rows_without_authoritative_location": unlocated}
    (out / "RESULTS_SUMMARY.json").write_text(json.dumps(summ, indent=1, sort_keys=True) + "\n")
    lines = ["# Level-2 reproduction report", "", f"Rows: {len(L.rows)}", "", "| result | n |", "|---|---:|"]
    lines += [f"| {k} | {v} |" for k, v in sorted(res.items())] + ["", "| status class | n |", "|---|---:|"]
    lines += [f"| {k} | {v} |" for k, v in sorted(cls.items())]
    if errors:
        lines += ["", "## Module errors", ""] + [f"- {m}: {e}" for m, e in errors]
    if summ["documented_discrepancies"]:
        lines += ["", "## Documented discrepancies (printed value not reproduced; not counted as PASS)", ""]
        lines += [f"- {r['check_id']}: printed {r['published_value']}, reproduced {r['reproduced_value']} — {r['note']}"
                  for r in L.rows if r["result"] == "DISCREPANCY"]
    if summ["failed_checks"]:
        lines += ["", "## Failed checks", ""] + [f"- {c}" for c in summ["failed_checks"]]
    lines += ["", "PASS means the reproduced value rounds to the printed value (and agrees with the archived value where given).",
              "DISCREPANCY rows are documented mismatches between a printed value and its archived source; they need author review.",
              "NOT_COMPUTED rows are literature values, schematics, Level-3 quantities or unresolved items; they are not counted as reproduced."]
    (out / "REPORT.md").write_text("\n".join(lines) + "\n")
    info = {"python": sys.version.split()[0], "numpy": np.__version__, "platform": platform.platform(terse=True)}
    try:
        import scipy
        info["scipy"] = scipy.__version__
    except ImportError:
        pass
    import isr
    info["isr"] = isr.__version__
    info["results_csv_sha256"] = hashlib.sha256((out / "RESULTS.csv").read_bytes()).hexdigest()
    (out / "RUN_INFO.json").write_text(json.dumps(info, indent=1, sort_keys=True) + "\n")
    print(json.dumps(summ, indent=1, sort_keys=True))
    return 0 if not errors and not summ["failed_checks"] else 1


if __name__ == "__main__":
    sys.exit(main())
