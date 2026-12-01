"""Read-only release check: manifest, coverage, frozen predictions, KSI manifest, hygiene scan, portable paths.

Exit status 0 only if every check passes. Writes nothing inside the repository.
"""
import csv
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tools"))
sys.dont_write_bytecode = True
from isr.io import verify_sha256_manifest  # noqa: E402
import make_manifest  # noqa: E402
import scan_release  # noqa: E402


def main():
    res = {}
    m = verify_sha256_manifest(ROOT / "MANIFEST_SHA256.txt", ROOT)
    listed = {ln.split(None, 1)[1] for ln in (ROOT / "MANIFEST_SHA256.txt").read_text().splitlines() if ln.strip()}
    present = {rel for rel, _ in make_manifest.release_files()}
    res["manifest"] = {"ok": m["ok"], "mismatched": m["mismatched"], "missing": m["missing"],
                       "unlisted": sorted(present - listed), "pass": not (m["mismatched"] or m["missing"] or present - listed)}
    rows = list(csv.DictReader(open(ROOT / "validation/MANUSCRIPT_COVERAGE.csv")))
    res["coverage"] = {"items": len(rows), "pass": len(rows) == 47 and all(r["source_data"] and r["validation_status"] for r in rows)}
    fz = json.loads((ROOT / "provenance/FROZEN_PREDICTION_VERIFICATION.json").read_text())
    res["frozen_predictions"] = {"records": len(fz["records"]), "pass": fz["all_release_copies_identical_to_archive"] and fz["all_listed_digests_match"]}
    k = verify_sha256_manifest(ROOT / "benchmarks/ksi_electrostatics/ksi_release/MANIFEST_SHA256.txt")
    res["ksi_release_manifest"] = {"ok": k["ok"], "pass": k["ok"] == 551 and not k["mismatched"] and not k["missing"]}
    with tempfile.TemporaryDirectory() as td:
        s = scan_release.main(Path(td) / "scan.json")
    res["hygiene_scan"] = {"blocking": s["blocking"], "pass": s["pass"]}
    res["all_pass"] = all(v["pass"] for v in res.values() if isinstance(v, dict))
    print(json.dumps(res, indent=1))
    return 0 if res["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
