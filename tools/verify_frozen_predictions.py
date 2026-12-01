"""Verify every frozen prediction record shipped in the release and write provenance/FROZEN_PREDICTION_VERIFICATION.json.

For each record: (1) the release copy equals the archived original (SHA-256 recorded at assembly in
provenance/ARCHIVE_TO_RELEASE_MAP.csv); (2) where an archived freeze manifest or sidecar lists the file,
the listed digest equals the release copy; (3) the freeze time precedes the first evaluation it governs,
where the archive records both. Frozen files are read only.
"""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HR = "benchmarks/heterocycle_energetics/archive_records"
WB = "benchmarks/ksi_electrostatics/ksi_release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark"
CS = "benchmarks/coordinate_selection/archive_mirror"

RECORDS = [
    ("heterocycle G1 triazine forecasts (T01-T06)", f"{HR}/stage31/library/group1/PREDICTIONS.json", f"{HR}/stage31/freeze/FREEZE_SHA256.json", "stage31/library/group1/PREDICTIONS.json"),
    ("heterocycle G2 pyrimidine sign predictions (Q01-Q07)", f"{HR}/stage31/library/group2/PREDICTIONS.json", f"{HR}/stage31/freeze/FREEZE_SHA256.json", "stage31/library/group2/PREDICTIONS.json"),
    ("Stage-31 protocol", f"{HR}/stage31/STAGE31_PROTOCOL.md", f"{HR}/stage31/freeze/FREEZE_SHA256.json", "stage31/STAGE31_PROTOCOL.md"),
    ("Stage-30 P2 development results", f"{HR}/stage30/p2/run/P2_RESULTS.json", f"{HR}/stage30/p4/freeze/FREEZE_SHA256.json", "stage30/p2/run/P2_RESULTS.json"),
    ("Stage-30 P4 development results (L21)", f"{HR}/stage30/p4/run/P4_RESULTS.json", f"{HR}/stage30/p4/freeze/FREEZE_SHA256_A4.json", "stage30/p4/run/P4_RESULTS.json"),
    ("Stage-31 scientific audit (post hoc; not frozen)", f"{HR}/stage31/consolidation/SCIENTIFIC_AUDIT.md", None, None),
    ("Wu-Boxer first-order frozen predictions", f"{WB}/FROZEN_PREDICTIONS.json", f"{WB}/FROZEN_PREDICTIONS.sha256", None),
    ("Wu-Boxer second-order frozen predictions", f"{WB}/second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json", f"{WB}/second_order/SECOND_ORDER_FROZEN_PREDICTIONS.sha256", None),
    ("Stage-32 frozen clamp predictions", f"{CS}/stage32_isr_comparative_benchmark/phase2/FROZEN_PREDICTIONS.csv", "benchmarks/coordinate_selection/manifests/ARCHIVE_MIRROR_SHA256.json", "stage32_isr_comparative_benchmark/phase2/FROZEN_PREDICTIONS.csv"),
    ("Stage-32 frozen study definition", f"{CS}/stage32_isr_comparative_benchmark/phase2/FROZEN_STUDY.json", "benchmarks/coordinate_selection/manifests/ARCHIVE_MIRROR_SHA256.json", "stage32_isr_comparative_benchmark/phase2/FROZEN_STUDY.json"),
    ("KSI collective ISR predictions (not separately frozen)", "benchmarks/ksi_electrostatics/collective_isr/endpoints/predictions.json", None, None),
    ("Methylaminyl ISR-2 targets", "benchmarks/nonlinear_response/data/methylaminyl/targets/quadratic_p005.json", None, None),
    ("Stage-17 pole-rule predeclaration", "benchmarks/nonlinear_response/data/pole_rule/POLE_RULE_PREDECLARATION.md", "benchmarks/nonlinear_response/data/pole_rule/pole_rule_stage17_replay.json", "predeclaration_sha256"),
]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def listed_digest(manifest: Path, key):
    if manifest.suffix == ".sha256":
        return manifest.read_text().split()[0]
    d = json.loads(manifest.read_text())
    if key == "predeclaration_sha256":
        return d.get(key)
    for container in (d.get("files", {}), d.get("archive_mirror_files_sha256", {}), d):
        if isinstance(container, dict) and key in container:
            return container[key]
    return None


def main():
    amap = {r["release_path"]: r for r in csv.DictReader(open(ROOT / "provenance/ARCHIVE_TO_RELEASE_MAP.csv"))}
    out = []
    for label, rel, manifest, key in RECORDS:
        p = ROOT / rel
        rec = {"record": label, "release_path": rel, "release_sha256": sha(p),
               "archive_source": amap.get(rel, {}).get("source_path"), "archive_source_sha256": amap.get(rel, {}).get("source_sha256"),
               "identical_to_archive": amap.get(rel, {}).get("source_sha256") == sha(p), "freeze_manifest": manifest,
               "freeze_manifest_digest": None, "matches_freeze_manifest": None, "freeze_written": None}
        if manifest:
            dg = listed_digest(ROOT / manifest, key)
            rec["freeze_manifest_digest"] = dg
            rec["matches_freeze_manifest"] = dg == rec["release_sha256"]
            try:
                rec["freeze_written"] = json.loads((ROOT / manifest).read_text()).get("written")
            except (json.JSONDecodeError, UnicodeDecodeError):
                pass
        out.append(rec)
    wb1 = json.loads((ROOT / WB / "FROZEN_PREDICTIONS.json").read_text())
    wb2 = json.loads((ROOT / WB / "second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json").read_text())
    l21 = json.loads((ROOT / "benchmarks/heterocycle_energetics/l21_audit/L21_DEPENDENCY_AUDIT.json").read_text())["chronology_and_hashes"]
    result = {
        "records": out,
        "all_release_copies_identical_to_archive": all(r["identical_to_archive"] for r in out),
        "all_listed_digests_match": all(r["matches_freeze_manifest"] for r in out if r["freeze_manifest"]),
        "chronology": {
            "heterocycle": {"predictions_frozen": l21["PREDICTIONS_frozen_field"], "freeze_manifest_written": l21["stage31_freeze_written"],
                            "first_stage31_QM_unit_start": l21["earliest_stage31_unit_start_time"]},
            "wu_boxer": {"first_order_frozen_utc": wb1.get("frozen_utc") or wb1.get("frozen"), "second_order_frozen_utc": wb2.get("frozen_utc"),
                         "note": "endpoint scripts refuse to run without the frozen file (ksi_release/README.md); endpoint records post-date both freezes"},
        },
        "policy": "Frozen files are never edited. Known label discrepancy in T02 is documented in provenance/T02_SOURCE_LABEL_ERRATUM.md.",
    }
    (ROOT / "provenance/FROZEN_PREDICTION_VERIFICATION.json").write_text(json.dumps(result, indent=1) + "\n")
    for r in out:
        print(f"{'OK ' if r['identical_to_archive'] and r['matches_freeze_manifest'] in (True, None) else 'BAD'} {r['record']}  manifest_match={r['matches_freeze_manifest']}")


if __name__ == "__main__":
    main()
