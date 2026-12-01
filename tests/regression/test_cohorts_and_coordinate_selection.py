"""Regression: cohort statistics including failed/partial/invalid cases (Section 2.2, S5, S8, S10, S17) and the
predefined Stage-32 clamp-selection comparison re-scored by its frozen evaluator (Extended Data Figs. 2-10)."""
import csv
import importlib
import json
import sys

import pytest

from isr.diagnostics import wilson_interval
from isr.io import sha256_file

pytestmark = pytest.mark.regression


def test_seeded_three_domain_cohort_counts(root):
    rows = list(csv.DictReader(open(root / "benchmarks/molecular_response/data/stage28/figure_data/phaseB_challenges.csv")))
    assert len(rows) == 48                                  # every challenge retained, including failures
    certified = [r for r in rows if r["final_class"] == "FULL"]
    assert len(certified) == 31
    invalid_setup = {r["molecule"] for r in rows if r["final_class"] == "SETUP_INVALID"}
    valid = [r for r in rows if r["molecule"] not in invalid_setup]
    assert len(invalid_setup) == 3 and len(valid) == 36
    scalar = [r for r in valid if r["kind"] == "scalar"]
    paired = [r for r in valid if r["kind"] != "scalar"]
    assert (sum(r["final_class"] == "FULL" for r in scalar), len(scalar)) == (18, 18)
    assert (sum(r["final_class"] == "FULL" for r in paired), len(paired)) == (13, 18)
    lo, hi = wilson_interval(31, 48)
    assert (round(100 * lo), round(100 * hi)) == (50, 77)


def test_denominator_audit_matches_counts(root):
    a = {r["issue"]: r for r in csv.DictReader(open(root / "benchmarks/molecular_response/data/audit/BENCHMARK_DENOMINATOR_AUDIT.csv"))}
    assert (a["Stage28 overall"]["numerator"], a["Stage28 overall"]["denominator"]) == ("31", "48")
    assert (a["Pooled ISR"]["numerator"], a["Pooled CCO"]["numerator"]) == ("7", "8")
    assert a["Pole confusion NOT_CLASSIFIABLE"]["numerator"] == "1"


def test_constrained_optimizer_comparison_counts(root):
    rows = list(csv.DictReader(open(root / "benchmarks/molecular_response/data/audit/cco_denominator_detail.csv")))
    by = {}
    for r in rows:
        by.setdefault(r["challenge"], {})[r["method"].split(" ")[0]] = r
    assert len(by) == 9
    # ISR counts as successful if the first-order route or the declared reduced second-order recovery certified
    isr_ok = sum(any(v["full_certified"] == "True" for k, v in d.items() if k.startswith(("ISR", "reduced"))) for d in by.values())
    cco_ok = sum(d["CCO"]["full_certified"] == "True" for d in by.values() if "CCO" in d)
    assert (cco_ok, isr_ok) == (8, 7)


def test_stage32_mirror_integrity(root):
    B = root / "benchmarks/coordinate_selection"
    man = json.loads((B / "manifests/ARCHIVE_MIRROR_SHA256.json").read_text())["archive_mirror_files_sha256"]
    assert len(man) == 321
    bad = [r for r, h in man.items() if sha256_file(B / "archive_mirror" / r) != h]
    assert not bad


def test_stage32_frozen_evaluator_rescores_raw_records(root):
    S32 = root / "benchmarks/coordinate_selection/archive_mirror/stage32_isr_comparative_benchmark"
    sys.path.insert(0, str(S32 / "phase2/analysis"))
    dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True            # never write __pycache__ into the verbatim archive mirror
    try:
        ev = importlib.import_module("evaluate_results")
        study = json.loads((S32 / "phase2/FROZEN_STUDY.json").read_text())
        records = json.loads((S32 / "phase3/runs/records.json").read_text())
        fresh = ev.evaluate(study, records)
    finally:
        sys.dont_write_bytecode = dont_write
        sys.path.pop(0)
        sys.modules.pop("evaluate_results", None)
    archived = json.loads((S32 / "phase3/evaluation/RUN_001.json").read_text())
    assert len(fresh["units"]) == len(archived["units"]) == 22
    for a, b in zip(fresh["units"], archived["units"]):
        for k in ("unit_id", "outcome", "success", "failures"):
            assert a.get(k) == b.get(k), (b["unit_id"], k)
    assert fresh["summary"]["primary_verdict"] == archived["summary"]["primary_verdict"] == "ISR_HIGHER_PRIMARY_SUCCESS"


def test_primary_paired_outcome_counts(root):
    rows = list(csv.DictReader(open(root / "source_data/ExtendedData03/FIGURE_2_SOURCE_DATA.csv")))
    cells = [r for r in rows if r["figure"] == "F2a"]
    assert len(cells) == 4
    assert sum(int(r["ISR_success"]) for r in cells) == 4 and sum(int(r["gradient_success"]) for r in cells) == 2


def test_stage32_cost_total(root):
    rows = list(csv.DictReader(open(root / "source_data/ExtendedData05/FIGURE_5_SOURCE_DATA.csv")))
    camp = [float(r["allocated_core_h"]) for r in rows if r["figure"] == "F5a" and r["component"].startswith("Stage 32")]
    assert len(camp) == 3
    assert round(sum(camp), 4) == 2.9534          # references 0.187 + candidates 2.207 + replicas 0.559
