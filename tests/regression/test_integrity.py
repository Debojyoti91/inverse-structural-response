"""Release integrity: manifests, archive-to-release map, coverage completeness, portable paths, thermochemistry."""
import csv
import json
import re

import pytest

from isr.io import sha256_file, verify_sha256_manifest

pytestmark = pytest.mark.regression

#: Directories holding verbatim archived records whose historical absolute paths are preserved for hash integrity.
VERBATIM = ("benchmarks/heterocycle_energetics/archive_records/", "benchmarks/coordinate_selection/archive_mirror/",
            "benchmarks/ksi_electrostatics/ksi_release/", "benchmarks/ksi_electrostatics/collective_isr/",
            "benchmarks/molecular_response/data/", "benchmarks/nonlinear_response/data/", "benchmarks/collective_modes/data/",
            "benchmarks/heterocycle_energetics/audit/", "benchmarks/heterocycle_energetics/compound_identity/",
            "benchmarks/coordinate_selection/original_", "figures/Figure1/original_scripts/", "figures/Figure5/original_scripts/",
            "figures/Figure6/original/", "figures/shared/", "provenance/ARCHIVE_TO_RELEASE_MAP.csv", "source_data/")


def test_previous_ksi_release_manifest_551(root):
    r = verify_sha256_manifest(root / "benchmarks/ksi_electrostatics/ksi_release/MANIFEST_SHA256.txt")
    assert r["ok"] == 551 and not r["mismatched"] and not r["missing"]


def test_archive_to_release_map_hashes(root):
    rows = list(csv.DictReader(open(root / "provenance/ARCHIVE_TO_RELEASE_MAP.csv")))
    assert len(rows) > 3000
    smap_path = root / "provenance/SANITIZATION_MAP.csv"
    smap = {r["release_path"]: r for r in csv.DictReader(open(smap_path))} if smap_path.exists() else {}
    for r in rows:
        if r["verified_identical"] == "SANITIZED_NOT_BYTE_IDENTICAL":
            s = smap[r["release_path"]]                      # every sanitized row is documented
            assert s["original_sha256"] == r["source_sha256"] and s["sanitized_sha256"] == r["release_sha256"]
        else:
            assert r["verified_identical"] == "True", r["release_path"]
    bad = [r["release_path"] for r in rows if sha256_file(root / r["release_path"]) != r["release_sha256"]]
    assert not bad, bad[:5]


def test_privacy_option2_sanitization(root):
    """Sanitized records: documented, free of the local account path, still parseable, and never hash-bound."""
    smap_path = root / "provenance/SANITIZATION_MAP.csv"
    if not smap_path.exists():
        pytest.skip("no sanitization applied in this copy")
    smap = list(csv.DictReader(open(smap_path)))
    bound = {r["release_path"] for r in csv.DictReader(open(root / "provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv"))}
    corpus = "\n".join(p.read_text(errors="ignore") for p in root.rglob("*") if p.is_file() and ".git" not in p.parts
                        and p.suffix in (".json", ".csv", ".md", ".txt", ".sha256", ".jsonl", ".py")
                        and p.relative_to(root).as_posix() not in ("provenance/ARCHIVE_TO_RELEASE_MAP.csv", "provenance/SANITIZATION_MAP.csv", "MANIFEST_SHA256.txt"))
    for r in smap:
        p = root / r["release_path"]
        assert sha256_file(p) == r["sanitized_sha256"] != r["original_sha256"]
        text = p.read_text(errors="ignore")
        assert not re.search(r"/Users/[A-Za-z]|/opt/homebrew/Caskroom|/private/tmp/claude", text), r["release_path"]
        if p.suffix == ".json":
            json.loads(text)
        assert r["release_path"] not in bound
        assert r["original_sha256"] not in corpus, r["release_path"]     # no record depends on the original bytes
    assert len(smap) + len(bound) == 245


def test_frozen_prediction_verification_record(root):
    rec = json.loads((root / "provenance/FROZEN_PREDICTION_VERIFICATION.json").read_text())
    assert rec["records"] and all(r["release_sha256"] == sha256_file(root / r["release_path"]) for r in rec["records"])
    assert all(r["matches_freeze_manifest"] for r in rec["records"] if r["freeze_manifest"])


def test_every_display_item_has_existing_sources(root):
    rows = list(csv.DictReader(open(root / "validation/MANUSCRIPT_COVERAGE.csv")))
    items = [r["display_item"] for r in rows]
    assert sum(i.startswith("Figure ") for i in items) == 6
    assert sum(i.startswith("Extended Data Fig.") for i in items) == 10
    assert sum(i.startswith("Supplementary Table S") for i in items) == 29
    assert "Table 1" in items and "Supplementary Fig. 1" in items
    for r in rows:
        assert r["source_data"].strip() and r["original_record"].strip() and r["validation_status"].strip(), r["display_item"]
        for cell in (r["source_data"], r["generation_script"]):
            for part in cell.replace(" + ", ";").split(";"):
                p = part.strip().split(" ")[0]
                if p.startswith(("source_data", "benchmarks", "figures", "tools", "docs", "provenance")):
                    assert (root / p.rstrip("/")).exists(), (r["display_item"], p)


def test_no_absolute_paths_outside_verbatim_records(root):
    pat = re.compile(r"/Users/|/home/[a-z]|C:\\\\Users|/private/tmp|/opt/homebrew")
    offenders = []
    for p in root.rglob("*"):
        rel = p.relative_to(root).as_posix()
        if not p.is_file() or rel.startswith((".git/", "build/")) or rel.startswith(VERBATIM) or p.suffix in (".png", ".pdf", ".tiff", ".npy", ".npz"):
            continue
        if "/original_scripts/" in rel or rel in ("tests/regression/test_integrity.py", "tools/scan_release.py", "tools/make_sanitized_copies.py", "tools/apply_privacy_option2.py", "tools/verify_publication_privacy.py"):
            continue
        try:
            text = p.read_text(errors="ignore")
        except OSError:
            continue
        if pat.search(text):
            offenders.append(rel)
    assert not offenders, offenders


def test_no_bytecode_or_editor_files(root):
    junk = [p for p in root.rglob("*") if p.name in (".DS_Store",) or p.suffix in (".pyc", ".swp") or p.name.startswith("~$")]
    junk = [p for p in junk if ".git/" not in p.as_posix()]
    assert not junk, junk[:5]


def test_experimental_thermochemistry_differences(root):
    """Supplementary Table S27 relative differences from the archived Stage-27 PA/GB values."""
    g = json.loads((root / "benchmarks/heterocycle_energetics/archive_records/stage27/run/STAGE27_RESULTS.json").read_text())["gate_A"]
    c, e = g["calc_kJmol"], g["exp_kJmol"]
    assert round(c["cpp"]["PA298"] - c["thq"]["PA298"], 2) == -9.53 and round(e["PA"]["cpp"] - e["PA"]["thq"], 1) == -8.5
    assert round(c["cpp"]["GB298"] - c["thq"]["GB298"], 2) == -9.32
    assert round(c["cpp"]["PA298"] - c["lut"]["PA298"], 2) == -1.50 and round(c["cpp"]["GB298"] - c["lut"]["GB298"], 2) == -1.78
    for sp in ("lut", "cpp", "thq"):
        assert 10.0 < c[sp]["PA298"] - e["PA"][sp] < 11.3          # systematic absolute bias disclosed in S18


def test_methylaminyl_harmonic_energies(root):
    """Supplementary Table S6 harmonic energies of ISR-1 (3.937 kcal/mol) and ISR-2."""
    import numpy as np

    import isr
    from isr.units import HARTREE_TO_EV, HARTREE_TO_KCAL_MOL
    D = root / "benchmarks/nonlinear_response/data/methylaminyl"
    K, b = np.load(D / "K_modes.npy"), np.load(D / "b_omega_modes.npy")
    guard = list(csv.DictReader(open(root / "source_data/Figure4/fig3_methylaminyl_guard.csv")))
    for g in guard:
        e1 = isr.first_order_response(K, b, float(g["target_eV"]) / HARTREE_TO_EV).energy * HARTREE_TO_KCAL_MOL
        assert e1 == pytest.approx(float(g["isr1_harm_kcal"]), rel=1e-10)
        assert round(e1, 3) == 3.937
