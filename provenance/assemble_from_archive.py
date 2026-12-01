"""Assemble the release data layer from the original research archive (read-only).

This script records how every archived file in the release was obtained. It copies files
byte-for-byte from the research archive into the repository, verifies the SHA-256 of each
copy against its source, and writes ``provenance/ARCHIVE_TO_RELEASE_MAP.csv``.

It never writes inside the archive and runs no quantum chemistry. It is kept for provenance:
the released data are already in the repository, so users do not need to run it.

Usage::

    python provenance/assemble_from_archive.py --archive-root <dir containing Pyscf_calc_run/> \
        [--manuscript-docx <main .docx>] [--si-docx <SI .docx>]

``--archive-root`` is the parent directory of ``Pyscf_calc_run/``, ``ISR_KSI_Release/``,
``ISR_Publication_Figures/`` and ``manuscript_chemical_identity/``.
"""
from __future__ import annotations

import argparse
import csv
import fnmatch
import hashlib
import shutil
import sys
import zipfile
from pathlib import Path

RELEASE = Path(__file__).resolve().parents[1]

PY = "Pyscf_calc_run"
KSI = f"{PY}/KSI_ISR_pilot/run_001"
KSI_V2 = f"{KSI}/restart_hydrogen_01/post_audit_v2"
KSI_FINAL = f"{KSI_V2}/ksi_isr_final_001"
KSI_TV = f"{KSI_FINAL}/target_verification_001"
FIG6 = f"{KSI_TV}/ISR_Figure6_Final_Codex"
PRESUB = f"{PY}/nature_presubmission_archive_verification"
PUBFIN = f"{PY}/publication_finalization"
REPRO = f"{PUBFIN}/REPRODUCIBILITY_PACKAGE"
PUBFIG = "ISR_Publication_Figures"
CHEMID = "manuscript_chemical_identity"

TEXT_EXT = {".json", ".md", ".csv", ".py", ".txt", ".xyz", ".sh", ".jsonl", ".ini"}
TEXT_MAX_BYTES = 200_000

# (source relative to archive root, destination relative to release root, category)
FILES: list[tuple[str, str, str]] = []
# (source directory, destination directory, category, include globs or None, exclude globs)
TREES: list[tuple[str, str, str, list[str] | None, list[str]]] = []


def f(src, dst, cat):
    FILES.append((src, dst, cat))


def tree(src, dst, cat, include=None, exclude=()):
    TREES.append((src, dst, cat, include, list(exclude)))


# --------------------------------------------------------------------------- molecular response
B = "benchmarks/molecular_response/data"
for name in ("system.npz", "system.json", "R0.xyz"):
    f(f"{PY}/stage23/setup/triazine124/{name}", f"{B}/triazine124/{name}", "derivative inputs (triazine reference)")
f(f"{PY}/stage23/run/CHALLENGES.csv", f"{B}/stage23/CHALLENGES.csv", "cohort record")
f(f"{PY}/stage23/freeze/FREEZE_SHA256.json", f"{B}/stage23/FREEZE_SHA256.json", "freeze manifest")
for ch in ("triazine124_scalar_p", "triazine124_scalar_m", "triazine124_coupled_p", "triazine124_coupled_m"):
    f(f"{PY}/stage23/run/challenges/{ch}/challenge.json", f"{B}/stage23/challenges/{ch}/challenge.json", "prediction record")
    f(f"{PY}/stage23/run/challenges/{ch}/isr1/s23_result.json", f"{B}/stage23/challenges/{ch}/s23_result.json", "endpoint validation record")
for ch in ("1,2,3-triazine_scalar_m", "1,2,3-triazine_scalar_p", "1,2,5-thiadiazole_scalar_m", "1,2,5-thiadiazole_scalar_p"):
    f(f"{PY}/stage28/phaseB/run/challenges/{ch}/challenge.json", f"{B}/stage28/challenges/{ch}/challenge.json", "prediction record")
f(f"{PY}/stage28/selection/SELECTION.json", f"{B}/stage28/SELECTION.json", "seeded cohort selection")
tree(f"{PY}/stage28/figure_data", f"{B}/stage28/figure_data", "cohort record")
for name in ("BENCHMARK_DENOMINATOR_AUDIT.csv", "challenge_denominator_detail.csv", "cco_denominator_detail.csv",
             "break_even_reconstruction.csv", "MULTIPROPERTY_EXISTING_EVIDENCE.md", "multiproperty_evidence.json",
             "multiproperty_example_result.json", "CORE_SCIENTIFIC_CLAIMS_AUDIT.csv", "NUMERICAL_CORRECTIONS.csv"):
    f(f"{PRESUB}/{name}", f"{B}/audit/{name}", "pre-submission audit record")

# --------------------------------------------------------------------------- collective modes
B = "benchmarks/collective_modes/data"
f(f"{PRESUB}/independent_replay/results/case1.json", f"{B}/replay/case1.json", "independent replay result")
f(f"{PRESUB}/independent_replay/results/case2.json", f"{B}/replay/case2.json", "independent replay result")
f(f"{PRESUB}/independent_replay/results/mode_characters.csv", f"{B}/replay/mode_characters.csv", "independent replay result")
for name in ("common.py", "a1_case1.py", "a2_case2.py", "a3_case3.py", "a3_pole_rule_stage17.py"):
    f(f"{PRESUB}/independent_replay/analysis/{name}", f"{B}/replay/original_analysis_scripts/{name}", "archived analysis code (provenance)")

# --------------------------------------------------------------------------- nonlinear response
B = "benchmarks/nonlinear_response/data"
S10 = f"{PY}/stage10/screening/methylaminyl"
S11 = f"{PY}/stage11/methylaminyl"
f(f"{S10}/stage0/R0.xyz", f"{B}/methylaminyl/R0.xyz", "reference geometry")
for name in ("K_modes.npy", "b_omega_modes.npy", "normal_modes.npy", "hessian_cartesian.npy", "gomega_cartesian.npy",
             "frequencies_cm-1.csv", "orbital_tracking.csv", "screen_fd_qc.json"):
    f(f"{S10}/stage1/{name}", f"{B}/methylaminyl/{name}", "derivative inputs (methylaminyl)")
for name in ("W_omega_modes.npy", "W_omega_modes_0.003.npy", "W_omega_modes_0.006.npy", "W_omega_modes.csv",
             "W_summary.json", "electronic_tuning_modes.csv", "mode_concentration.json", "target_results.json",
             "target_results.csv", "response_convergence.json", "event_recheck/summary.json"):
    f(f"{S11}/{name}", f"{B}/methylaminyl/{name.replace('/', '_')}", "derivative inputs / endpoint record (methylaminyl)")
tree(f"{S11}/targets", f"{B}/methylaminyl/targets", "prediction record")
tree(f"{S11}/w_scale_sensitivity", f"{B}/methylaminyl/w_scale_sensitivity", "diagnostic record", include=["*.json"])
for name in ("model/stationary_roots.json", "model/global_optimization.json", "nonlinear_benchmark.json"):
    f(f"{PY}/stage12/{name}", f"{B}/stage12/{name.split('/')[-1]}", "nonlinear constrained-QM record")
f(f"{PY}/stage17/G5/path_table.csv", f"{B}/pole_rule/stage17_path_table.csv", "independent cohort record")
f(f"{PRESUB}/independent_replay/POLE_RULE_PREDECLARATION.md", f"{B}/pole_rule/POLE_RULE_PREDECLARATION.md", "predeclared rule")
f(f"{PRESUB}/independent_replay/results/pole_rule_stage17.json", f"{B}/pole_rule/pole_rule_stage17_replay.json", "independent replay result")
f(f"{PRESUB}/independent_replay/results/case3.json", f"{B}/replay/case3.json", "independent replay result")

# --------------------------------------------------------------------------- heterocycle energetics
B = "benchmarks/heterocycle_energetics"
for st in ("stage25", "stage27", "stage30", "stage31"):
    tree(f"{PY}/{st}", f"{B}/archive_records/{st}", "verbatim archived record (text, <=200 kB)",
         include=[f"*{e}" for e in sorted(TEXT_EXT)], exclude=["*/__pycache__/*", "*.pyc"])
for name in ("COMPOUND_IDENTITY_MASTER.csv", "SUPPLEMENTARY_COMPOUND_TABLE.csv", "COMPOUND_IDENTITY_PROVENANCE.csv",
             "structures.sdf", "MANUSCRIPT_NOMENCLATURE.md", "COMPOUND_IDENTITY_REPORT.md", "generate_chemical_structures.py"):
    f(f"{CHEMID}/{name}", f"{B}/compound_identity/{name}", "compound identity record")
for name in ("COMPOUND_GEOMETRY_PROVENANCE.csv", "geometry_output_linkage_checks.csv", "raw_selectivity_reconstruction.csv",
             "EXPERIMENTAL_THERMOCHEMISTRY_VERIFICATION.csv", "MANUSCRIPT_CORRECTIONS.md", "MASTER_VERIFICATION_REPORT.md"):
    f(f"{PRESUB}/{name}", f"{B}/audit/{name}", "pre-submission audit record")
tree(f"{PRESUB}/verified_reference_geometries", f"{B}/audit/verified_reference_geometries", "pre-submission audit record",
     exclude=["atom_mapping_evidence.json"])  # 28 MB enumeration of graph isomorphisms; archive-only (see docs/DATA_AVAILABILITY.md)

# --------------------------------------------------------------------------- coordinate selection (Stage 32)
B = "benchmarks/coordinate_selection"
tree(f"{REPRO}/archive_mirror", f"{B}/archive_mirror", "verbatim archived record (Stage-32 mirror)")
tree(f"{REPRO}/geometries", f"{B}/geometries", "geometry record")
for name in ("ARCHIVE_MIRROR_SHA256.json", "SOURCE_DATA_MANIFEST_SHA256.json"):
    f(f"{REPRO}/manifests/{name}", f"{B}/manifests/{name}", "archived manifest")
f(f"{REPRO}/reproduce/verify_reproduction.py", f"{B}/original_reproduce/verify_reproduction.py", "archived reproduction script (provenance)")
f(f"{REPRO}/reproduce/REPRODUCTION_CHECK_2026-10-26.json", f"{B}/original_reproduce/REPRODUCTION_CHECK_2026-10-26.json", "archived reproduction record")
for name in ("DATA_INVENTORY.md", "CODE_INVENTORY.md", "RELEASE_LIMITATIONS.md", "LICENSE_STATUS.md", "REPRODUCTION.md", "README.md"):
    f(f"{REPRO}/{name}", f"{B}/original_package_docs/{name}", "archived package documentation")
f(f"{REPRO}/environment/DEPENDENCIES.md", f"{B}/original_package_docs/DEPENDENCIES.md", "archived package documentation")
f(f"{REPRO}/environment/requirements.txt", f"{B}/original_package_docs/requirements.txt", "archived package documentation")

# --------------------------------------------------------------------------- KSI
B = "benchmarks/ksi_electrostatics/collective_isr"
f(f"{KSI_V2}/hessian_recovery_001/mobile_hessian.npy", f"{B}/inputs/mobile_hessian.npy", "derivative inputs (KSI)")
f(f"{KSI_V2}/hessian_recovery_001/mobile_eigenvalues.npy", f"{B}/inputs/mobile_eigenvalues.npy", "derivative inputs (KSI)")
f(f"{KSI_V2}/hessian_recovery_001/hessian_diagnostics.json", f"{B}/diagnostics/hessian_diagnostics.json", "diagnostic record")
for name in ("field_gradient.npy", "field_gradient_full.npy", "effective_field_gradient.npy", "effective_field_gradient_full.npy",
             "analytic_field_gradient.json", "probe_cpks.json", "hesscheck.json", "sum_rule_origin_analysis.json",
             "reduced_summary.json", "reduced_fdcurv.json", "preflight.json", "source_continuity.json"):
    f(f"{KSI_FINAL}/results/{name}", f"{B}/inputs/{name}" if name.endswith(".npy") else f"{B}/diagnostics/{name}", "derivative inputs / diagnostics (KSI)")
for name in ("reference.npy", "reference_gradient.npy", "hessian_reference_field.json"):
    f(f"{KSI_V2}/results/{name}", f"{B}/inputs/{name}", "reference (KSI)")
f(f"{KSI_V2}/inputs/boundaries.json", f"{B}/inputs/boundaries.json", "reference (KSI)")
for name in ("model.json", "aligned_cluster.xyz", "fragments.json"):
    f(f"{KSI}/inputs/{name}", f"{B}/inputs/{name}", "reference (KSI)")
f(f"{KSI}/restart_hydrogen_01/results/reference.json", f"{B}/inputs/reference_optimization.json", "reference (KSI)")
for name in ("KSI_ISR_FINAL_REPORT.md", "KSI_ISR_NUMERICAL_VALIDATION.md", "KSI_ISR_REDUCED_REPORT.md",
             "KSI_ISR_SCIENTIFIC_INTERPRETATION.md", "NUMERICAL_PROTOCOL.json", "NUMERICAL_PROTOCOL.initial_prespecified.json",
             "STABILITY_PROTOCOL.json", "REDUCED_PROTOCOL.json", "numerics.py", "README.md"):
    f(f"{KSI_FINAL}/{name}", f"{B}/records/{name}", "archived record (KSI)")
for key in ("isr_2bb6eb458188", "eig0_bea7ef13acd3", "eig1_fa9628d83285", "eig2_c9323e5493b6"):
    f(f"{KSI_FINAL}/checkpoints/hvp_analytic_{key}_ac050623d9.json", f"{B}/diagnostics/hvp_analytic_{key}.json", "directional Hessian validation")
for name in ("TARGET_VERIFICATION_FINAL.md", "TARGET_VERIFICATION_REPORT.md", "tv.py", "overlap_diagnostics.py", "finalize.py"):
    f(f"{KSI_TV}/{name}", f"{B}/records/{name}", "archived record (KSI endpoints)")
for name in ("final_summary.json", "overlap_diagnostics.json", "predictions.json", "projected_analysis.json", "target_verification.json"):
    f(f"{KSI_TV}/results/{name}", f"{B}/endpoints/{name}", "endpoint record (KSI)")
tree(f"{KSI_TV}/tables", f"{B}/endpoints/tables", "endpoint record (KSI)")
tree(f"{KSI_TV}/structures", f"{B}/endpoints/structures", "endpoint geometry (KSI)", include=["tv_*.xyz"])
tree(f"{KSI_TV}/checkpoints", f"{B}/endpoints/stability", "orbital-stability record (KSI)", include=["*.stability.json"])
tree(f"{KSI_TV}/hb_analysis", f"{B}/hb_analysis", "hydrogen-bond compliance analysis (KSI)")
f(f"{KSI_TV}/figures_pymol/provenance_verification.json", f"{B}/inputs/structure_provenance_verification.json", "reference (KSI)")
tree("ISR_KSI_Release", "benchmarks/ksi_electrostatics/ksi_release", "verbatim previous KSI release (551-file manifest)")

# --------------------------------------------------------------------------- figures (approved assets and scripts)
FG = "figures"
for ext in ("png", "pdf", "svg"):
    f(f"{PRESUB}/corrected_figures/Figure_1/Figure_1_final.{ext}", f"{FG}/Figure1/Figure1_approved.{ext}", "approved figure asset")
    for n in (2, 3, 4):
        f(f"{PUBFIG}/Figure_{n}/Figure_{n}_final.{ext}", f"{FG}/Figure{n}/Figure{n}_approved.{ext}", "approved figure asset")
    f(f"{PRESUB}/corrected_figures/Figure_5/Figure_5_final.{ext}", f"{FG}/Figure5/Figure5_archive_id_labels.{ext}", "figure asset (archive-ID labels)")
    for n in range(1, 11):
        f(f"{PUBFIG}/Extended_Data/Extended_Data_Figure_{n:02d}_final.{ext}", f"{FG}/ExtendedData{n:02d}/ExtendedData{n:02d}_approved.{ext}", "approved figure asset")
    f(f"{CHEMID}/publication_figures/compound_structure_overview.{ext}", f"{FG}/SupplementaryFigure1/SupplementaryFigure1_archive_id_labels.{ext}", "figure asset (archive-ID labels)")
for ext in ("png", "pdf", "svg", "tiff"):
    f(f"{FIG6}/Figure6_ISR_Final.{ext}", f"{FG}/Figure6/Figure6_approved.{ext}", "approved figure asset")
f(f"{PUBFIG}/Figure_1/figure1_plot_final.py", f"{FG}/Figure1/original_scripts/figure1_plot_final.py", "original figure script")
f(f"{PRESUB}/verification_scripts/figure_build/figure1_corrected.py", f"{FG}/Figure1/original_scripts/figure1_corrected.py", "original figure script")
f(f"{PRESUB}/corrected_figures/FIGURE_PROVENANCE.md", f"{FG}/Figure1/original_scripts/FIGURE_PROVENANCE_corrected_figures.md", "figure provenance")
for name in ("figure1_final_provenance.md",):
    f(f"{PUBFIG}/Figure_1/{name}", f"{FG}/Figure1/original_scripts/{name}", "figure provenance")
for n in (2, 3, 4, 5):
    f(f"{PUBFIG}/Figure_{n}/plot_final.py", f"{FG}/Figure{n}/original_scripts/plot_final.py", "original figure script")
    f(f"{PUBFIG}/Figure_{n}/PROVENANCE.md", f"{FG}/Figure{n}/original_scripts/PROVENANCE.md", "figure provenance")
f(f"{PRESUB}/verification_scripts/figure_build/figure5_corrected.py", f"{FG}/Figure5/original_scripts/figure5_corrected.py", "original figure script")
f(f"{PUBFIG}/Figure_3/Figure_3_final_caption_note.md", f"{FG}/Figure3/original_scripts/Figure_3_final_caption_note.md", "figure provenance")
f(f"{PUBFIG}/Figure_4/verify_roots.py", f"{FG}/Figure4/original_scripts/verify_roots.py", "original figure script")
f(f"{PUBFIG}/Figure_4/root_residual_check.csv", f"{FG}/Figure4/original_scripts/root_residual_check.csv", "figure check record")
f(f"{PUBFIG}/isr_plot_style.py", f"{FG}/shared/isr_plot_style.py", "original figure style")
f(f"{PRESUB}/verification_scripts/figure_build/isr_plot_style.py", f"{FG}/shared/isr_plot_style_presubmission.py", "original figure style")
for n in range(1, 11):
    f(f"{PUBFIG}/Extended_Data/plot_extended_data_{n:02d}.py", f"{FG}/ExtendedData{n:02d}/original_scripts/plot_extended_data_{n:02d}.py", "original figure script")
f(f"{PUBFIG}/Extended_Data/plot_extended.py", f"{FG}/shared/plot_extended.py", "original figure script")
f(f"{PUBFIG}/Extended_Data/PROVENANCE.md", f"{FG}/shared/EXTENDED_DATA_PROVENANCE.md", "figure provenance")
f(f"{PUBFIG}/EXTENDED_DATA_FINAL_AUDIT.md", f"{FG}/shared/EXTENDED_DATA_FINAL_AUDIT.md", "figure provenance")
f(f"{PUBFIG}/Supplementary/SUPPLEMENTARY_FIGURE_CORRESPONDENCE.md", f"{FG}/shared/SUPPLEMENTARY_FIGURE_CORRESPONDENCE.md", "figure provenance")
f(f"{PUBFIG}/FINAL_SCIENTIFIC_AND_VISUAL_AUDIT.md", f"{FG}/shared/FINAL_SCIENTIFIC_AND_VISUAL_AUDIT.md", "figure provenance")
for name in ("README.md", "FIGURE6_CAPTION.md", "NUMERICAL_PROVENANCE_REPORT.md", "SUPPLEMENTARY_INFORMATION_FIGURE6.md",
             "requirements.txt", "DELIVERABLE_MANIFEST_SHA256.txt"):
    f(f"{FIG6}/{name}", f"{FG}/Figure6/original/{name}", "figure provenance")
tree(f"{FIG6}/scripts", f"{FG}/Figure6/original/scripts", "original figure script")
tree(f"{FIG6}/checks", f"{FG}/Figure6/original/checks", "figure check record")
tree(f"{FIG6}/source_data", f"{FG}/Figure6/original/source_data", "figure source data")
tree(f"{FIG6}/assets", f"{FG}/Figure6/original/assets", "molecular rendering asset",
     exclude=["*/sessions/*", "*LOCKED_GRAPHICAL_REFERENCE.png"])

# --------------------------------------------------------------------------- source data (main/extended)
SD = "source_data"
for n in (2, 3, 4, 5):
    tree(f"{PUBFIN}/SOURCE_DATA/Fig{n}", f"{SD}/Figure{n}", "figure source data")
f(f"{PRESUB}/corrected_figures/Figure_5/fig5_frozen_forecasts.csv", f"{SD}/Figure5/fig5_frozen_forecasts.csv", "figure source data (full-precision forecast transcription)")
f(f"{PUBFIN}/SOURCE_DATA/Fig2/fig1_geometry.csv", f"{SD}/Figure1/fig1_geometry.csv", "figure source data (panel a geometry)")
f(f"{PUBFIN}/SOURCE_DATA/ExtendedData1/fig5_selection_replay.csv", f"{SD}/ExtendedData01/fig5_selection_replay.csv", "figure source data")
for n in range(1, 10):
    tree(f"{PUBFIN}/SOURCE_DATA/SuppFig{n}", f"{SD}/ExtendedData{n + 1:02d}", "figure source data")
for name in ("panel_b_both_responses.csv", "panel_c_all_eight_endpoints.csv", "panel_d_distance_intervals.csv", "panel_e_curves.csv",
             "panel_e_endpoints.csv", "panel_f_absolute_errors.csv", "frozen_derivatives.csv", "orientation_resolved_fields.csv",
             "verified_summary.json"):
    f(f"{FIG6}/source_data/{name}", f"{SD}/Figure6/{name}", "figure source data")
f(f"{PUBFIN}/SOURCE_DATA/Fig5/fig5_inputs_sha256.json", f"{SD}/Figure5/fig5_inputs_sha256.json", "figure source data manifest")
for name in ("COMPOUND_IDENTITY_MASTER.csv", "SUPPLEMENTARY_COMPOUND_TABLE.csv", "structures.sdf"):
    f(f"{CHEMID}/{name}", f"{SD}/SupplementaryFigure1/{name}", "figure source data")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def matches(rel: str, pats) -> bool:
    return any(fnmatch.fnmatch(rel, p) or fnmatch.fnmatch("/" + rel, p) for p in pats)


def expand(archive: Path):
    rows = list(FILES)
    for src, dst, cat, include, exclude in TREES:
        base = archive / src
        if not base.is_dir():
            rows.append((src, dst, cat + " [MISSING DIRECTORY]"))
            continue
        for p in sorted(base.rglob("*")):
            if not p.is_file() or p.is_symlink():
                continue
            rel = p.relative_to(base).as_posix()
            if p.name == ".DS_Store" or "__pycache__" in rel.split("/"):
                continue
            if include and not any(fnmatch.fnmatch(p.name, g) for g in include):
                continue
            if exclude and matches(rel, exclude):
                continue
            if "verbatim archived record (text" in cat and p.stat().st_size > TEXT_MAX_BYTES:
                continue
            rows.append((f"{src}/{rel}", f"{dst}/{rel}", cat))
    return rows


def extract_docx_figures(docx: Path, which: str, out_rows: list):
    """Copy the figure renditions embedded in the authoritative manuscript (Fig. 5, Supplementary Fig. 1)."""
    targets = {"main": {"word/media/rId38.png": "figures/Figure5/Figure5_manuscript_embedded.png",
                        "word/media/image2.png": "figures/Figure6/Figure6_manuscript_embedded.png",
                        "word/media/rId22.png": "figures/Figure1/Figure1_manuscript_embedded.png"},
               "si": {"word/media/rId35.png": "figures/SupplementaryFigure1/SupplementaryFigure1_manuscript_embedded.png"}}[which]
    dsha = sha256(docx)
    with zipfile.ZipFile(docx) as z:
        for member, dst in targets.items():
            data = z.read(member)
            out = RELEASE / dst
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(data)
            h = hashlib.sha256(data).hexdigest()
            out_rows.append({"source_path": f"{docx.name}::{member}", "source_sha256": h, "release_path": dst,
                             "release_sha256": sha256(out), "bytes": len(data), "category": "manuscript-embedded figure rendition",
                             "verified_identical": str(h == sha256(out)), "note": f"extracted from manuscript docx sha256={dsha}"})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--archive-root", required=True, type=Path)
    ap.add_argument("--manuscript-docx", type=Path)
    ap.add_argument("--si-docx", type=Path)
    a = ap.parse_args()
    archive = a.archive_root.resolve()
    if RELEASE in archive.parents or archive == RELEASE:
        sys.exit("archive root must not contain the release itself")
    out_rows, missing = [], []
    for src, dst, cat in expand(archive):
        s = archive / src
        if not s.is_file():
            missing.append(src)
            out_rows.append({"source_path": src, "source_sha256": "", "release_path": dst, "release_sha256": "", "bytes": "",
                             "category": cat, "verified_identical": "MISSING_SOURCE", "note": "source not found; nothing copied"})
            continue
        d = RELEASE / dst
        d.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(s, d)
        hs, hd = sha256(s), sha256(d)
        out_rows.append({"source_path": src, "source_sha256": hs, "release_path": dst, "release_sha256": hd,
                         "bytes": s.stat().st_size, "category": cat, "verified_identical": str(hs == hd), "note": ""})
    if a.manuscript_docx:
        extract_docx_figures(a.manuscript_docx, "main", out_rows)
    if a.si_docx:
        extract_docx_figures(a.si_docx, "si", out_rows)
    out_rows.sort(key=lambda r: r["release_path"])
    with open(RELEASE / "provenance/ARCHIVE_TO_RELEASE_MAP.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    bad = [r for r in out_rows if r["verified_identical"] not in ("True",)]
    print(f"copied {sum(r['verified_identical'] == 'True' for r in out_rows)} files; problems: {len(bad)}")
    for r in bad:
        print("  ", r["verified_identical"], r["source_path"])


if __name__ == "__main__":
    main()
