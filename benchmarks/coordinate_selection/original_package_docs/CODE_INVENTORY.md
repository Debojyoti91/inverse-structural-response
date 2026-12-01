# Code inventory

| Code | Role | Run in this release? |
|---|---|---|
| `figure_code/fig_style.py` | Shared style; reads `../SOURCE_DATA`; `ISR_FIG_OUT` and `ISR_FIG_SUFFIX` redirect and version outputs | yes |
| `figure_code/fig1_schematic.py`, `ms_fig2_closure.py`, `ms_fig3_mechanism.py`, `ms_fig4_limits.py`, `fig5_plot.py` | Main Figs 1–5 and Extended Data Fig. 1 | yes (byte-identical, see `reproduce/`) |
| `figure_code/render_equations_final.py` | Equation images eq01–eq16 | yes |
| `document_build/convert_source.py`, `build_docx.js`, `build_si_source.py` | Manuscript/SI build (markup → JSON → docx) | optional |
| `document_build/html_snapshot.swift` | Inspection-only HTML snapshot (no pagination) | optional |
| `document_build/html_to_pdf.swift` | **Do not use**: it ran away during development (multi-GB output). Kept only as a record. | no |
| `qc/qc_publication.py` | Independent QC: 41 numerical checks, source-data identity, integrity of originals, document structure, secrets scan | yes |
| `qc/verify_references.py` | Crossref check of the reference list (network; public bibliographic queries only) | yes |
| `reproduce/verify_reproduction.py` | Zero-QM reproduction check | yes |
| `assemble_package.py` | Rebuilds the mirror from the archive | needs the full archive |
| `archive_mirror/stage32_isr_comparative_benchmark/phase2/analysis/evaluate_results.py` (+ test) | Frozen Stage-32 evaluator (primary endpoint) | yes, in-process via `reproduce/` |
| `archive_mirror/stage32_isr_comparative_benchmark/phase3/finalization/scripts/*.py` | Independent audit and analysis of the 22 QM units | needs the Stage-28 ledger in the full archive |
| `archive_mirror/stage32_isr_comparative_benchmark/phase4_mechanism_generalization/scripts/*.py` | Retrospective mechanism and radical survey | not runnable from the release alone: `reconstruct_stage32.py` also reads the excluded Stage-32 run `.npz` files and writes into its own folder; the radical survey needs the Stage 10–15 archive. Their outputs (CSV/JSON) are mirrored |
| `archive_mirror/stage32_isr_comparative_benchmark/phase3/{qm_worker,qm_helpers,pilot_common,optimizer_observer,execute_pilot,evaluate_adapter,verify_execution,export_results}.py` | QM execution code. **Provenance only.** It is authorisation-gated and launches PySCF jobs. | no |
| `archive_mirror/stage31/consolidation/isr_three_demonstrations/{run_all.sh,evidence_checks.py,analysis/*.py}` | Cases 1–3 analysis and the pole rule | needs Stages 10–28 archive inputs; `run_all.sh` writes into its own directory and has a hard-coded interpreter path |
