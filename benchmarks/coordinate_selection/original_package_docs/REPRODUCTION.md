# Reproduction instructions

## A. Zero-QM check (minutes; verified 2026-10-26)

```bash
python -m venv isr && . isr/bin/activate && pip install -r environment/requirements.txt   # or the conda env
cd REPRODUCIBILITY_PACKAGE
python -B reproduce/verify_reproduction.py --scratch /tmp/isr_check
```

The script writes only into `--scratch`. It checks three things:

1. All 321 mirrored archive files match `manifests/ARCHIVE_MIRROR_SHA256.json`.
2. The frozen Stage-32 evaluator re-scores the 22 mirrored QM records. Raw-log verification stays on, so energies and geometries are re-read from the `.out` logs. The result must reproduce every unit outcome and the summary of the archived `RUN_001.json`. Expected primary verdict: `ISR_HIGHER_PRIMARY_SUCCESS` (ISR 4/4, gradient 2/4).
3. Figs 1–5 and Extended Data Fig. 1 are re-rendered from `../SOURCE_DATA` and compared with `../FINAL_FIGURES`.

Result on 2026-10-26 (`reproduce/REPRODUCTION_CHECK_2026-10-26.json`): all three checks passed, and all six figures were byte-identical.

## B. Numerical QC of the documents

```bash
python3 qc/qc_publication.py            # defaults to ../FINAL_MANUSCRIPT_v3.docx and ../FINAL_SUPPLEMENTARY_INFORMATION_v2.docx
```

This compares 41 reported numbers against the archived result files, checks source-data identity with the archive, and checks the integrity hashes of the original manuscripts and the frozen Stage-32 records. It also checks the document structure (figures, equations, citation order, SI references). It needs the full research archive.

## C. Equations and documents

```bash
python -B figure_code/render_equations_final.py
python3 document_build/convert_source.py ../build/manuscript_source_v2.txt ../build/manuscript_model_v2.json ../FINAL_FIGURES ../FINAL_FIGURES/equations
NODE_PATH=<dir containing docx@9> node document_build/build_docx.js ../build/manuscript_model_v2.json OUT.docx "<document title>"
```

## D. Full re-derivation (requires the full archive and QM)

Re-deriving the Hessians, Fukui and spin-density derivatives, and ISR targets from scratch needs the excluded archive files (see `DATA_INVENTORY.md`) and PySCF 2.14.0 runs at B3LYP-D3(BJ)/aug-cc-pVDZ. The cost is listed in SI S14; Stage 32 alone used 2.9534 core-h. Do not run the Stage-32 execution code in `archive_mirror/.../phase3/`: it is authorisation-gated and is kept as provenance only.
