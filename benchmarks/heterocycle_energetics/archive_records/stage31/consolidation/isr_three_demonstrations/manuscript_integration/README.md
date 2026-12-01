# Manuscript integration of the three verified ISR demonstrations

Written 2026-10-26.
- **No new QM.** No frozen file or original manuscript was modified.
- **Source manuscript (read only):** `~/Downloads/Inverse Structural Response — Nature Manuscript — Numbered Rendered LaTeX Equations — 2026-10-23.docx`. Its SHA-256 `6e7be4e5…dc34d` is unchanged after all work.

## Deliverables

| # | File | Content |
|---|---|---|
| 1 | `REVISED_RESULTS.md` | five Results sections, organised by finding |
| 2 | `REVISED_DISCUSSION.md` | interpretation, positioning, limitations, outlook |
| 3 | `REVISED_SUMMARY.md` | Nature-style summary paragraph (≈ 220 words) |
| 4 | `FIGURE_INTEGRATION.md` | five-figure structure, panel-to-claim map, changes made |
| 5 | `FINAL_FIGURE_CAPTIONS.md` | complete legends, Figs. 1–5 and Extended Data Fig. 1 |
| 6 | `METHODS_SI_INTEGRATION.md` | manuscript-ready Methods (Part A), SI plan (Part B), author items (Part C) |
| 7 | `NOVELTY_AND_PRIOR_ART.md` | established vs contributed; comparison table; reference list (verification required) |
| 8 | `CLAIM_TO_EVIDENCE_MATRIX.csv` | 99 claims → source file, record, method, status, limitation |
| 9 | `SUBMISSION_READINESS.md` | completed demonstrations, documentation issues, missing components, optional research, blockers |
| 10 | `INTEGRATION_MAP.md` | paragraph-level KEEP/REVISE/REPLACE/DELETE map; revised Table 1; equation renumbering |
| — | `ISR_Nature_Manuscript_REVISED_COPY_2026-10-26.docx` | revised copy assembled from the above (schema-validated) |
| — | `QC_REPORT.md` | 41 recomputed numerical checks (all pass) and a wording scan |
| — | `figures/` | Figs. 1–5, Extended Data Fig. 1 (PDF + 600-dpi PNG); `figures/equations/` holds the 16 rendered equations |
| — | `source_data/Fig2…Fig5, ExtendedData1/` | every plotted number |
| — | `scripts/` | figure, data, document and QC scripts |
| — | `MANIFEST_SHA256.json` | hashes of all files in this directory and of the original manuscript |

## Rebuild

```
cd manuscript_integration
PY=/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python
$PY -B scripts/fig5_data.py && $PY -B scripts/fig5_plot.py && $PY -B scripts/fig1_schematic.py
$PY -B scripts/ms_fig2_closure.py && $PY -B scripts/ms_fig3_mechanism.py && $PY -B scripts/ms_fig4_limits.py
$PY -B scripts/render_equations.py && $PY -B scripts/write_claim_matrix.py && $PY -B scripts/build_doc_model.py
NODE_PATH=<dir containing node_modules/docx@9> node scripts/build_revised_docx.js
$PY -B scripts/qc_check.py
```

## QC notes

- **Numerical checks.** `QC_REPORT.md` §1: all 41 values recomputed from the Phase-2 results and frozen Stage-31 records match the strings used in the text, captions, matrix and revised copy.
- **Wording scan.** §2 lists 38 occurrences of sensitive wording (universal, global, superior, 418, …). Each was reviewed on 2026-10-26. All are negations, limitation statements, error reports or "claims to avoid" lists, except one sentence of the original Introduction that disclaims an "unprecedented minimization theorem". None asserts an unsupported claim.
- **Visual check.** The revised copy passed the docx schema validator. Page 1 was rendered and inspected; LibreOffice is not installed, so later pages were checked structurally (headings, 22 images, 4 tables) rather than visually. Open the copy in Word once to confirm equation and figure placement.
