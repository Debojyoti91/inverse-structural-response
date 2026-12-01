# Which archived figure file is the approved manuscript figure

The figure images embedded in the authoritative manuscript (`ISR_Nature_Manuscript_Final_Response.docx`,
`word/media/*`) and SI were extracted and compared with every candidate PNG on the preparation machine.
Word re-encodes and downsamples embedded images, so none is byte-identical to a source file. Matching used the
Pearson correlation of grey-scale images resampled to 96 px width. Aspect ratios had to agree within 0.01.
The selected files were copied as `figures/<item>/*_approved.*`.

| Display item | docx media | Best-matching archived asset | r | Regenerated from release data |
|---|---|---|---|---|
| Figure 1 | rId22 | `nature_presubmission_archive_verification/corrected_figures/Figure_1/Figure_1_final.png` | 0.9994 | byte-identical |
| Figure 2 | rId26 | `ISR_Publication_Figures/Figure_2/Figure_2_final.png` | 0.9997 | byte-identical |
| Figure 3 | rId30 | `ISR_Publication_Figures/Figure_3/Figure_3_final.png` | 0.9992 | byte-identical |
| Figure 4 | rId34 | `ISR_Publication_Figures/Figure_4/Figure_4_final.png` | 0.9999 | byte-identical |
| Figure 5 | rId38 | **no archived file with the same layout**. Manuscript version = archive-ID figure (`corrected_figures/Figure_5`) relabelled with compound numbers, reworded outcome column, added structure panel g | — | archive-ID version byte-identical; manuscript rendition kept as `Figure5_manuscript_embedded.png` |
| Figure 6 | image2 | `KSI_ISR_pilot/.../ISR_Figure6_Final_Codex/Figure6_ISR_Final.png` (approved final design, 2026-11-30 15:17) | 0.9992 | byte-identical |
| Extended Data 1–10 | rId64–rId91 | `ISR_Publication_Figures/Extended_Data/Extended_Data_Figure_NN_final.png` | 0.9990–0.9997 | byte-identical (all ten) |
| Supplementary Fig. 1 | SI rId35 | `manuscript_chemical_identity/publication_figures/compound_structure_overview.png` (archive-ID labels) | 0.974 | not regenerated (RDKit); manuscript rendition (compound numbers) kept |

Earlier Figure 6 candidates (`ISR_Figure6_KSI_Benchmark_Final/`, `Figure6_KSI_Benchmark_Draft.png`) do not match
the manuscript (r ≤ 0.16) and are not released. Superseded `_v2`/`_v3` versions of Figures 1–5 are not released.
