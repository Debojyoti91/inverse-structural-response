# Source data

One folder per display item, at the original numerical precision, copied from the archived publication source
data (`provenance/ARCHIVE_TO_RELEASE_MAP.csv`).

| Folder | Display item |
|---|---|
| `Figure1/` | Fig. 1 panel a geometry (panels b–c are model-unit schematics computed in the plotting script) |
| `Figure2/`–`Figure5/` | Figs 2–5 (`Figure5/fig5_frozen_forecasts.csv` holds full-precision frozen forecasts) |
| `Figure6/` | Fig. 6 plot-ready tables extracted from the KSI records (see `figures/Figure6/original/`) |
| `Table1/` | Table 1 assembled from Figure-5 sources (`tools/build_derived_source_data.py`) |
| `ExtendedData01/`–`ExtendedData10/` | Extended Data Figs 1–10 (archive names: ExtendedData1, SuppFig1–9) |
| `SupplementaryFigure1/` | compound identity master and SDF |
| `manuscript_table_transcriptions/` | Table 1 and Supplementary Tables S1–S29 **as printed**, transcribed from the manuscript docx for cross-checking (characters inside Word equation objects, often minus signs, are lost) |

Supplementary-table sources are mapped item by item in `docs/MANUSCRIPT_REPRODUCIBILITY_MAP.md`.
