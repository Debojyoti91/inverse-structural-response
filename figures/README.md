# Figures

`<item>/<item>_approved.{png,pdf,svg}` are the approved publication assets, identified by matching against the
figures embedded in the manuscript docx (`provenance/FIGURE_ASSET_PROVENANCE.md`). `original_scripts/` and
`Figure6/original/` keep the plotting scripts verbatim.

```bash
pip install ".[all,structures]" pandas      # matplotlib, pillow, pandas; RDKit for Fig. 5g and Supp. Fig. 1
python figures/reproduce_figures.py --out build/figures
```

The runner writes portable copies of the original scripts (only path lines rewritten), renders every figure from
`source_data/`, and compares each PNG with its approved asset. Results with Python 3.11.17, matplotlib 3.11.2,
pandas 3.0.6, NumPy 2.4.6 and RDKit 2024.09.6 on macOS (Arial installed for Fig. 6):

| Display item | Rendition checked | Result |
|---|---|---|
| Figs 1–4, 6; Extended Data 1–10 | approved asset = manuscript figure | **byte-identical** (15 items) |
| Fig. 5 | archive-ID labels (`Figure5_archive_id_labels.*`) | byte-identical |
| Fig. 5 | manuscript rendition (`Figure5_publication.*`, generated) | plotted data identical to the approved figure; panels a–f on the archived geometry; not pixel-identical to the manuscript raster (see below) |
| Supplementary Fig. 1 | archive-ID labels | byte-identical |
| Supplementary Fig. 1 | manuscript rendition (`SupplementaryFigure1_publication.*`, generated) | 23/23 identity checks; not pixel-identical to the manuscript raster (see below) |

Other versions, platforms and fonts give visually equivalent but not byte-identical rasters (font hinting,
antialiasing). PDFs embed timestamps and are not hash-compared.

## Figure 5: manuscript rendition (`Figure5/figure5_publication.py`)

The manuscript's Figure 5 was made by editing the archive-ID raster: archive IDs were overpainted with compound
numbers on small patches, some wording was changed, and panel g was appended. No script for that step was archived.
`figure5_publication.py` makes the step reproducible without redesigning the figure:

- `--mode archive` is the original `figure5_corrected.py`, wrapped in a function with portable paths. Its PNG is
  **byte-identical** to `Figure5_archive_id_labels.png`.
- `--mode publication` uses the **same drawing code and source data**. It reuses the exact axes rectangles that
  constrained layout solves for the approved figure at 600 dpi, so relabelling cannot reflow panels a–f.
  It changes only:
  - labels: archive IDs → compound numbers (`provenance/COMPOUND_NUMBER_KEY.csv`: T01–T06 → 1–6, Q06 → 12,
    Q07 → 13, P5 → 16, L21 → 21);
  - wording, as in the manuscript: column header "Outcome"; "Geometry-led (dev.)", "Geometry-led",
    "Geometry-led (pair)", "Not geometry-led", "Indeterminate"; "13 reference; filled = geometry screen";
    "Compound 2: N (kJ mol⁻¹)";
  - panel g: neutral structures of compounds 1–3, drawn by the original RDKit depiction code
    (`SupplementaryFigure1/structures.py`) from the archived mapped graphs, in a 740-pixel strip below panels a–f
    (the manuscript aspect ratio, to 4×10⁻⁴).
- Verification (`tests/regression/test_figure5_and_supplementary_figure1.py`): every marker coordinate, line, bar,
  axis limit and axes rectangle equals the approved figure. Labels follow the number key. Panel g shows compounds
  1–3 with mapped N1/N2/N4 sites. 99.4 % of panel a–f pixels are identical to the approved archive-ID PNG; the
  rest are relabelled text and the leader lines attached to it. Correlation with the manuscript raster: r = 0.92
  at 300 px.
- Graphical differences from the manuscript raster:
  - no overpainting patches around numbers;
  - numbers use the original label font weight (the manuscript patches mix bold and regular);
  - panel e's x-label uses the original axis-label font size (the manuscript patch used a smaller size);
  - panel g structures are about 10 % smaller and slightly lower;
  - re-encoding and downsampling artefacts of the docx image are absent.

## Supplementary Fig. 1 (`SupplementaryFigure1/structures.py`)

A portable version of the archived RDKit workflow (`benchmarks/heterocycle_energetics/compound_identity/generate_chemical_structures.py`,
kept verbatim). It reads the archived mapped graphs from the released records instead of absolute archive paths, keeps
the drawing code unchanged, and checks each of the 23 compounds:
- formula and ordered element and bond lists against the archived build records;
- canonical SMILES against the identity master and against Supplementary Table S26;
- the number key and the mapped N-site labels.

Its archive-ID rendition is **byte-identical** to the archived asset. The numbered rendition uses compound numbers in
bold, matching the manuscript. Graphical differences from the manuscript raster: label glyph rendering and small
resampling offsets (r = 0.945 at 300 px); structures, N-site labels, numbering and layout are the same.

## Other files

`*_manuscript_embedded.png`: re-encoded renditions extracted from the manuscript (Figs 1, 5, 6, Supplementary Fig. 1),
kept for comparison. Molecular renders in Fig. 6a,b are PyMOL raster assets (`Figure6/original/assets/`, with render
scripts). PyMOL sessions are not redistributed.
