Figure 6 final Codex reconstruction

Deliverables: Figure6_ISR_Final.pdf, .svg, .png and .tiff; 183 × 145 mm. PNG and lossless LZW TIFF are 600 dpi (4322 × 3425 pixels, subject to integer-pixel rounding). PDF/SVG preserve vector plots and editable Arial text; original molecular renders are embedded rasters. Existing figures and the scientific release have not been overwritten.

Read FIGURE6_CAPTION.md, SUPPLEMENTARY_INFORMATION_FIGURE6.md and NUMERICAL_PROVENANCE_REPORT.md for the final scientific language and numerical audit. The corrected second-order MAE is 0.2147905278 MV/cm, rounding to 0.21.

Rebuild (Python 3.11 with NumPy, Matplotlib, Pillow; Arial installed):

    python scripts/extract_data.py
    python scripts/plot_figure6.py
    python scripts/write_documentation.py

The first step verifies input hashes and reconstructs frozen derivatives and paired endpoint uncertainties. These scripts perform no quantum-chemical calculations. No external paths are needed for rebuilding. scripts/collect_sources.py documents the one-time collection from the original workspace and release; do not run it when only rebuilding the packaged figure.

Source data: derived plot-ready CSVs in source_data/, immutable JSON/CSV/protocols in source_data/archive/, and an original-path/hash manifest. Molecular inputs, original camera metadata, PDB/NumPy coordinates, PyMOL sessions and rendering scripts are in assets/. The original graphical reference is preserved there for comparison.

Quality assurance: checks/ contains a publication-width preview, independent PDF render and validation report. The intended left/right allocation is approximately 40/60; the original asymmetric architecture and all six plot types are retained. Column headings and interpretive text were removed to recover plotting space. Molecular figures use the original high-quality assets, not AI illustrations. The figure uses regular Arial with bold lowercase panel letters only. The original active-site callout frame is retained solely to link the enlargement.
