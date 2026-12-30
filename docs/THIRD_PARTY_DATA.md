# Third-party data and how to obtain it

Values that did not originate in the ISR campaign fall into the classes below. None of them is placed under the
repository's licences (MIT for code, CC BY 4.0 for original data). Ledger rows that
compare with literature or experiment have status class 4 and name their source.

| Item | Source | Licence evidence | In this release |
|---|---|---|---|
| Butadiene photoelectron trace: 147 vector vertices of the X band (Data S1 "Butadiene PES"!B59:F205; Fig. S3A) | Replot in D. M. P. Holland et al., Phys. Chem. Chem. Phys. 26, 15130 (2024), doi:10.1039/D4CP00053F, ESI Fig. S2, of the measurement in D. M. P. Holland et al., J. Phys. B 29, 3091 (1996), doi:10.1088/0953-4075/29/14/020 | Article: CC BY-NC (the page says 4.0, Crossref says 3.0); the ESI has no separate statement; J. Phys. B: no open licence | **Not included.** Regenerate with `tools/extract_butadiene_pes_trace.py` (below) |
| Butadiene band areas, height ratios, origins and first moments (table S14; Fig. 2G–H; fig. S3B) | Measured by the author on that trace | Derived measurements | Included (`reproduction/inputs/spectroscopic_benchmarks/derived/`) as class-4 values with the citation |
| Literature reference values, Borgman et al. 2025 (302 rows) and Jodra et al. 2023 (11 rows, including five SI geometries) | doi:10.1021/acs.jctc.5c00645; doi:10.1021/acs.jctc.3c00490 | CC BY 4.0 (PMC12461792, PMC10536970) | Included in `reproduction/inputs/literature_and_scaling_benchmarks/literature_reference_values.csv`; attribution required |
| Literature reference values, Bettens et al. 2020 (100 rows) | doi:10.1039/C9SC04507D | CC BY-NC 3.0 (PMC8148320) | **Not included.** Indexed without values in `literature_reference_values.WITHHELD_ROWS.csv`; no check uses them |
| Experimental reference values (`MASTER_EXPERIMENTAL_COMPARISON.csv`; Table 1C; table S13) | Zhou and Andrews 1999 (10.1063/1.479216); Hou et al. 2008 (10.1063/1.2973635); Bishop and Cheung 1982 (10.1063/1.555658); Garberoglio et al. 2024 (10.1063/5.0187774); NIST Chemistry WebBook (10.18434/T4D303); Holland et al. 1996 | No open licence (AIP, IOP); NIST SRD terms | Cited factual values with DOIs |
| KSI field −144 ± 6 MV/cm | Fried, Bagchi and Boxer, Science 346, 1510 (2014), doi:10.1126/science.1259802 | AAAS; no open licence | Cited value |
| Anthracene literature Hessian and logs; Jodra et al. code; article and SI PDFs | Published supporting information and software | Third-party | **Not included** |
| PDB 5KP4, 1OH0 | wwPDB | CC0 1.0 | Used in v1 records; cite the entries |

## Regenerating the butadiene trace

1. Download the ESI `d4cp00053f1.pdf` of doi:10.1039/D4CP00053F from the publisher. The copy used for the
   manuscript had SHA-256 `050ce7af6ed86c36ec56cdc7cea09bb9a57f34809f3a98a9600561ffb3237084`.
2. `pip install pymupdf` (not a dependency of `isr`).
3. Run
   ```
   python tools/extract_butadiene_pes_trace.py d4cp00053f1.pdf trace.csv \
       --expect 71371aeaa13f37e2702b6627721230d6758e3aa29857f421972c663c85e38557
   ```
   The tool reads the vector polyline from the PDF drawing operators (no raster digitization) and calibrates the
   energy axis on the eight labelled ticks. With the PDF above it reproduces the withheld Data S1 block byte for
   byte: 147 vertices, calibration residual 0.07 meV rms.
4. For the first moment, use `isr.spectroscopy.trace_first_moment` with the window upper limit 0.62817 eV above
   E00, and compare with `reproduction/inputs/spectroscopic_benchmarks/derived/BD_PES_EXPERIMENT_VS_ISR.json`.

Whether the trace or the Bettens rows can go into a public deposit is an author decision (see the release notes).
