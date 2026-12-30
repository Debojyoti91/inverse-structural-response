# Known limitations and open items

## v2.0.0 (Science manuscript)

1. **Manuscript version.** Locations and printed values are checked against the authoritative LaTeX package
   (`ISR_LaTeX_Spectroscopy_Revision.zip`, SHA-256 2004e3ad…7851b), which resolves rc.1 item 1. The package is not
   redistributed.
2. **MMN selectivity.** The paired MMN endpoint is a constrained saddle, with one negative projected Lagrangian
   curvature of −0.00562 ± 0.00020 Eh/bohr². 18.685 is an upper bound on the minimum strain ratio, not a
   minimum-to-minimum ratio. ISR-2 for MMN has no data.
3. **Second-order ISR did not predict the MMN instability** from the reference geometry.
4. **KSI.** The pocket test is coupled QM/MM on 56 atoms with 3857 atoms fixed, alongside whole-complex MM with
   implicit solvent. There is no whole-protein coupled QM/MM and no experimental validation of the computed
   fields. Normal modes, density grids and electrostatic-potential grids for some Fig. 5 panels were never stored
   and are not generated here.
5. **Butadiene PES.**
   - 0.141 eV vs 0.166 ± 0.007 eV is a windowed first-moment comparison within 0.63 eV of the origin. The ~85 % is
     not the fraction of the complete relaxation energy recovered, and the ±0.007 eV is background sensitivity in
     one digitised spectrum.
   - The model reproduces the dominant C=C intensity and underestimates two weaker features (×2.5, ×2.9).
   - The effect of line shapes and edge treatment is unquantified, as the manuscript states (status class 8,
     `PES.edge`).
   - The 147-vertex trace is third-party (CC BY-NC) and is not redistributed. `tools/extract_butadiene_pes_trace.py`
     regenerates it from the publisher's file.
6. **Shortest-Cartesian survey (resolved).** The 25 combinations in 10 molecules are recomputed from the
   archived systems: 1.098–2.235, median 1.267. rc.1 had only 18 combinations; the remaining inputs are now released.
7. **Archived quadratic estimator (acrolein).** The archived 4.45/0.53 meV contributions are verified against the
   archive only. An independent re-derivation gives 4.40/0.16. This is documented, not corrected.
8. **Matrix-free QM costs** (core-hours, memory) are archived run records (class 3), and reproducing them is
   Level 3. CG iteration counts on the ill-conditioned KSI cluster vary by up to two iterations across BLAS builds.
   - Table S11A prints 0.630 core-h for the C12H14 cold start, but the run record gives 0.6337 (documented
     discrepancy).
   - Data S1 D19 and D20 are stored rounded (documented discrepancies).
9. **Reverse coverage.** Every number printed in the authoritative main text, SI and tables was triaged
   (`01_MANUSCRIPT_RECONCILIATION/work/UNCOVERED_TRIAGE.csv` in the release-candidate workspace). Numbers that no
   Level-2 row checks are listed there with the archived record or Data S1 cell that holds them. Locating a
   value in a record is not reproduction.
10. **Removed claims.** The seven-case aggregate error statistics removed from the manuscript are not reinstated.
11. **Licences.** MIT for code and CC BY 4.0 for original data, copyright (c) 2026 Debojyoti Das.
    Third-party material is excluded or attributed (`docs/THIRD_PARTY_DATA.md`).

## v1.0.0 (Nature-format manuscript; retained for the historical record)

### 1. Manuscript version used

The requested files `ISR_Nature_Manuscript_L21_Corrected.docx` and
`ISR_Supplementary_Information_L21_Corrected.docx` were **not found** on the preparation machine, in two
searches (2026-11-30, about 20:37 and 23:27 CST: Spotlight, the home directory, the full local disk and iCloud).
The release was audited against the newest pair available,
`ISR_Nature_Manuscript_Final_Response.docx` and `ISR_Supplementary_Information_Final_Response.docx`
(both 2026-11-30 19:28). That pair contains the L21 disclosures (main text §2.5; SI S9 and S16) and the figure and
table numbering of the coverage map (`validation/MANUSCRIPT_DOCUMENT_CHECK.json`). **Equivalence with the
L21-corrected files is not assumed and has not been verified.** When they are available, run
`python tools/check_manuscript_documents.py --main <…L21_Corrected.docx> --si <…L21_Corrected.docx>` and
re-run `tools/reproduce_manuscript_numbers.py`; the correction log (`docs/MANUSCRIPT_CORRECTION_LOG.md`) must then
be re-checked against them.

- main: `8fc627683341b2b78739f3cfc4e17fc64840e709943431485f0d12ec5ce59ecf`
- SI: `57ff1049ec21fd3553b752ad76d528e409a3644dcc6c87627c210a32ac0afccf`

The manuscript files are not redistributed in this repository.

### 2. Scientific scope (from the manuscript; unchanged)

- ISR is local. It requires a positive-definite Hessian at a verified minimum, a fixed electronic
  state and a linear or quadratic property expansion. Satisfying the expansion is not the same as
  QM target attainment, which is not the same as physical realisability.
- Prospective heterocycle results: 2 of 4 triazine E1 candidates certified (compound 2 only for the
  retained conformer pair); compound 3 not certified (γ 0.430); compound 4 not eligible; compound 6
  indeterminate; **0 of 6 pyrimidines reached the target**. Library ordering outperformed ISR guidance
  in the small ordering comparison (Extended Data Fig. 1).
- Seeded cohort 31/48 (31/36 with valid state definitions). All failures, partials and
  setup-invalid challenges are retained in the released records and counts.
- Conventional constrained optimisation succeeded in 8/9 matched tasks versus 7/9 for ISR and used
  less compute in 6 of 7 jointly successful cases. No general speed advantage is claimed.
- The pole/locality rule missed 3 of 9 failures (FN) and flagged one success (FP).
- KSI collective study: 6 of 8 endpoints met the field and energy criteria. Both bond-preserving
  predictions failed. The original occupied-overlap criterion failed at all eight endpoints, and
  full orbital stability passed at three only. Rigid-body sum rules and three soft Hessian-vector
  checks failed. The endpoints are **not** certified constrained minima. Independent finite-difference
  verification of the field gradient is incomplete.
- Wu–Boxer directional benchmark: first-order verdict FAIL; second-order strict verdict
  NOT BENCHMARKABLE; amended (post hoc) verdict PASS WITH QUALIFICATIONS. This is a computational
  comparison with Wu & Boxer (2016), **not** experimental Stark validation. The reconstructed
  reference differs from the published one (2.552 vs 2.480 Å). The two KSI field definitions must not
  be combined.
- Fluctuation identities are analytical consequences of the harmonic model. No ensemble, MD or
  MACE-POLAR study has been performed.

### 3. Incomplete or excluded studies (not counted as evidence)

| Study | Location | Status |
|---|---|---|
| Wu–Boxer minimum-energy extension | `benchmarks/ksi_electrostatics/ksi_release/incomplete/` | paused after optimiser iteration 19 (projected gradient 1.5e-3 vs 1.5e-4 threshold); no Hessian, prediction or endpoint. D3 sensitivity, remaining stability calculations, alternative functionals and independent field-gradient finite differences were **not** performed |
| KSI "experimental benchmark" variants (`ISR_Experimental_Crystal_Benchmark`, `KSI_ISR_Experimental_Benchmark`, `KSI_ISR_Experimental_Geometry_Benchmark`) | archive only | archived verdicts NOT BENCHMARKABLE; not in the manuscript; not released |
| `KSI_INTACT_ISR/` (intact-protein study) | archive only | being written to during release preparation (files modified 2026-11-30 20:36); in progress, not in the manuscript, untouched and not released |

### 4. Reproducibility qualifications

- **Figure 5 and Supplementary Fig. 1 manuscript renditions** are regenerated by
  `figures/Figure5/figure5_publication.py` and `figures/SupplementaryFigure1/structures.py` (RDKit required).
  They match the approved figures' plotted data exactly (Fig. 5) and the 23 compound identities (Supp. Fig. 1),
  but they are **not pixel-identical** to the manuscript rasters, which were relabelled by hand (overpainted
  patches). The graphical differences are listed in `figures/README.md`. The archive-ID renditions remain
  byte-identical to the archived assets.
- **Byte-identical figures** are verified with Python 3.11.17, matplotlib 3.11.2, pandas 3.0.6,
  NumPy 2.4.6 and RDKit 2024.09.6 on macOS arm64. Figure 6 additionally needs Arial. Other versions or platforms
  (including CI on Linux) are expected to give visually equivalent but not byte-identical PNGs, and
  CI does not compare figures. Molecular renders in Fig. 6a,b are PyMOL raster assets. The render
  scripts are included, but PyMOL sessions (`.pse`) are not redistributed.
- **ARCHIVED values.** Some table entries (S14–S17, S20–S24, and QM endpoint values everywhere) can
  only be read from archived records; recomputing them requires new QM, which is out of scope.
  See `validation/NUMERICAL_REPRODUCTION_REPORT.md`.
- **Manuscript correction MC-1.** The SI (S20.2) prints the ISR-2 MAE as 0.22 MV cm⁻¹. The full-precision value
  is 0.2148, correctly rounded 0.21. The correction is logged in `docs/MANUSCRIPT_CORRECTION_LOG.md` for the
  authors to apply. The manuscript files and archived records are not edited.
- **Frozen-forecast rounding.** Frozen angle sums differ from sums of full-precision components by
  ≤ 7×10⁻⁴°; the component rounding used in 2026 is not recorded.
- **T02 label.** The frozen T02 bracket label names L01/L02, but its upper angle bound is the
  observed L21 increment. See `provenance/T02_SOURCE_LABEL_ERRATUM.md`. The frozen file is unchanged.
- **L21 matched-reference linkage** remains UNRESOLVED (`docs/L21_PROVENANCE.md` §5).
- **Table transcriptions** (`source_data/manuscript_table_transcriptions`) lose characters held in
  Word equation objects (often minus signs and symbols). They are a cross-check aid, not source data.
- **Local paths in verbatim records (privacy Option 2 applied).** Of 245 archived text records with local
  paths, 34 that are not hash-bound were replaced by sanitized copies (`provenance/SANITIZATION_MAP.csv`; marked
  `SANITIZED_NOT_BYTE_IDENTICAL`). 211 hash-bound records keep the account name and directory layout so that every
  recorded integrity link holds (`provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv`). See `docs/PRIVACY_ASSESSMENT.md`.
- **Level 3 (full QM rerun)** was not executed. Archived stage drivers are provenance records with
  hard-coded paths, and some are authorisation-gated. Raw QM outputs, checkpoints, densities and
  stencil files of most stages are archive-only (27.5 GB).

### 5. Release metadata still requiring author confirmation

Author list, affiliations, ORCID, funding, licence ownership and approval, DOI and repository URL
(see `CITATION.cff`, `LICENSE`, `docs/RELEASE_INSTRUCTIONS.md`). Nothing was invented.
