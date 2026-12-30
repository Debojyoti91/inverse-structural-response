# Changelog

## 2.0.0 (2026-12-30)

First v2 release. The content is that of 2.0.0-rc.2, with these changes:
- Licences in effect: MIT for the code and CC BY 4.0 for the original scientific data, copyright (c) 2026
  Debojyoti Das. Third-party material remains excluded or attributed separately (`docs/THIRD_PARTY_DATA.md`).
- Version 2.0.0; CITATION.cff without DOI placeholders (no archive DOI has been assigned); the ChemRxiv
  preprint DOI is retained.
- Published as one commit on top of v1.0.0. The release-candidate history is kept privately because it contains
  third-party values (CC BY-NC) that the public release withholds.

## 2.0.0-rc.2 (release candidate; unpublished)

Incremental revision of rc.1 against the authoritative LaTeX package of the Science manuscript
(`ISR_LaTeX_Spectroscopy_Revision.zip`, SHA-256 2004e3ad…). No new electronic-structure calculation was run.
The `isr` API is unchanged.

### Changed
- Manuscript locations follow the authoritative package. Every Level-2 row receives its authoritative location
  from `reproduction/AUTHORITATIVE_LOCATIONS.csv`, and the module's own string is kept as `module_location`.
  Changed numbering:
  - Table 2 → table S14;
  - Table 1 → Table 1A/1B/1C;
  - provisional Fig. 5E → Fig. 5F;
  - the new Fig. 5E is the clamp loss in `data/Fig5E.csv`;
  - section names now follow the authoritative headings.
- Journal-specific input directory names replaced by descriptive ones (`reproduction/DIRECTORY_NAME_MAP.csv`).
  Original archive paths are kept in `INPUT_PROVENANCE.csv`, and archived records are byte-identical.
- `docs/science_map/` renamed `docs/manuscript_map/`.
- Published values updated where the authoritative text prints more digits, and checked at the tighter tolerance:
  - TRZ.oop1/oop2: 319.6 and 385.4 cm⁻¹;
  - KSI.slope_*/pred_*: 2.27923, 4.9013, 2.89118 and 4.9058;
  - BM.water.lit: Table 1A prints 0.38.
- `literature_reference_values.csv`: the 100 Bettens et al. 2020 rows (CC BY-NC 3.0, unused by any check) are
  withheld and indexed without values in `literature_reference_values.WITHHELD_ROWS.csv`.
- Status class 8 (DISCLOSED_LIMITATION) added for an effect the manuscript itself states is unquantified
  (PES.edge).
- `LICENSE-DATA` (still a proposal, not in effect): its scope now names `reproduction/inputs/` and the derived
  spectral measurements, and it lists the third-party sources by licence (CC BY 4.0, no open licence, NIST SRD,
  CC BY-NC withheld). `docs/THIRD_PARTY_DATA.md` was rewritten from a per-source licence review.
- README: a "Use of artificial intelligence" section quoting the manuscript's disclosure; the Level-2 summary;
  the Table S14 reference. CITATION.cff: the title no longer names a journal, and licence, copyright holder,
  ORCID and DOI are marked pending.

### Added
- `reproduction/statements.py`: Level-2 checks for the nine statements left unresolved (class 7) in rc.1. Each
  is computed from archived records. The original check IDs are kept, with sub-IDs for further components:
  - 1,2,4-triazine PED shares;
  - the 25-case shortest-Cartesian survey: 1.098–2.235, median 1.267, 10 molecules;
  - table S3 heterocycle rows;
  - acrolein angle opening, its 68 % share, and the predicted-vs-relaxed overlap ≥ 0.99676;
  - Π(μ,η) 1.205–2.112 and the π-HOMO cosines 0.9859–0.9937;
  - the table S12 count of 4 without setup costs;
  - the PES window edge as a disclosed limitation.
- Full-precision checks of tables S2C–S2F, S4, S5 and S6, and of `data/Fig5E.csv` (binary64).
- Data S1 'S11 Performance'!D19 and D20 rows as documented discrepancies. The workbook stores 0.63 and 1.72; the
  run records give 0.6337 and 1.7188 core-h.
- 456 archived input files (finite-difference stencils, certification records, frontier descriptors), copied
  byte-identically, with provenance rows.
- `tools/extract_butadiene_pes_trace.py`: regenerates the withheld 147-vertex butadiene trace byte-identically
  from a user-obtained copy of the publisher's ESI.
- Tests: authoritative location for every row; no class-7 rows; shortest-route survey range.

### Documented discrepancies (not corrected in archived records)
- Table S11A prints 0.630 core-h for the C12H14 cold start; the run record gives 0.6337, which rounds to 0.634.
- Data S1 D19 (0.630) and D20 (1.720) are stored rounded.

## 2.0.0-rc.1 (release candidate; unpublished)

Accompanies the Science manuscript *Inverse structural design through electronic response*.

### Added
- `isr.selectivity`: energy-metric cosine (Eq. 2), selectivity penalty 1/(1−c²) (Eq. 4), retained
  susceptibility, induced change, residual gradient, signed cross-term mode contributions, frontier
  decomposition identity, tangent basis, projected Lagrangian Hessian, curvature decomposition,
  spectral-asymmetry bound, curvature resolution (archived five-term rule, floor 2e-5 Eh/bohr²),
  3u classification of constrained stationary points, KKT re-check, stationarity-gap estimate.
- `isr.matrix_free`: finite-difference Hessian–vector products (Eq. S6; archived step 0.005 bohr),
  conjugate gradients with residual snapshots (strict or non-strict stopping), Jacobi preconditioning,
  Eq. S7 normalisation and force imbalance, secant closure loop, rigid-body basis/projector, projected
  pseudo-inverse.
- `isr.transfer`: gradient-transfer recovery (Eq. 5), Cartesian vs inverse-Hessian cosines, slope fraction.
- `isr.spectroscopy`: mode relaxation energies and Huang–Rhys factors, 0 K multimode Poisson sticks
  (archived construction), windowed stick and trace first moments.
- `isr.observables`: bond-axis field (Eq. S3), vertical IP, shortest-Cartesian strain ratio, thermal RMS.
- `reproduction/`: Level-2 Science reproduction (`python -m reproduction.run_all --out DIR`), with 10
  modules, released inputs (`reproduction/inputs/`, 262 files, 8.9 MB; 20 sanitised for paths/host names) and
  `INPUT_PROVENANCE.csv` (original SHA-256, released SHA-256, sanitisation rules); `MANUSCRIPT_ITEMS.csv` and
  `tools/build_science_map.py` (reproducibility map); documented-discrepancy reporting (`DISCREPANCY` rows).
- Tests: `tests/test_v2_modules.py` (synthetic), `tests/regression/test_science_reproduction.py`.
- Docs: `docs/API.md`, `docs/SCIENCE_REPRODUCTION.md`, `docs/LEVEL3_ELECTRONIC_STRUCTURE.md`,
  `docs/THIRD_PARTY_DATA.md`; `CONTRIBUTING.md`; `.gitignore`.

### Changed
- Version 2.0.0rc1 (PEP 440); README, CITATION.cff, CAPABILITIES and KNOWN_LIMITATIONS rewritten for v2.
- pytest configuration adds `pythonpath = ["."]` and the `science` marker.

### Removed
- Seven tracked `.DS_Store` files (removed from the tree only; still present in the v1 commit).

### Unchanged
- All v1.0.0 records, figures, source data, provenance and tests (Nature-format manuscript).

## 1.0.0 (commit f47bdb6, 2026-12-01)

Initial publication release for the earlier Nature-format manuscript; see `docs/RELEASE_NOTES_v1.0.0.md`.
