# Code and data availability; third-party attribution

> **v2 note (2.0.0).** This page describes the v1.0.0 release. For v2, the Level-2 inputs for the
> manuscript are in `reproduction/inputs/` (provenance in `reproduction/INPUT_PROVENANCE.csv`) and are explained in
> `docs/SCIENCE_REPRODUCTION.md`. Third-party values that cannot be redistributed under the proposed data licence are
> withheld from the public files and listed, with retrieval instructions, in `docs/THIRD_PARTY_DATA.md`. Code is
> MIT and original data CC BY 4.0 (`LICENSE`, `LICENSE-DATA`).

## Statements drafted for the v1.0.0 manuscript (historical)

**Code availability.** The inverse-structural-response software, analysis and figure-generation
scripts, regression tests and reproduction instructions are available at
https://github.com/Debojyoti91/inverse-structural-response (release v1.0.0). Figures and
manuscript numbers can be regenerated from the released source data without quantum-chemical
calculations.

**Data availability.** Source data for all main and Extended Data figures and tables, frozen
prediction records, input structures, derivative arrays used in the reproduced analyses, and
validation records are provided with the code release. Raw quantum-chemical outputs not included in
the release (about 27 GB) are listed with SHA-256 hashes in the release provenance records and are
available from the author. The KSI structure was taken from PDB entry 5KP4.

## What is and is not redistributed

| Item | Redistributed? | Note |
|---|---|---|
| Source code written for this project (`src/`, `tests/`, `tools/`, `figures/*.py`, `benchmarks/*/*.py`) | yes, MIT | copyright (c) 2026 Debojyoti Das |
| Archived research records (JSON/CSV/MD/XYZ, selected logs, NumPy arrays) | yes, CC BY 4.0 | verbatim copies; hashes in `provenance/ARCHIVE_TO_RELEASE_MAP.csv` |
| Manuscript and SI `.docx` | **no** | only figure renditions and table transcriptions derived from them |
| Publisher PDFs (Wu & Boxer 2016 and SI) | **no** | cited by DOI. `ksi_release/.../sources/SOURCES.md` records retrieval and hashes |
| Numerical values from Wu & Boxer (2016), SI Table S5 | yes (facts, cited) | `PUBLISHED_TABLE_S5.csv` with DOI and page reference |
| PDB entries 5KP4 and 1OH0 | yes | wwPDB data are released under CC0 1.0; cite the entry and the wwPDB |
| NIST/Hunter–Lias proton affinities | numbers cited only | NIST SRD 69 entries C583619, C533379, C10500579; Hunter & Lias 1998 |
| Third-party software (PySCF, geomeTRIC, Multiwfn, RDKit, PyMOL, NumPy, SciPy, matplotlib, pandas, Pillow) | **no** | dependencies only; install separately |
| PyMOL sessions (`.pse`) | no | rendering scripts and PNG outputs included |
| Raw SCF checkpoints, most QM `.out` and `.log` files, stencil files, 28 MB graph-isomorphism enumeration | no | archive-only; listed in the archive inventory (`SOURCE_ARCHIVE_SHA256SUMS.txt` in the original archive) |
| Credentials, private configuration | none present | `validation/SECURITY_AND_HYGIENE_SCAN.json` |

## Third-party software (dependencies, not bundled)

| Package | Version used | Licence (upstream) | Role |
|---|---|---|---|
| NumPy | 2.4.6 | BSD-3-Clause | core |
| SciPy | 1.17.1 | BSD-3-Clause | core (Cholesky, Brent) |
| matplotlib | 3.11.2 | matplotlib licence (PSF-style) | figures |
| pandas | 3.0.6 | BSD-3-Clause | figure scripts |
| Pillow | 12.3.0 | MIT-CMU (HPND) | figure comparison |
| pytest | ≥ 7 | MIT | tests |
| PySCF | 2.14.0 | Apache-2.0 | original QM (Level 3 only) |
| pyscf-dispersion | 1.5.0 | Apache-2.0 | D3(BJ) (Level 3 only) |
| geomeTRIC | 1.1.1 | BSD-3-Clause | constrained optimisation (Level 3 only) |
| Multiwfn | 2026.7.15 | see the Multiwfn website; free for academic use, check its terms | Hirshfeld populations (Level 3 only) |
| RDKit | 2024.09.6 | BSD-3-Clause | 2-D structure depictions |
| PyMOL | (as recorded in render scripts) | open-source or Schrödinger licence | molecular renders |

Upstream licence names are given for orientation and should be confirmed by the authors before release.

## External data and literature cited

- Wu, Y. & Boxer, S. G. *J. Am. Chem. Soc.* **138**, 11890–11895 (2016). https://doi.org/10.1021/jacs.6b06843 (Supporting Information Table S5).
- PDB 5KP4: crystal structure of *Pseudomonas putida* KSI bound to 19-nortestosterone. https://doi.org/10.2210/pdb5KP4/pdb
- PDB 1OH0 (used in the Wu–Boxer reconstruction workflow). https://doi.org/10.2210/pdb1OH0/pdb
- Hunter, E. P. L. & Lias, S. G. *J. Phys. Chem. Ref. Data* **27**, 413–656 (1998). https://doi.org/10.1063/1.556018; NIST Chemistry WebBook SRD 69.
