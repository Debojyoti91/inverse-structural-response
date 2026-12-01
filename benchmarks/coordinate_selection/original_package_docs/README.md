# ISR publication — release package (prepared 2026-10-26; NOT YET DEPOSITED)

This directory is the prepared data-and-code release for the manuscript
"Inverse structural response maps prescribed electronic changes onto molecular deformation and energetic accessibility".
It has **not** been uploaded to any repository. No repository URL, DOI or accession number exists yet; the manuscript's
Data and Code availability statements read "[to be supplied on deposition]".

| Folder / file | Contents |
|---|---|
| `archive_mirror/` | 321 files copied byte-for-byte from the research archive under their original relative paths (frozen Stage-32 design, evaluator, QM records and raw logs; finalization and Phase-IV analysis; Cases 1–3 analysis code and result JSONs; Case-4 release results). Hashes in `manifests/ARCHIVE_MIRROR_SHA256.json`. |
| `geometries/` | 33 XYZ files (Å): reference geometries, ISR geometries, Stage-32 clamp endpoints, methylaminyl R0/ISR-1/ISR-2/benchmark structures. |
| `figure_code/` | Scripts that draw main Figs 1–5, Extended Data Fig. 1 and the equation images from `../SOURCE_DATA`. |
| `document_build/` | Markup → JSON → .docx pipeline used to build the manuscript and SI. |
| `qc/` | `qc_publication.py` (independent numerical/structural QC) and its latest `QC_RESULTS.json`; `verify_references.py` and `REFERENCE_CROSSREF_CHECK.json` (Crossref reference audit). |
| `reproduce/` | `verify_reproduction.py` (zero-QM reproduction check) and the record of the 2026-10-26 run. |
| `environment/` | `requirements.txt`, `DEPENDENCIES.md`. |
| `manifests/` | Mirror hashes, source-data hashes, package hashes. |
| `assemble_package.py` | Rebuilds `archive_mirror/` and `geometries/` from the archive (read-only on the archive). |
| `DATA_INVENTORY.md`, `CODE_INVENTORY.md`, `REPRODUCTION.md`, `LICENSE_STATUS.md`, `RELEASE_LIMITATIONS.md` | Release documentation. |

Start with `REPRODUCTION.md`. Read `RELEASE_LIMITATIONS.md` before you deposit anything.
