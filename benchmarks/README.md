# Benchmarks

Each folder holds the archived inputs and records for one group of manuscript studies, copied byte-for-byte from
the research archive (hashes: `provenance/ARCHIVE_TO_RELEASE_MAP.csv`). The regression tests in `tests/regression/`
recompute the reported numbers from these inputs with the `isr` package. No quantum chemistry is run.

| Folder | Manuscript | Reproduced by |
|---|---|---|
| `molecular_response/` | §2.2, Fig. 2, Tables S2–S3, S10, S17; cohort counts | `test_triazine.py`, `test_cohorts_and_coordinate_selection.py` |
| `collective_modes/` | §2.3, Fig. 3, Tables S4–S5 | `test_triazine.py` (uses `molecular_response/data/triazine124` and Stage-25 records in `heterocycle_energetics/archive_records/stage25`) |
| `nonlinear_response/` | §2.4, Fig. 4, Tables S6–S9 | `test_methylaminyl_and_pole_rule.py` |
| `heterocycle_energetics/` | §2.5, Fig. 5, Table 1, Tables S11–S17, S26–S27, Extended Data Fig. 1 | `test_heterocycle.py`, `l21_dependency_audit.py` |
| `coordinate_selection/` | §2.3 (clamp selection), Extended Data Figs 2–10, Tables S18–S25 | `test_cohorts_and_coordinate_selection.py` (frozen Stage-32 evaluator) |
| `ksi_electrostatics/` | §2.6, Fig. 6, Tables S28–S29 | `test_ksi.py` |

Files named `archive_records/`, `archive_mirror/`, `ksi_release/`, `data/`, `audit/` are **verbatim historical records**.
Some contain the original absolute paths and are not edited, to preserve their hashes. Archived stage scripts are
provenance: they reference the original archive layout and are not meant to be executed from the repository.
