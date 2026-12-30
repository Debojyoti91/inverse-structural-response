# Manuscript reproducibility map (snapshot of the release run)

Produced by

```bash
python -m reproduction.run_all --out RUN
python tools/build_science_map.py --run RUN --out docs/manuscript_map
```

Locations follow the authoritative LaTeX package of the manuscript (ISR_LaTeX_Spectroscopy_Revision.zip,
SHA-256 2004e3ad…). They are applied from `reproduction/AUTHORITATIVE_LOCATIONS.csv`, which also records where
each printed value was found and how its location was resolved. Each module's own location string is kept in
the `module_location` column.

| File | Content |
|---|---|
| `MANUSCRIPT_REPRODUCIBILITY_MAP.csv` | One row per manuscript quantity and one per figure panel, table part, Data S1 sheet and `data/Fig5E.csv`. Columns: location, published value, archive, source hash, released input, script, command, expected output, method, tolerance, status and limitations |
| `MANUSCRIPT_REPRODUCIBILITY_MAP.md` | Human-readable summary, documented discrepancies, disclosed limitations and unresolved items |
| `ITEM_COVERAGE.csv` | The quantitative rows that support each panel, table and sheet |
| `FIGURE_SOURCE_DATA_INDEX.csv` | Per figure panel: type, numerical source in the release and number of rows |
| `LEVEL2_RESULTS.csv` | `RESULTS.csv` of the release run (Python 3.12.13, NumPy 2.6.0, SciPy 1.18.1) |
| `MODULE_INPUTS.csv` | Released inputs read by each module, with SHA-256 |

On the tested versions, a fresh run should reproduce `LEVEL2_RESULTS.csv` exactly. On other NumPy or BLAS builds the
last digits of some floats can differ, but never the PASS/FAIL outcome (see `docs/SCIENCE_REPRODUCTION.md`).
