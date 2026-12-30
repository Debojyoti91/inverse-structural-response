# Level-2 reproduction of the Science manuscript

```bash
pip install ".[test]"
python -m reproduction.run_all --out /tmp/isr_level2      # refuses a non-empty or in-repository directory
pytest -m science                                         # the same checks as a test
```

No quantum chemistry, HPC, network access or files outside the repository are used. Every input is
read through `reproduction/common.read`, which refuses paths outside the repository and records the
SHA-256 of each file read (`INPUT_SHA256.csv` in the output).

## Modules

| Module | Manuscript content (authoritative numbering) |
|---|---|
| `m01_framework` | Eqs. 1–5 identities; Fig. 1C (1/r and 1/(1−r)); Fig. 1A–B schematics |
| `m02_triazine` | Fig. 2A–D, tables S3–S4: 1,2,4-triazine response, mode shares, PED shares, angle restraint, DFT checks, 25-case shortest-route survey |
| `m03_restraints` | Fig. 3, table S5: acrolein and vinylacetylene distance restraints and retention |
| `m04_selectivity` | Fig. 4, tables S2B–S2F: BD, VA, MMN selectivity, constrained stationary points, curvature decomposition |
| `m05_compatibility` | table S2A and cohort statements: 15-pair energy-metric compatibility, request ledger, frontier-midpoint penalties |
| `m06_nonlinear` | table S6: methylaminyl second-order response, poles, pole/locality rule |
| `m07_ksi` | Fig. 5D–F, `data/Fig5E.csv`, fig. S2, tables S7–S9: KSI susceptibility, clamp loss, gradient transfer, embedding |
| `m08_benchmarks` | Table 1A–C, Fig. 2E–F, fig. S1, tables S1, S10, S13: literature benchmarks and spectroscopic tests |
| `m09_spectroscopy` | table S14, Fig. 2G–H, fig. S3: butadiene photoelectron vibrational structure |
| `m10_matrix_free` | tables S11–S12: matrix-free prototype replay; QM cost records; matched-request outcomes |

Numbering and section names follow the authoritative LaTeX package (SHA-256 2004e3ad…). `run_all` replaces
each module's location string with the entry in `reproduction/AUTHORITATIVE_LOCATIONS.csv`. That file also
records where the printed value was found and how the location was resolved. The module's own string is kept
in the `module_location` column. `reproduction/statements.py` holds the checks for the nine statements that
rc.1 left unresolved.

## Output columns (`RESULTS.csv`)

`check_id, module, manuscript_location, quantity, published_value, reproduced_value, units, archived_value,
abs_diff_published, tolerance, result, status_class, status_class_name, verification_method, note, sources,
module_location`

- `published_value` is the value printed in the manuscript (string, as printed). `<x` / `>x` denote bounds.
- Default tolerance: half a unit in the last printed digit.
- `archived_value` is compared with the unscaled reproduced value at the stated relative tolerance.
- `result`: PASS, FAIL, DISCREPANCY (a printed value that its archived source contradicts; documented, never
  counted as PASS) or NOT_COMPUTED (literature values, schematics, Level-3 quantities, disclosed limitations).

## Status classes

1. Independently reproduced (recomputed with the package from primary arrays: Hessians, gradients, energies).
2. Re-derived from primary outputs (arithmetic on archived QM endpoints, e.g. energy differences and ratios).
3. Verified against an archived value (read from an archived record; not a reproduction).
4. Literature or experimental reference.
5. Schematic.
6. Requires an expensive calculation (Level 3).
7. Unresolved (missing data or open question; documented in the row note). No row of rc.2 is in this class.
8. Disclosed limitation (the manuscript itself states that an effect is unquantified; there is no numerical claim
   to verify).

## Known reproduction notes

- `MF.proto.ksi`: CG iteration counts for the ill-conditioned KSI cluster at 1e-6/1e-8 differ by up to two
  iterations between NumPy/BLAS builds; exact in the archival environment. Tolerance ±2.
- `RST.quad*`: the archived quadratic contributions (4.45/0.53 meV) are class 3; an independent re-derivation
  gives 4.40/0.16 and is reported in the row note.
- Shortest-Cartesian survey: all 25 combinations in 10 molecules are recomputed (1.098–2.235, median 1.267;
  `TRZ.short_survey*`). The archived ratios match to 4e-15. The minimum-norm Cartesian route uses the Euclidean
  metric of the vibrational subspace (G = NᵀN in mode coordinates).
- Gradient cosines (`CMP.*`, `RST.overlap`) follow the archive: gradients are compared in the inverse-Hessian
  metric, displacements in the energy (K) metric.
- `MF.C12.cold_S11`, `DS1.S11.D19`, `DS1.S11.D20`: documented discrepancies between table S11A or Data S1 and the
  archived run records (0.6337 and 1.7188 core-h).
