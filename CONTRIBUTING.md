# Contributing

This repository accompanies a research article. Contributions are welcome as issues or pull requests.

- **Bugs**: include a minimal input (Hessian, gradient), the expected and observed output, and your
  Python, NumPy and SciPy versions.
- **Code**: keep core dependencies to NumPy and SciPy, add unit tests (`tests/`), and run
  `pytest -m "not regression and not science"` and `python -m reproduction.run_all --out <tmpdir>`.
- **Archived records** in `reproduction/inputs/`, `benchmarks/`, `source_data/` and `provenance/` are
  hash-bound research records. Do not edit them; corrections are documented, never applied silently.
- **Scientific scope**: do not add claims that the released evidence does not support. Electronic-structure
  calculations are outside the package (Level 3).
- Released files must not contain personal paths, host names, credentials or third-party material without
  a licence that permits redistribution.
