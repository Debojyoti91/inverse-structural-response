# Coordinate selection: predefined Stage-32 clamp-selection comparison

- `archive_mirror/`: the 321-file Stage-32 mirror from the original reproducibility package (frozen design,
  frozen evaluator, QM records and raw logs, finalization and Phase-IV retrospective analyses), verified against
  `manifests/ARCHIVE_MIRROR_SHA256.json`.
- `geometries/`: 33 XYZ files (triazine, acrolein, vinylacetylene, clamp endpoints, methylaminyl structures).
- `original_reproduce/`, `original_package_docs/`: the earlier package's reproduction script and documentation (provenance).

`tests/regression/test_cohorts_and_coordinate_selection.py` re-runs the frozen evaluator in-process on the mirrored raw
records. All 22 unit outcomes and the primary verdict `ISR_HIGHER_PRIMARY_SUCCESS` (compliance 4/4, gradient 2/4)
are reproduced. The Phase-IV mechanism analysis is retrospective. Do not run the Phase-3 execution code; it is
authorisation-gated and kept as provenance.
