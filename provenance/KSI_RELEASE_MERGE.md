# Merge of the previous KSI release

- Source: `ISR_KSI_Release/` (prepared 2026-11-29), copied byte-for-byte to `benchmarks/ksi_electrostatics/ksi_release/`.
- Before the merge, `shasum -a 256 -c MANIFEST_SHA256.txt` in the original gave **551/551 OK** and no unlisted files.
- After the merge, the same manifest verifies inside the release (`tests/regression/test_integrity.py::test_previous_ksi_release_manifest_551`).
- The 16 evidence records indexed by `original_ksi_audit/EVIDENCE_INDEX_SHA256.csv` were verified against the original
  working tree (16/16 OK). The records needed for the collective study were copied to
  `benchmarks/ksi_electrostatics/collective_isr/` (hashes in `provenance/ARCHIVE_TO_RELEASE_MAP.csv`).
- The two KSI studies remain separate:
  - `collective_isr/`: 62-atom cluster (PDB 5KP4), density-fitted B3LYP/6-31G(d,p), bond-averaged field
    `F = [V(C) − V(O)]/L` of the complex-minus-isolated-probe potential (reference −30.582586 MV/cm);
  - `ksi_release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark/`: Wu–Boxer reconstruction, non-DF B3LYP/6-31G(d,p),
    MK ESP-charge projected environmental field at the C and O nuclei (reference about −64.7 MV/cm).
  The field definitions must not be combined.
- `ksi_release/incomplete/KSI_ISR_Minimum_Energy_Validation/` is the paused minimum-energy extension. It is incomplete,
  is not evidence, and is not counted in any validation total.
