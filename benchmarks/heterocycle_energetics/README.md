# Heterocycle energetics and L21 provenance (mandatory record)

- `archive_records/stage25|27|30|31/`: **verbatim** text records (≤ 200 kB each) of Stages 25, 27, 30 and 31:
  protocols, amendments, freeze manifests, results, unit `result.json` files, retained geometries and code.
  Raw `.out`/`.log`/`.npz` outputs are archive-only.
  Key files: `stage30/p2/run/P2_RESULTS.json`, `stage30/p4/run/P4_RESULTS.json`,
  `stage31/library/group1/PREDICTIONS.json` (**frozen, byte-identical**), `stage31/STAGE31_PROTOCOL.md`,
  `stage31/consolidation/SCIENTIFIC_AUDIT.md`, `stage30/*/freeze/*.json`, `stage31/freeze/*.json`.
- `compound_identity/`: identity master, SDF, nomenclature and the RDKit depiction script.
- `audit/`: pre-submission verification: geometry provenance and linkage checks, raw selectivity
  reconstruction, experimental thermochemistry, verified reference geometries (original atom order).
- `l21_dependency_audit.py` → `l21_audit/L21_DEPENDENCY_AUDIT.json`: see `docs/L21_PROVENANCE.md`.
- T02 label correction: `provenance/T02_SOURCE_LABEL_ERRATUM.md` (the frozen file is not edited).

Archive IDs ↔ manuscript numbers: `provenance/COMPOUND_NUMBER_KEY.csv` (matched by canonical SMILES).
