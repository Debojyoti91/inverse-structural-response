# Molecular response: full-dimensional triazine ISR and closure cohorts

- `data/triazine124/system.npz`: Stage-23 derivatives of planar 1,2,4-triazine at B3LYP-D3(BJ)/aug-cc-pVDZ:
  Cartesian Hessian, normal modes `N` (integer masses), mode force constants `K`, Fukui and IP gradients
  (`J_fminus`, `J_ip`), reference geometry `r0` (Å).
- `data/stage23/challenges/triazine124_*`: frozen challenge definitions and independent endpoint records for the
  ±0.010 e Fukui targets and the coupled Fukui/IP request (`s23_result.json`; QM values, stability, root checks).
- `data/stage28/`: seeded three-domain cohort (48 challenges, **all retained**: 31 FULL, 3 PARTIAL, 2 REJECTED,
  12 SETUP_INVALID), selection record and figure tables.
- `data/audit/`: pre-submission denominator audits (31/48, 31/36, 18/18, 13/18; CCO 8/9 vs ISR 7/9; break-even
  scenarios), multi-property evidence, numerical corrections, core-claim audit.

Positive and negative Fukui targets, replicate molecules (1,2,3-triazine, 1,2,5-thiadiazole), scalar and selective
paired targets and computational-cost accounting are all covered here. Failed and partial outcomes are kept in
the denominators.
