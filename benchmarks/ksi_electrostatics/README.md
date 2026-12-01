# KSI electrostatics: two distinct studies

## 1. Collective ISR in a 62-atom active-site cluster (`collective_isr/`)
PDB 5KP4 chain B; Tyr16, Tyr32, Tyr57, Asp103 and a cyclohexenone probe; 13 fixed boundary atoms; 49 mobile atoms
(147 coordinates); density-fitted B3LYP/6-31G(d,p); field `F = [V(C) − V(O)]/L` of the complex-minus-isolated-probe
potential (reference −30.582586 MV/cm).

- `inputs/`: reference structure, boundaries, model/fragment mapping, analytic mobile Hessian (147×147), CPKS
  field gradient, residual reference gradient.
- `endpoints/`: predictions (χ for unrestricted, probe-fixed and bond-preserving variants), all **eight**
  independent DFT endpoint records, tables (field, energy, H-bond and covalent changes, overlaps), structures, and
  the three completed stability records.
- `diagnostics/`: Hessian diagnostics, directional Hessian-vector validations (ISR direction passes; eig0–2 soft
  directions fail), sum-rule analysis (fails), CPKS checks. `hb_analysis/`: hydrogen-bond compliance.
- Result: 6 of 8 endpoints met the field and energy criteria; both bond-preserving predictions did not. **None is
  certified as a constrained minimum.** The original overlap criterion failed at all eight; full stability passed at
  three. Field-gradient finite-difference verification is incomplete.

## 2. Wu–Boxer directional benchmark (`ksi_release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark/`)
Reconstruction of the Wu & Boxer (2016) model, MK ESP charges (30 matched grid orientations), rigid Tyr16 translation,
first-order and second-order frozen predictions (hash sidecars), independent endpoints at 0.10 and 0.20 Å, protocols
and all three amendments. Verdicts are kept as recorded: first order FAIL; second order strict NOT BENCHMARKABLE and
amended (post hoc) PASS WITH QUALIFICATIONS. This is a same-protocol DFT test plus a computational comparison with Wu &
Boxer (2016), not experimental Stark validation.

## Incomplete (not evidence)
`ksi_release/incomplete/KSI_ISR_Minimum_Energy_Validation/`: paused minimum-energy extension (checkpoint, protocol,
tested solver). Not counted anywhere. See `ksi_release/incomplete/README_INCOMPLETE.md`.

`ksi_release/` is the previous 551-file release, merged unchanged (`provenance/KSI_RELEASE_MERGE.md`).
