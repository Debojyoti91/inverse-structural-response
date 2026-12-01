# Stage 27, Amendment 1: protocol re-check after the first measured unit (cost only)

2026-10-20, about 20:15. This amendment was written after the first measured unit (2,3-lutidine) and before any triazine (Stage B/C) calculation existed. The user's correction 6 requires this re-check: "Recheck the full protocol after the first measured calculation and enforce the revised budget."

**Measured unit `sp_lut`: 1.106 allocated core-h** (4 threads).

| Component | Wall time (s) | Note |
|---|---|---|
| L_geo optimisation | 421 | 2 methyl conformers, 42 steps; the conformers differ by 0.0015 kJ/mol |
| Hessian | 207 | |
| L_E B3LYP SP + stability analysis | 346 | |
| L_M PBE0 SP | 21 | |

The aug-cc-pVDZ RKS stability analysis (internal + RKS→UKS) therefore costs about 16× the SCF itself. With the frozen protocol, the re-projected total is 28.6 core-h. Applying all four predeclared reductions (R1–R4) still leaves 10.3, above the 10.0 primary ceiling. Under the frozen rules, the per-unit stop (9.5) would end the primary partway through Stage B.

## Change (one item)

**Criteria §1 and §6.** The state-stability analysis (internal + RKS→UKS, same PySCF routine) is performed at **L_geo (B3LYP-D3(BJ)/def2-SVP) at the same optimised geometry**, instead of at L_E. At L_E the record still contains:
- SCF convergence;
- the HOMO–LUMO gap;
- the PBE0 SP.

A species fails the state check if the L_geo stability analysis fails, if the L_E SCF does not converge, or if its L_E HOMO–LUMO gap is below 1.0 eV.

**Why the scientific content is unchanged.**
- No reported energy, geometry, clamp, threshold, site definition or decision rule changes.
- The check still tests both internal and RKS→UKS instability of the same closed-shell state.
- The species are closed-shell azine/azinium systems. The one completed L_E stability check (lutidine) was stable at both levels.
- Already-completed species (lut, lutH) keep their L_E stability results. They are also given an L_geo stability record by the reporting script, at negligible cost, so all species share one standard.

## Cost model and reductions after the amendment

- The B3LYP SP rate is re-estimated from units run under this amendment. The lutidine value that includes the aug-cc-pVDZ stability step is excluded from that rate.
- Re-projection, zero QM, measured lutidine rates with the stability step at L_geo:

  | Reductions applied | Projected total (allocated core-h) |
  |---|---|
  | none | 20.5 |
  | R1 | 19.7 |
  | R1–R2 | 19.7 |
  | R1–R3 | 15.3 |
  | **R1–R4** | **7.7** |

- In the predeclared order, all four reductions are therefore still required. **Stage C (scaffold: M, P5, P5s, CF1, T6) and the methyl-cation affinities are not run in this stage.**
- The primary is Stage A (experimental calibration) plus Stage B (the ISR-prescribed ±2.56° constrained protonation cycle on the parent triazine, including the u_num replica). Projected total: **7.7 of 10.0 core-h**.
- This answers the central question on the ISR-prescribed deformation itself. Whether the real scaffold transmits the effect stays untested and is reported as such.

**Unchanged.** Backup trigger B-T3 (budget stop before Stage B is complete) and all other rules remain as frozen.

**Execution.** The driver process was stopped at 20:14 between units, while `lutH` was running under the original protocol. `lutH` completes as is. The driver is restarted with the amended code after `lutH` has written its result. The amended `s27.py` and `s27_gates.py` hashes are recorded in `freeze/AMENDMENT_1_SHA256.json`.
