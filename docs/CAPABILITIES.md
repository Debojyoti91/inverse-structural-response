# Capabilities (v2.0.0)

Only functionality backed by an existing implementation *and* archived evidence is included. "Evidence"
names the Level-2 module that exercises the function on released inputs.

| # | Capability | Functions | Evidence (Level 2) |
|---|---|---|---|
| 1 | First-order ISR | `first_order_response`, `compliance`, `unit_response` | m02, m07, m08 |
| 2 | Compliance and minimum strain | `minimum_energy`, `deformation_energy`, `energy_with_reference_gradient` | m02, m03 |
| 3 | Collective displacements | `FirstOrderSolution.displacement`, `diagnostics.max_atomic_displacement` | m02, m07 |
| 4 | Mode decomposition | `modes.normal_modes`, `mode_compliance_shares`, `selectivity.cross_term_mode_contributions` | m02, m04, m09 |
| 5 | Symmetry / rigid-body projection | `symmetry_parity`, `symmetry_restricted_response`, `modes.vibrational_projector`, `matrix_free.rigid_body_projector` | m02, m08, m10 |
| 6 | Restraints and retention | `constrained_response`, `coordinate_retention`, `rank_coordinates_by_retention` | m02, m03 |
| 7 | Multi-property targeting | `multi_property_response`, `compliance_matrix` | m01, m04 |
| 8 | Compatibility / selectivity penalties | `selectivity.energy_metric_cosine`, `selectivity_penalty`, `retained_susceptibility_fraction`, `residual_gradient` | m04, m05 |
| 9 | Second-order ISR | `second_order_analysis`, `generalized_spectrum`, `enumerate_real_roots` | m06 |
| 10 | Poles and stationary classification | `response_poles`, `constrained_hessian_inertia`, `selectivity.classify_constrained_stationary_point`, `projected_lagrangian_hessian`, `curvature_resolution` | m04, m06 |
| 11 | Matrix-free ISR and HVP | `matrix_free.finite_difference_hvp`, `conjugate_gradient`, `normalize_to_target`, `secant_closure` | m10 (prototype replay); QM runs are Level 3 |
| 12 | Gradient-transfer diagnostics | `transfer.transfer_terms`, `recovered_fraction`, `slope_fraction` | m07 |
| 13 | Conditioning / validity diagnostics | `hessian_conditioning`, `linalg.SPDSolver` (Cholesky gate), `pole_locality_rule` | m06, unit tests |
| 14 | QM/MM and field interfaces | `observables.bond_axis_field`, `vertical_ionization_energy`, user-supplied Hessian/gradient blocks | m07 (from archived potentials and gradients) |
| 15 | Uncertainty / trust-region handling | `selectivity.curvature_resolution`, `spectral_asymmetry_bound`, `stationarity_gap_estimate`, `diagnostics.pole_locality_rule`, `secant_closure` | m04, m06 |

## Not implemented

- Any electronic-structure, QM/MM or MM calculation (PySCF, CPKS, finite-difference electronic
  derivatives, constrained optimisation): Level 3 only, archived drivers are provenance.
- Anharmonic or multi-basin statistics; ensemble/MD analysis; machine-learned potentials.
- A general trust-region optimiser: "trust region" here means the archived validity checks (curvature
  resolution, pole proximity, closure loop), not an optimisation algorithm.
- Prediction of instabilities of constrained endpoints from the reference geometry: second-order ISR did
  not predict the MMN constrained saddle.

The v1.0.0 capability table (Nature-format manuscript) is in the git history (commit f47bdb6, `docs/CAPABILITIES.md`).
