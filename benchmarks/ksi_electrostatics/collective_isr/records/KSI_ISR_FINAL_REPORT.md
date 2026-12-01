# KSI–ISR constrained-cluster pilot: final report

Workflow status: **RUNNING**. Generated 2026-11-27 14:08:39 CST.

The investigated system is a 62-atom, neutral singlet, boundary-constrained KSI cluster. Calculations retain DF-B3LYP/6-31G(d,p), integration grid level 4 and the approved frozen reference. The field observable is the complex-minus-isolated-probe bond-integrated average, F=(V_C−V_O)/L. This is not automatically comparable to a local experimental vibrational Stark field.

| stage | status | seconds |
|---|---|---|
| preflight | PASS | 1.08 |
| hesscheck | PASS | 0.08 |
| cpks | PASS | 115.36 |
| fdcheck | UNVERIFIED | — |
| fdcurv | UNVERIFIED | — |
| analysis | UNVERIFIED | — |
| targets | UNVERIFIED | — |
| controls | UNVERIFIED | — |
| report | UNVERIFIED | — |

## Reused evidence

The complex optimized geometry, electronic stability, all 186 independently verified corrected CPKS responses, full 186×186 Hessian and constrained 147×147 Hessian were reused. Their source files were not overwritten. The complex CPKS maximum relative residual is 4.398491483441736e-8. The recovered mobile Hessian minimum eigenvalue is 0.00014190085543773658 Eh/bohr² with zero negative modes. Passing symmetry and positive-definiteness gates does not replace grid-response finite-difference validation.

Analytical rigid-body sum-rule precision: translation **FAIL** (max 0.00022057703383901968 Eh/bohr²), rotation **FAIL** (max 0.01455885296838778 Eh/bohr). These failures remain recorded and require independent grid-response Hessian-vector validation before ISR analysis.

## Independently checked probe response

| metric | maximum | limit | status |
|---|---|---|---|
| vir_rel | 3.951824031721559e-09 | 1e-06 | PASS |
| occ_abs | 1.4042755366675111e-14 | 1e-10 | PASS |
| idempotency_rel | 1.7929996609318333e-13 | 1e-08 | PASS |
| electron_count_abs | 4.722828031433757e-14 | 1e-08 | PASS |

## Deliverables and provenance

Detailed numerical criteria/results: `KSI_ISR_NUMERICAL_VALIDATION.md`. Scientific interpretation: `KSI_ISR_SCIENTIFIC_INTERPRETATION.md`. Numerical tables: `tables/`. Predicted, mode-visualization and independently evaluated XYZ files: `structures/`. Vector PDFs and 400-dpi PNGs: `figures/`. Atomic point/response checkpoints: `checkpoints/` and `points/`. Runtime/convergence records: `logs/`, `state.json`, and each SCF point log. `input_sha256.json` protects all pre-existing files; `output_sha256.json` fingerprints these new deliverables.

The detached sequential supervisor and `status.py` operate without a live Codex session. Completed stages and point calculations are reused on restart; duplicate runners are prevented by advisory locks. Scientific validation failures stop the pipeline rather than triggering blind retries.

## Scope and limitations

The Tyr32–Tyr57 reference O···O distance is 2.63079 Å, approximately 0.22502 Å longer than the crystal-derived contact and 0.24476 Å longer than the H-only reference. This accepted departure remains a limitation. Boundary-fixed modes and fragment restrictions are tangent analyses of this reference, not validation of a different equilibrated boundary model. No full-enzyme or quantitative experimental-field agreement is claimed.
