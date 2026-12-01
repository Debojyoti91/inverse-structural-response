# KSI–ISR exploratory target verification

Stage status: **PRIMARY_COMPLETE** — 8/8 evaluations complete. Generated 2026-11-27 21:56 CST.

**Scope.** Independent DFT (DF-B3LYP/6-31G(d,p), grid 4, same reference, field definition, frozen boundary and SCF convergence thresholds) single points at ISR-predicted structures from the unmodified analytical Hessian and analytical field gradient. Structures are not optimized, rescaled or fitted. A CONSISTENT row is a successful forward prediction (original field, energy and network gates plus inexpensive electronic-state consistency); it is **not** a certified minimum-energy solution.

**Electronic state.** Full orbital stability analysis was separated from this primary stage and is **DEFERRED/UNVERIFIED** unless a row states otherwise; it is run only for targets whose inexpensive checks (SCF convergence, closed-shell integer occupations, electron count/density trace, aufbau ordering, gap ≥ 0.5 eV, occupied-subspace overlap ≥ 0.8 for complex and probe) fail. The original electronic-state gate therefore remains UNVERIFIED, not PASS.

**Original validation (unchanged).** reduced_fdcurv: **FAIL**; failed directions: eig0, eig1, eig2.
- eig0: curvature error 5.6929%, HVP error 58.1227%, step convergence PASS, overall **FAIL**
- eig1: curvature error 6.0960%, HVP error 18.2224%, step convergence PASS, overall **FAIL**
- eig2: curvature error 2.3954%, HVP error 17.9972%, step convergence PASS, overall **FAIL**
- isr: curvature error 0.3852%, HVP error 0.1344%, step convergence PASS, overall **PASS**

## Targets (energies kcal/mol relative to reference; ΔF in MV/cm)

| structure | ΔF pred | ΔF actual | ΔF err | E pred | E actual | E err (rel) | max/rms disp Å | Δr(C=O) Å | max |Δr| cov Å | max |Δ(H···A)| Å | network | electronic | forward test |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| tv_unrestricted_-5 | -5.00 | -4.817 | 0.183 (-3.7%) | 0.5923 | 0.5962 | +0.0039 (+0.7%) | 0.0894/0.0353 | -0.01589 | 0.01589 | 0.0071 | intact | consistency FAIL (gap 2.53 eV, overlap 0.778); stability PASS | INCONSISTENT: electronic_consistency_inexpensive |
| tv_unrestricted_+5 | 5.00 | 5.116 | 0.116 (+2.3%) | 0.5925 | 0.6082 | +0.0157 (+2.7%) | 0.0894/0.0353 | +0.01756 | 0.01756 | 0.0089 | intact | consistency FAIL (gap 2.43 eV, overlap 0.778); stability PASS | INCONSISTENT: electronic_consistency_inexpensive |
| tv_unrestricted_-10 | -10.00 | -9.150 | 0.850 (-8.5%) | 2.3695 | 2.4504 | +0.0809 (+3.4%) | 0.1788/0.0705 | -0.03005 | 0.03115 | 0.0122 | intact | consistency FAIL (gap 2.58 eV, overlap 0.433); stability PASS | INCONSISTENT: electronic_consistency_inexpensive |
| tv_unrestricted_+10 | 10.00 | 10.335 | 0.335 (+3.3%) | 2.3699 | 2.5454 | +0.1755 (+7.4%) | 0.1788/0.0705 | +0.03672 | 0.03672 | 0.0197 | intact | consistency FAIL (gap 2.39 eV, overlap 0.432); stability DEFERRED_UNVERIFIED | INCONSISTENT: electronic_consistency_inexpensive |
| tv_probe_frozen_-5 | -5.00 | -4.784 | 0.216 (-4.3%) | 1.1256 | 1.1611 | +0.0355 (+3.2%) | 0.1431/0.0520 | +0.00000 | 0.03000 | 0.0327 | intact | consistency FAIL (gap 2.37 eV, overlap 0.568); stability DEFERRED_UNVERIFIED | INCONSISTENT: electronic_consistency_inexpensive |
| tv_probe_frozen_+5 | 5.00 | 5.069 | 0.069 (+1.4%) | 1.1239 | 1.1139 | -0.0100 (-0.9%) | 0.1431/0.0520 | +0.00000 | 0.02954 | 0.0411 | intact | consistency FAIL (gap 2.60 eV, overlap 0.569); stability DEFERRED_UNVERIFIED | INCONSISTENT: electronic_consistency_inexpensive |
| tv_bond_preserving_-5 | -5.00 | -3.237 | 1.763 (-35.3%) | 1.5904 | 2.2783 | +0.6879 (+43.3%) | 0.2511/0.0967 | +0.00610 | 0.02059 | 0.0510 | intact | consistency FAIL (gap 2.48 eV, overlap 0.228); stability DEFERRED_UNVERIFIED | INCONSISTENT: field_attainment,harmonic_energy,electronic_consistency_inexpensive |
| tv_bond_preserving_+5 | 5.00 | 6.369 | 1.369 (+27.4%) | 1.5915 | 2.1697 | +0.5782 (+36.3%) | 0.2511/0.0967 | +0.00610 | 0.03067 | 0.0178 | intact | consistency FAIL (gap 2.48 eV, overlap 0.227); stability DEFERRED_UNVERIFIED | INCONSISTENT: field_attainment,harmonic_energy,electronic_consistency_inexpensive |

Certification of every structure above: NOT CERTIFIED: provisional ISR prediction from the analytical Hessian (eig0-2 HVP validation FAIL); geometry not optimized; forward test only.

## Projected numerical Hessian, span(ISR, eig0–2) — UNVERIFIED

Symmetry (Richardson): relative antisymmetry 1.445e-06, max |A| 1.153e-08; positive definite: **True** (eigenvalues 0.00015, 0.00063, 0.00095, 0.01320).
χ analytical 13240.28; subspace numerical Hessian with analytical g 13196.08 (-0.334%), with numerical directional field derivatives 13188.09 (-0.394%). Displacement change 13.477% (angle 6.820°). ±5/±10 MV/cm harmonic cost: analytical 0.5924/2.3697, projected numerical 0.5944/2.3776 kcal/mol.
ISR-direction-only numerical compliance 13181.13811 vs analytical 13240.27782 (-0.447%).

| soft mode | λ analytic | Rayleigh numerical | Δλ/λ | HVP err | err in subspace | χ share | Δχ if replaced |
|---|---|---|---|---|---|---|---|
| eig0 | 0.000142 | 0.000150 | +5.51% | 58.12% | 26.2% | 0.426% | -0.0223% |
| eig1 | 0.000594 | 0.000630 | +6.07% | 18.22% | 38.7% | 0.424% | -0.0242% |
| eig2 | 0.000924 | 0.000946 | +2.39% | 18.00% | 19.4% | 0.296% | -0.0069% |

Symmetric secant correction (UNVERIFIED: symmetric secant fit to the same 16 gradients; not tested on independent directions): min eigenvalue 1.490e-04, PD True; χ change unrestricted: -0.329%; χ change probe_frozen: -0.162%; χ change bond_preserving: -1.027%.

## Limitations

- eig0, eig1, eig2 Hessian-vector validation FAILED under the original thresholds; the analytical Hessian is not certified and no threshold was relaxed.
- Full orbital stability (internal/external Davidson) was not performed in the primary stage: DEFERRED/UNVERIFIED; the original electronic-state gate is UNVERIFIED.
- Predicted structures are linear-response (ISR) displacements, not optimized geometries; energies are single points relative to the reference and include the reference-gradient linear term.
- Projected/secant Hessian models are fit to the same 16 gradients and are UNVERIFIED; they were not used to generate any structure.
- Full numerical Hessian, full numerical field gradient, extended controls, ±20 MV/cm, alternative functionals and figures were not run.

Tables: `tables/tv_*.csv`; JSON: `results/target_verification.json`, `results/projected_analysis.json`; structures: `structures/tv_*.xyz`; checkpoints: `checkpoints/`.
