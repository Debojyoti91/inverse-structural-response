# Implemented capabilities versus features exercised in the manuscript

The package implements the relations used in the manuscript and no speculative extensions.
"Exercised" means the archived manuscript studies used the capability with independent QM endpoint
evaluation or archived data, *and* this release reproduces those numbers with the package.

| Capability | Module / function | Exercised in manuscript studies | Reproduced here from archived inputs |
|---|---|---|---|
| First-order scalar inverse response, compliance, harmonic energy | `isr.first_order_response`, `compliance`, `minimum_energy` | yes: triazine Fukui (Figs 2–3), radicals, cohorts, KSI | yes (triazine, methylaminyl, KSI) |
| Mass-weighted coordinates, TR projection, normal modes | `isr.modes` | yes (all molecular studies) | yes (triazine modes rebuilt from Cartesian Hessian, ΔK/K < 1e-10) |
| Normal-mode decomposition of compliance | `isr.mode_compliance_shares` | yes (Fig. 3a, Table S4) | yes |
| Symmetry parity and symmetry-restricted response | `isr.symmetry_parity`, `symmetry_restricted_response` | yes (six forbidden modes of triazine) | yes |
| Linear structural constraints (fixed atoms, linearised bonds) | `isr.constrained_response` | yes (KSI probe-fixed and bond-preserving) | yes (χ to 1e-11) |
| Relaxed single-coordinate clamp, retention r | `isr.coordinate_retention` | yes (triazine angle clamp; Stage-32 clamp ranking) | yes (triazine). Stage-32 outcomes are re-scored by the archived frozen evaluator, not re-predicted |
| Multiple simultaneous targets; selective paired control (Eqs. 14–16) | `isr.multi_property_response`, `selective_cost_factor` | paired endpoints with one property held at reference (S17) | analytical tests only; the cohort's per-challenge gradient arrays are not in the release (archive map) |
| Rank-deficient property gradients | `multi_property_response` | no (theoretical statement only) | analytical tests |
| Second-order response, generalized curvature spectrum, poles | `isr.second_order` | yes (methylaminyl; radical cohorts) | yes (methylaminyl: all 12 roots, poles, Morse indices) |
| Stationary-root enumeration and constrained-Hessian classification | `second_order_analysis` | yes (Table S8) | yes |
| Second-order Rayleigh–Ritz bound (Eq. 11) | `quadratic_term_bound` | as a theoretical bound (S1, S12) | analytical tests |
| Pole/locality and conditioning diagnostics | `isr.pole_locality_rule`, `confusion_counts`, `hessian_conditioning` | yes (Fig. 4f, Table S9) | yes (6/3/1/5 re-derived) |
| Classical harmonic fluctuation identities | `isr.fluctuation` | **analytical statement only**; no ensemble or MD variance was computed | analytical and Monte Carlo tests of the model Gaussian |
| Directional first/second-order expansion | `isr.directional` | yes (KSI Wu–Boxer benchmark) | yes (k, k₂, errors from 30 orientation-resolved fields) |
| Archived acceptance criteria | `isr.criteria` | yes | archived classifications re-derived |
| QM evaluation, finite-difference derivatives, CPKS, constrained QM optimisation | — (archived stage code only) | yes | **not included as package functionality**. Archived scripts are kept as provenance; no QM is run (Level 3) |

Not implemented: null-space solutions at exactly singular multipliers, anharmonic or multi-basin
statistics, QM/MM, MACE-POLAR or other machine-learned potentials (a proposed future extension,
not completed work), and enzyme design.
