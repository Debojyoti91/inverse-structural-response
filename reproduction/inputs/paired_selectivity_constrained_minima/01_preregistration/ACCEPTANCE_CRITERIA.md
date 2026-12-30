# Acceptance criteria (preregistered; frozen before production QM)

These are the thresholds of PREREGISTRATION.md, in table form. Where the two differ, PREREGISTRATION.md governs. The values coded in scripts/fc_common.py (P, H) must equal these; QC checks this.

## E. Endpoint (all six endpoints)
| id | criterion | threshold | consequence of failure |
|---|---|---|---|
| E1 | constraint residual, every constrained property | ≤ 1.0e-4 eV (also verified at the independent centre re-evaluation) | endpoint inadequate → molecule UNRESOLVED |
| E2 | exact-Jacobian KKT, TR-projected Lagrangian gradient | RMS ≤ 1.5e-5, max ≤ 3.0e-5 Eh/bohr | acceptance rests on E3; minimum class STATIONARY_ENDPOINT_ONLY |
| E3 | stationarity-gap estimate / ΔE (largest of R0-FD, BFGS and, where available, exact projected Hessian models) | preferred ≤ 0.5 %; accepted ≤ 1 % | > 1 % → UNRESOLVED |
| E4 | FD Jacobian stencil clean | all points | as E2 failure |
| E5 = S1 | archived validate_cs certification | no STATE failure; closure within 0.008 eV | UNRESOLVED (state) |
| S2 | displacement-aware continuity (endpoints with any flagged step; MMN paired always) | R1, C1, C2, C3 (PREREGISTRATION.md section 4) | DISCONTINUITY or TECHNICAL → UNRESOLVED |
| S3 | strict iterate overlap ≥ 0.95 at every recorded step | recorded | sensitivity only |
| E6 | connectivity preserved | required | UNRESOLVED |
| E7 | TR23 admissibility | recorded | label OUT_OF_ORIGINAL_ISR_DOMAIN only |
| E8 | scalar feasible-point bound E_s ≤ E_ISR-1 + δE | VA 1.70656e-4, MMN 1.64446e-4, BD 1.49087e-4 Eh | NOT_A_MINIMUM → UNRESOLVED |
| E9 | job R0 energy vs archived | ≤ 1e-7 Eh | halt |
| R | centre re-evaluation reproduces recorded endpoint energy | ≤ 1e-7 Eh | Hessian halts; endpoint flagged |
| B | VA paired branch check vs archived feasible point (ΔE 1.840692e-3 Eh) | new ΔE ≤ archived + δE | one alternative-start optimisation (VA_PAIRED_POS_ALT) |

## H. Projected Lagrangian Hessian
| item | value |
|---|---|
| FD step along orthonormal tangent directions | 0.010 Å |
| step-sensitivity steps (curvature along the two lowest eigenvectors, Lagrangian values) | 0.005, 0.010, 0.020 Å |
| gradient-block asymmetry | ≤ 0.02 (Frobenius, relative) |
| Jacobian tangency max_j abs(dC/ds_j)/‖∇C‖ | ≤ 1e-3 |
| Jacobian rank | = m (1 scalar, 2 paired) |
| uncertainty u | max(step spread, assembled vs direct, gradient vs value H_E, antisymmetric spectral bound, 2e-5 Eh/bohr²) |
| VERIFIED_CONSTRAINED_LOCAL_MINIMUM | gates pass and λ_min > 3u |
| CONSTRAINED_SADDLE_POINT | λ_min < −3u |
| NUMERICALLY_UNRESOLVED | a gate fails or abs(λ_min) ≤ 3u |
| STATIONARY_ENDPOINT_ONLY | Hessian deferred or endpoint not exact-KKT converged |
| automatic proceed | central projection of all six Hessians ≤ 4.0 h (MMN paired measured first) |

## P. Penalty (absolute relative error abs(Π_ISR − Π_QM)/Π_QM; the same thresholds as the previous campaign)
| error | category |
|---|---|
| ≤ 10 % | STRONG_QUANTITATIVE_AGREEMENT |
| > 10–20 % | SUPPORTED_WITH_QUALIFICATION |
| > 20–35 % | SEMIQUANTITATIVE_AGREEMENT |
| > 35 % | QUANTITATIVE_PREDICTION_UNSUPPORTED |

**Also reported:**
- the signed error (Π_ISR − Π_QM)/Π_QM, the log error abs(ln(Π_QM/Π_ISR)), and the same for Π_Cart;
- the order-of-magnitude statement abs(log10) ≤ 0.5.

**"Compliance weighting improves prediction"** requires abs(ln(Π_QM/Π_ISR)) < abs(ln(Π_QM/Π_Cart)) for every resolved molecule.

## M. Molecule resolution
| class | condition |
|---|---|
| RESOLVED_CERTIFIED | both endpoints pass E1, E2-or-E3 (≤ 1 %), S1, S2, E6, E8 (scalar), and both are VERIFIED_CONSTRAINED_LOCAL_MINIMUM |
| RESOLVED_STATIONARY | as RESOLVED_CERTIFIED, but at least one endpoint is STATIONARY_ENDPOINT_ONLY or NUMERICALLY_UNRESOLVED |
| UNRESOLVED | anything else, including a CONSTRAINED_SADDLE_POINT |

## V. Selectivity closure verdict (precedence D → E → A → B → C)
| verdict | condition |
|---|---|
| D. QUANTITATIVELY_UNSUPPORTED | any resolved molecule > 35 % |
| E. INSUFFICIENT_RESOLUTION | fewer than 2 resolved |
| A. QUANTITATIVELY_SUPPORTED | 3 RESOLVED_CERTIFIED, all ≤ 10 % |
| B. SUPPORTED_WITH_QUALIFICATIONS | 3 resolved, worst ≤ 20 % |
| C. PARTIALLY_SUPPORTED | ≥ 2 resolved, worst ≤ 35 % |

- This verdict is separate from the previous campaign's verdict C/E and from the mechanism verdict B. Neither of those is changed.

## MMN penalty statement (Objective A)
| statement | condition |
|---|---|
| defensible | S2 established and both MMN endpoints VERIFIED_CONSTRAINED_LOCAL_MINIMUM |
| qualified | S2 established, minimum character not verified for one or both |
| unresolved | S2 discontinuity or technical |
