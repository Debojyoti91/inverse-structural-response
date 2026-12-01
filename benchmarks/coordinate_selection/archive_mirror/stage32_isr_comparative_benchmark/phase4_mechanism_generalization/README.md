# Stage 32 Phase IV — mechanistic explanation and independent generalization design

**Analysis and experimental design only.** No SCF, DFT, Hessian, gradient, optimization or other QM was run. No Stage 0–32 record, frozen file or manuscript was modified (re-verified by hash in `SOURCE_MANIFEST_SHA256.json`). Nothing proposed here is authorized. **Phase IV stops here.**

## Executive summary

- **Why the selectors differed in acrolein (VERIFIED).**
  - Both actuators delivered their predicted displacements and the requested linear IP change.
  - The gradient-selected C2–C3 stretch carries a sign-symmetric second-order electronic IP term of **−4.45 meV**; the ISR-selected C1···C3 clamp carries **−0.53 meV**. Four independent estimators agree within 0.1 meV.
  - The reported "+0.3 meV" for C1···C3 was the raw even part, which mixes a +0.85 meV structural term with −0.53 meV of curvature.
  - There is no state change or n/π crossing. The acrolein hole is an in-plane oxygen-lone-pair σ orbital throughout.
- **What drives it.**
  - The second-order term factorizes exactly as |b| = |ρ|·E (curvature per strain × strain).
  - The gradient actuator has only 1.25× more strain but 6.8× larger |ρ|: strain explains about 11% of the contrast, direction-specific curvature about 89%.
  - First-order ISR contains no IP curvature and predicted none. The success is **largely incidental** with respect to the information ISR uses.
- **Theory.** The only rigorous link is the Rayleigh bound |b| ≤ Λ_max·E: compliance selection minimizes the worst-case second-order error. The bound is loose (it allows 3.7 meV for the successful actuator) and varies ≤2× among competitive candidates, while ρ varies up to 88×.
- **Nonbonded dependence (VERIFIED).**
  - C1···C3 is a collective coordinate: 68% C–C–C bending, 32% stretching.
  - Its bonded analogue (∠C1C2C3) is ranked below C2–C3 by ISR.
  - In every bonded-only universe tested, both selectors choose C2–C3, and the advantage disappears.
  - No experimental realizability is supported.
- **Vinylacetylene.** All candidates are effectively linear (|b| ≤0.21 meV for both frozen choices), so selection cannot affect attainment. ISR again has the smallest |ρ|.
- **Retrospective generalization test (EXPLORATORY, zero QM).**
  - Data: 16 archived radicals with full finite-difference ω-Hessians (W). The test checks whether high-retention actuators have lower curvature per strain (H-F).
  - Selector disagreement occurred in only 2/16 radicals (all-atom bonded universe), and ISR had the smaller second-order term in 1 of the 2.
  - Within radicals, Spearman(|ρ|, retention) has median +0.15 and is negative in only 5/14 radicals, unlike Stage 32 (−0.8 in both molecules). **The Stage-32 pattern does not replicate** (model-level evidence, different property).
- **Best testable hypothesis.** H-F, retention predicts curvature per strain. It is falsifiable, but existing evidence leans against it.
- **Design.**
  - Cohort: 12 unexposed molecules, 4 chemical strata, seeded metadata-only draw.
  - Bonded universe primary.
  - Baselines: A, B, B-HF, C, D (≡A), F (curvature-aware), with E optional.
  - Tier 1 (derivatives only): 18 central / 53 conservative core-h. Tier 1 + 2 (with clamp validations): 46–55 central / 138 conservative core-h.
- **Decision: NO-GO for new QM now; publish.** At most, authorize Tier 1 if the authors want H-F closed.

## Files

| # | File | Content |
|---|---|---|
| 1 | `README.md` | this index |
| 2 | `STAGE32_MECHANISM_RECONSTRUCTION.md` | inputs, both molecules, modes, internal coordinates, orbital/state evidence, answer to Q1 |
| 3 | `ACROLEIN_RESPONSE_DATA.csv` | 8 units × 67 verified quantities (prediction reproduction, realized response, residuals, curvature estimators, ρ, state) |
| 4 | `VINYLACETYLENE_RESPONSE_DATA.csv` | same for vinylacetylene |
| 5 | `NONLINEAR_RESPONSE_ANALYSIS.md` | validity of ± constructions, four curvature estimators, ρ decomposition, Rayleigh bound |
| 6 | `COORDINATE_PHYSICALITY_AUDIT.md` | definition and realization of C1···C3, bonded analogues, universe dependence |
| 7 | `PHYSICAL_HYPOTHESIS_MATRIX.md` | H-A … H-F with theory, data, predictors, falsification, selection |
| 8 | `PRIOR_ART_AND_NOVELTY.md` | literature (archived plus 4 web checks), A–F classification |
| 9 | `RETROSPECTIVE_GENERALIZATION_INVENTORY.csv` | 35 archived systems/sources, including failures and ties |
| 10 | `INDEPENDENT_COHORT_DESIGN.md` | frame, gates, seeded proposed draw |
| 11 | `ACTUATOR_UNIVERSE_PROTOCOL.md` | universe A (bonded, primary) and B (plus nonbonded, sensitivity) |
| 12 | `COMPARATIVE_BASELINE_PROTOCOL.md` | methods A–F, information classes, fairness rules |
| 13 | `PROSPECTIVE_HYPOTHESIS_TEST.md` | two-tier design, endpoints, τ = 10% rationale, verdict logic |
| 14 | `STATISTICAL_DESIGN.md` | units, sign-test power, interpretation limits |
| 15 | `COMPUTATIONAL_BUDGET.md` | anchors, scaling, cohort totals |
| 16 | `NATURE_SIGNIFICANCE_ASSESSMENT.md` | effect on the manuscript |
| 17 | `GO_NO_GO_PHASE4.md` | recommendation and answers to the 15 questions |
| 18 | `SOURCE_MANIFEST_SHA256.json` | hashes of sources and outputs; integrity re-checks |

Data: `data/` (mode composition, internal coordinates, orbital character, model-only candidates, reconstruction checks, W-survey candidates/selections/summary, budget, power, proposed draw). Scripts: `scripts/` (`reconstruct_stage32.py`, `retrospective_w_survey.py`, `build_inventory_budget.py`, `make_figures.py`, `write_manifest.py`). Run each from the project root with `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B`.

## Figures (exploratory; each with source CSV in `figures/`)

- **P4-1 Curvature vs strain.** |second-order IP term| against harmonic strain at the realized geometry, with iso-|ρ| lines, for all 8 actuator families per molecule. The C1···C3 vs C2–C3 contrast lies mostly across the iso-ρ lines, not along them.
- **P4-2 Estimator agreement.** Four independent curvature estimators per actuator family; the shaded band is ±2 meV.
- **P4-3 Mode composition.** Share of predicted strain energy per normal mode for the ISR and gradient actuators in each molecule.
- **P4-4 Retrospective radical survey (model level, ω, not IP).**
  - (a) Among competitive actuators, the strain range (≤2×) is much smaller than the |ρ| range; filled markers mean the lowest-strain actuator also had the smallest predicted second-order term.
  - (b) Within-radical Spearman(|ρ|, retention), with the Stage-32 value (−0.8) marked.

These plots illustrate measured or archived quantities only. No mechanism is drawn as established.
