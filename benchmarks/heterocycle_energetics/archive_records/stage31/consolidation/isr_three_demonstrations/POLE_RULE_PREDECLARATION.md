# Pole-rule predeclaration: frozen Stage-13 guard applied to Stage 17

Written 2026-10-26 ~15:38 CDT. This was written **before** any guard label, confusion table or recomputed guard metric for a Stage-17 path was produced by the Phase-2 analysis. After writing, the file is set read-only. Its SHA-256 is recorded in `REPRODUCIBILITY.md` and checked by `a3_pole_rule_stage17.py` before that script runs.

## Disclosure of prior knowledge

The analysis is not blind:
- In Phase 1 (2026-10-26) I read the Stage-17 `path_table.csv` columns `ISR2_closure_meV`, `ISR2_pole_margin` and `final_certification` for all 16 paths.
- From that, I noted that pole margin < 0.1 alone would flag 2 of the 4 paths that the Stage-17 report calls "pole".

The condition-number and displacement-ratio criteria have not been evaluated on Stage 17 by me. Because the rule below is copied unchanged from the Stage-13 freeze (2026-10-09), prior knowledge cannot alter it. It can only make this note's outcome definitions look chosen, so they are also copied from Stage 13 rather than chosen now.

## 1. The rule (verbatim from the frozen protocol)

Source: `stage13/STAGE13_PREDECLARED_PROTOCOL.md` §1. SHA-256 `e604cbceaf488b8c8606ca7bcdc2d88fbe536eea049d62841d3bdc312aae0f7b`. Frozen 2026-10-09, before Stage-13 calculations.

> For the selected quadratic root q2 with multiplier lambda, in the validated mass-weighted vibrational coordinates (K diagonal, W the 0.003 A tensor):
> - pole_margin = min_i |1 - lambda Lambda_i|, Lambda_i the eigenvalues of W v = Lambda K v;
> - condition_number = sigma_max / sigma_min of K - lambda W;
> - displacement ratio = ||q2|| / ||q1||, q1 the linear ISR-CDFT(1) solution.
>
> These are the Stage-12 definitions (`stage12_common.safety_metrics`), unchanged.
>
> **POLE_LOCALITY_UNSAFE if any of: pole_margin < 0.10; condition_number > 1000; ||q2||/||q1|| > 1.50. Otherwise SAFE.**
>
> If the production root rule finds no quadratic root, the path is labelled NO_QUADRATIC_ROOT. It has no quadratic endpoint to validate, is routed to the nonlinear fallback like an UNSAFE path, and is reported separately from the four-way outcome table.

Mathematical form, for path p with selected root (λ, q₂), linear solution q₁ = (Δ/κ)K⁻¹b, and Λ the spectrum of W v = Λ K v:
- m(p) = minᵢ |1 − λΛᵢ|
- c(p) = σ_max(K − λW) / σ_min(K − λW)
- d(p) = ‖q₂‖₂ / ‖q₁‖₂, Euclidean norms in mass-weighted normal-mode coordinates
- UNSAFE(p) ⇔ m(p) < 0.10 ∨ c(p) > 1000 ∨ d(p) > 1.50

The comparisons are strict, as written. The thresholds are exactly 0.10, 1000 and 1.50.

## 2. Inputs (Stage 17, unchanged)

- **Paths.** The 16 signed paths of `stage17/G5/path_table.csv` (SHA-256 `492646e4…bc8ce`).
- **Candidate.** For each path, the **full-space** ISR-2 candidate (`variant == "full"`) in `stage17/run/radicals/<radical>/candidates.json`. Reduced-space candidates are not used, because the frozen rule concerns the production full-space root.
- **Metric values for classification.** The fields `pole_metrics.pole_margin`, `pole_metrics.condition_number` and `pole_metrics.q_norm_ratio_q2_over_q1`. Stage 17 computed them with `scripts/stage12_common.safety_metrics` (SHA-256 `a66e6297…6f4d`), the function the frozen rule names.
- **Independent recomputation.** m, c and d are recomputed from the stored K and b (Stage-17 data source), W(0.003) (`W_omega_modes_0.003.npy`), and the stored `Q_modes` and `lambda`. The record values are used for the label.
  - Record and recomputed values should agree to 10⁻⁶ relative.
  - If they disagree **and** the label would change, the path is reported as INCONCLUSIVE with both labels.
- **No-root paths.** A path with `ISR2_route != "CANDIDATE"` is NO_QUADRATIC_ROOT and goes in a separate row. It is not in the 2×2 table.

## 3. Outcome definitions (verbatim from the Stage-13 frozen protocol §5–6)

Endpoint outcome of the raw full-space ISR-2 endpoint, from `stage17/run/radicals/<radical>/endpoints/full_<sign>005.json`:
- **PASS:** |`endpoint.closure_error_eV`| ≤ 0.002, `endpoint.geometry_valid` true, `endpoint.SCF_converged` true, and no electronic event on the path. No event means `gate1_summary.path_gate` passes, as recorded.
- **PARTIAL:** 0.002 < |closure| ≤ 0.010 eV (the other conditions as for PASS).
- **FAIL:** otherwise.

Four-way table (Stage-13 §6), mapped to detection terms:

| Guard \ Outcome | PARTIAL or FAIL (failure) | PASS |
|---|---|---|
| UNSAFE | true unsafe = **TP** | conservative flag = **FP** |
| SAFE | false safe = **FN** | true safe = **TN** |

- A false safe whose path has an electronic event is additionally labelled EVENT_LAYER_COVERED. These are reported, and they stay counted as FN for the pole rule.
- Sensitivity = TP / (TP + FN). Specificity = TN / (TN + FP). Both are reported with counts, never as rates alone. With n ≤ 15 they are descriptive.

## 4. Secondary readings (reported, never primary)

- **(S1)** Outcome = Stage-17 final certification of the full ISR-2 endpoint (`certification.certified`). This includes the later Stage-14 structural envelope (Gate 2), which the Stage-13 outcome did not contain.
- **(S2)** The four paths that the Stage-17 completion report attributes to a pole: cyanomethyl +0.05, ethyl +0.05, methyloxidanyl +0.05, cyano(methyl)aminyl +0.05. Report which criteria fire for each.
- **(S3)** `poles_between_zero_and_lambda` is tabulated **descriptively**. It is not part of the frozen rule. No threshold is proposed from it, and the rule is not modified.

## 5. Commitments

- No threshold, definition or criterion is changed, added or tuned with Stage-17 data.
- The result is reported whatever it is: reliable, partial or not at all.
- If the rule detects some but not all failures, this is stated explicitly.
- This file is not edited after `a3_pole_rule_stage17.py` runs. Any later note goes in a new file.
