# Comparative interpretation of the three demonstrations

Written 2026-10-26. Zero QM. Numbers are taken from `CASE1_RESULTS.md`, `CASE2_RESULTS.md`, `CASE3_RESULTS.md` and `POLE_RULE_VALIDATION.md`, with ledger status shown.

## 1. What the three cases establish together

| | Case 1 | Case 2 | Case 3 |
|---|---|---|---|
| Question | Does a Hessian-metric inverse prediction reach a prescribed electronic change under independent QM? | Why does the molecule respond as it does, and at what price? | Where does local inverse response stop being trustworthy, and can that be seen in advance? |
| Regime | linear: rms displacement 0.009 Å; QM/harmonic energy 0.9998 | same solution | strongly nonlinear: displacement inflated 2.2–2.6×; QM/harmonic energy 1.5–5.3 |
| Key result | closure 0.55 % / 1.57 % of target; energy ratio 0.9998 / 0.9995 (VERIFIED, raw files) | symmetry removes 6 of 21 modes exactly; 6 in-plane modes carry 90 % of κ; one ring angle carries 79.6 % (QM 78.9 %); single-angle price 1/r = 1.257× (QM 0.987 / 1.013 of prediction) (VERIFIED) | ISR-1 passes, ISR-2 fails at an antisymmetric torsion pole; the true minimum at −0.05 eV is a 60° methyl rotation at 42.5 % of the ISR-1 energy; frozen pole rule sensitivity 6/9, 4/4 for pole failures (VERIFIED) |
| Evidence class | pre-registered closure test on a purposive molecule; prospective replication in Stage 28 (seeded draw, 4/4 f⁻ scalar targets certified) | reconstruction of archived arrays plus Stage-25 QM clamps | prospective Stage-11 failure; Stage-12 diagnosis; out-of-sample application of the frozen Stage-13 rule to Stage 17 |

**Common thread.** All three cases are governed by the same objects: K, the property gradient J or b, and, where relevant, the property curvature W.
- Case 1 works because the requested change is small relative to the compliance κ, so second-order terms are negligible.
- Case 2 shows how κ is distributed over modes and which internal coordinate collects it.
- Case 3 shows the failure condition. When the linear multiplier λ_lin = Δ/κ exceeds 1/Λ of a tuning mode with large W/K but negligible first-order coupling (here the methyl torsion), the second-order surrogate can reach the target only next to a pole, and its solution leaves the domain where the expansion holds.

The same pre-QM quantities that make Cases 1–2 interpretable (κ, the generalised spectrum Λ, the margin) are the ones that flag Case 3. Section 4 sets out the limits of that flagging.

## 2. Mathematical status (no novelty claim)

- **ISR-1** is the exact minimiser of ½QᵀKQ subject to J·Q = Δ. Starting from a minimum, this is the first step of exact-Hessian SQP / Newton–Lagrange, the standard constrained Hessian-weighted minimum-norm solution.
- **ISR-2** is the exact KKT solution of the same problem with a second-order Taylor property model.
- **Retention and the actuator setting** are relaxed-compliance theory (Brandhorst & Grunenberg 2008), inverted.
- **The mode decomposition** is a standard PED.

**ISR is not claimed to be mathematically distinct from standard constrained Hessian-weighted minimisation.** The contribution demonstrated here is the certified, pre-registered use of these objects, together with honest accounting of where they fail.

## 3. Conventional comparisons

| Comparison | Result | Status |
|---|---|---|
| Conventional constrained optimiser (CCO; SQP with model Hessian + BFGS, seeded with the same R0 property gradients) vs ISR, 9 matched coupled challenges | **CCO certified 8/9, ISR 7/9.** CCO cheaper in 6/7 where both certified; ISR break-even 2.6–7.8 targets per molecule | SOURCE-REPORTED (`stage25/BASELINE_COMPARISON.csv`, `SCIENTIFIC_AUDIT.md` §5.6) |
| Triazine coupled target (same molecule as Cases 1–2) | both certified. Strain 0.297 (CCO) vs 0.304 kcal mol⁻¹ (ISR). Held-fixed IP drift 0.04 vs 6.8 meV. First-target cost 2.61 vs 3.02 alloc core-h | VERIFIED (record) |
| Computational superiority | **Not claimed.** The only matched total-cost evidence favours CCO for a single target. ISR's zero marginal QM per additional target pays off only after 2.6–7.8 targets | — |
| Hessian-weighted vs unweighted (metric-free) step, triazine f⁻ | unweighted step needs 1.417× the harmonic strain (K-metric cos² 0.706); never QM-tested | VERIFIED (model only) |
| ISR-1 vs nonlinear constrained QM, methylaminyl | ISR-1 QM energy +135 % (−0.05 eV) and +11 % (+0.05 eV) above the constrained minimum; the nonlinear optimiser found a conformational branch that ISR cannot represent | VERIFIED |
| ISR-2 vs nonlinear fallback, Stage 17 | ISR-2 certified 5/16 paths; nonlinear fallback certified 10, 1 unresolved electronic event | SOURCE-REPORTED |

## 4. Reliability of failure detection

The frozen Stage-13 rule was applied unchanged to Stage 17 (out of sample, predeclared):
- **TP 6, FN 3, FP 1, TN 5**; one path not classifiable (no root).
- Every pole-type failure was caught (4/4).
- The misses were two non-local/curvature failures just inside the thresholds and one electronic event.

Verdict: **partial detection.** The rule is a useful but incomplete screen. It must be combined with the structural-envelope and electronic-event gates, as the Stage-14 three-gate tree already does (0 escaped failures in Stages 13–17, SOURCE-REPORTED).

## 5. Energy bookkeeping across the cases

- **Positive harmonic or QM deformation energies of the neutral molecule above E(R0):**
  - Case 1: 0.302 kcal mol⁻¹;
  - Case 2: 0.240 / 0.380 / 0.557 kcal mol⁻¹, by route;
  - Case 3: 1.70–11.1 kcal mol⁻¹.
- **Signed reaction-energy differences** (Stage 27 Δδ(N2−N1) = −13.31 / +13.86 kJ mol⁻¹; the Stage-31 A/C/R terms) are a different quantity. They are not used or plotted here.
- **Stage-25 energy ratios, with denominators:**
  - QM / pre-QM prediction (0.3800 kcal mol⁻¹) = **0.987 / 1.013**;
  - QM / ½qᵀKq of the realised structure (certification ratio) = **0.995 / 1.004**.
  - Both are VERIFIED (§5 of `CASE2_RESULTS.md`).

## 6. What is excluded from this evidence

- **Stage-31 composition-layer predictions.** The angle increments are empirical additive estimates, and A_pred = s_B·Δc is a parent-calibrated first-order sensitivity. They are not full-ISR geometry predictions and do not appear in any case.
- **The 418 matched radicals.** These are not 418 full-ISR validations. Case-level ISR-2 validation covers tens of radicals (Stages 7–17); the Tier-1 atlas (103 radicals) has no ISR-2 closure.
- **Chemical selectivity.** f⁻ changes are not shown to control protonation selectivity: Stage 27 found the sign only.
