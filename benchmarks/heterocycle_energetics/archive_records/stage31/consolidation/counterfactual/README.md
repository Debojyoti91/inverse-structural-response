# Counterfactual and independent-method validation audit (addition to the Stage-31 consolidation)

2026-10-23. **Zero QM. No frozen file, threshold or result changed.** Files were added only in this folder.

| Deliverable | File |
|---|---|
| Part A: counterfactual evidence matrix (every completed CCO / nonlinear benchmark, linear-vs-quadratic test, independent closure, same-composition counterfactual, independent-method check, selection replay) | `COUNTERFACTUAL_EVIDENCE_MATRIX.md` |
| Part B: matched-method analysis (equivalences E1–E7; computations M1–M4 on saved data) | `MATCHED_METHOD_ANALYSIS.md`, `matched_method_analysis.py`, `MATCHED_METHOD_RESULTS.json` |
| Part C: T02 alternative-conformer decomposition, execution proposal (DRAFT, not frozen or approved) | `T02_ENSEMBLE_PROTOCOL.md`, `T02_ENSEMBLE_SPEC_DRAFT.json` |
| Part D: evidence assessment, decisive experiments, final conclusions | `NATURE_EVIDENCE_ASSESSMENT.md` |

**Key results**
- **Equivalence.** Under the same inputs, the Stage-31 A_pred is identical to conventional first-order local sensitivity. Within the triazine family its ranking is identical to the angle heuristic (verified order). ISR-1 is the first exact-Hessian SQP step.
- **M1** (certified replay): ISR reaches two certified E1 at 52.6 core-h, against GEOM 68.8, SENS 72.2, CHEM 48.1 and library order 38.2. No advantage over chemistry-only.
- **M2:** the second-order parent ladder correction worsens all five determinate A predictions. The 2–5 % residual is composition dependence, not parent curvature.
- **M3:** in the pyrimidine (the one family where ISR and the heuristic disagree), the heuristic angle ranks N at least as well as the ISR coordinate (Spearman 0.90 vs 0.80, n = 5).
- **M4:** the Hessian metric gives 1.10–2.24× (median 1.27×) lower harmonic strain than a metric-free gradient step. This is model level; ISR-1 strain matches converged CCO in QM within 2–3 %.
- **Minimal decisive QM experiment:** D1, an actuator-selection test on the two parents with competing pre-registered hypotheses, about 5 core-h. T02-ENS (about 14.5 core-h) is a robustness experiment only.
