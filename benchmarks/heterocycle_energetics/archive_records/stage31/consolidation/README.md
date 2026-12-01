# Stage 31 — final scientific consolidation and reusable-workflow audit

2026-10-23. **No QM was run.** No frozen file, threshold, verdict or result was changed. Files were added only under `stage31/consolidation/`.

| Deliverable | File |
|---|---|
| Scientific audit (Part A): evidence chain, provenance and independence verification, criteria classification, claims ledger, errata, uncertainty | `SCIENTIFIC_AUDIT.md` |
| Software-readiness assessment (Part B): component ratings, hard-coded assumptions, configuration, documentation/portability gaps, measured PySCF costs, safe optimisations | `SOFTWARE_READINESS.md` |
| Reproducible workflow package (existing implementations only) | `workflow/` (README, family JSON layer + self-test, templates, environment lock files, hashed evidence index) |
| Literature / baseline comparison matrix | `LITERATURE_BASELINE_MATRIX.md` |
| Figure, table and SI plan | `FIGURE_PLAN.md` |
| Manuscript outline (Part C) | `MANUSCRIPT_OUTLINE.md` |

**Headline findings**
1. **Provenance verified.** The constants behind every Stage-31 prediction (actuator, Δc*, s_B, τ) are parent-only results from 2026-10-20. The predictions were frozen at 10:34 on 2026-10-22, before the first Stage-31 QM at 11:46. The scientific files still match the original freeze hashes; the six changed files are operational and were re-frozen.
2. **What the prospective test validates.** It is a **slope-transfer law** (s_B → counterfactual A, 3/3 prospective, 5/5 overall, 2–5 % same-sign bias) and **two certified geometry-mediated designs** (T01; T02 for the kept conformer pair) in one family. The geometry predictions are additive development increments, not ISR. f⁻ gave the sign of the basicity effect, not its magnitude.
3. **The deciding magnitudes are conventions:** τ, ρ ≥ 0.5, γ ≥ 0.5, and the 25 % and 8 % bands. T02's verdict sits within 0.08° and 0.9 kJ/mol of them; T01's does not.
4. **Not supported:** minimum-energy design, cost or robustness superiority over a (seeded) conventional optimiser, acquisition-yield advantage, cross-family generalisation (pyrimidine gave none), experimental relevance.
5. **Software.** The pipeline is ready for another six-membered azine family with a protonation target, using configuration only (shown once, on pyrimidine). It is not ready for other property classes, ring sizes or open shells without new adapters; those adapters need no change to the ISR mathematics.
6. **Cost.** A certified E1 costs 17–21 core-h. Time goes to optimisation (57 %), L_geo stability (24 %; 0 instabilities in 242 checks), Hessians (8 %) and single points (10 %).

**Addition (same day): counterfactual and independent-method validation audit** → `counterfactual/README.md`. Main points:
- the Stage-31 A_pred equals conventional local sensitivity, and ISR-1 equals the first exact-Hessian SQP step;
- no acquisition advantage over chemistry-only selection;
- the minimal decisive QM experiment is D1, an actuator-selection test of about 5 core-h;
- T02-ENS protocol drafted (about 14.5 core-h, not frozen).

**D1 prepared and frozen (not run)** → `d1/README.md`:
- 50 units; central 6.8 and conservative upper bound 17.3 core-h; awaiting budget approval;
- the ISR and conventional compliance predictions are algebraically identical (verified);
- mechanism discrimination is possible only through two triazine coordinates (stated before data).
