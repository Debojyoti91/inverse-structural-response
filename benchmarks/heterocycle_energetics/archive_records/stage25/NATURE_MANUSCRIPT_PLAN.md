# ISR-CDFT — manuscript architecture (evidence status marked per panel)

Status legend:
- **[HAVE]**: QM-certified or computed result exists (file given).
- **[PRED]**: model prediction only.
- **[MISSING]**: not obtained; needed before the claim can be made.

No experimental result exists for any panel. Nothing here may be cited as experimental confirmation.

## Central claim (defensible on current evidence)

> For a fixed molecule, the energy Hessian turns a prescribed change of electronic reactivity or frontier descriptors into a minimum-strain nuclear displacement. The same quantities predict, before any endpoint calculation, its energetic price, cross-talk, coupling penalty and failure mode. Across open-shell, closed-shell and atom-condensed descriptors, independent QM certification confirms these predictions. The displacement can also be expressed as one chemically interpretable clamped coordinate whose setting, energy and holding force are predicted to within a few per cent.

The following must **not** be claimed: experimental realisability or synthesis; general superiority over conventional constrained optimisation; novelty of the pseudoinverse, Taylor or SQP mathematics, or of inverse design as such; reactivity or selectivity changes beyond descriptor changes.

Working title (methods-level): *Inverse structural response: predicting the minimum strain that buys a prescribed electronic property change*.

## Figure 1 — Framework, feasibility and minimum-strain inverse mapping

- a. Schematic: property gradient J, Hessian metric K, ISR-1 Q = K⁻¹Jᵀ(JK⁻¹Jᵀ)⁻¹Δ; ISR-2 KKT; trust region, state-continuity and QM-certification loop. **[HAVE]** (Stages 17–22 code; Stage-23 criteria)
- b. Energy price ΔE = Δ²/2κ and coupling amplification 1/(1−cos²_K). Data: Stage-23 coupled vs scalar strains, e.g. acrylonitrile 0.087 → 1.73 kcal/mol at cos 0.975. **[HAVE]** (`stage23/run/STAGE23_RESULTS.json`)
- c. Actuator retention r = cos²_{K⁻¹}(J, ∇c) screen across six molecules. **[HAVE, zero-QM]** (`run/ACTUATOR_SCREEN.json`)

## Figure 2 — First-order vs nonlinear and coupled response; predicted failure

- a. Radicals: stored-W second-order prediction vs QM ISR-1 closure (8 challenges; e.g. 9.6 vs 9.3–9.6 meV). **[HAVE]** (`figure_data/fig2a_radical_curvature_prediction.csv`)
- b. Closed shell: measured directional curvature from the ±Q₁ endpoints vs the 3-D subspace model vs the IP Hessian–vector product (≤ 1 % agreement). **[HAVE]** (`figure_data/fig2b_directional_curvature.csv`)
- c. ISR-2 / reduced ISR-2 admissibility map (perturbation ratio, constraint cosine, convexity) with QM outcomes, including the safeguard-refused acrylonitrile cases. **[HAVE]** (Stage-23 challenge records; `stage24/run/CANDIDATES.json`)
- d. Earlier B2/B4/B5 finite-amplitude ISR-2 results (Stage 22). **[HAVE]**, from development radicals; labelled as such.

## Figure 3 — Three chemical applications: certified outcomes and failures

- a. Outcome matrix for 24 challenges (14 full / 4 partial / 6 rejected as executed; 16 / 4 / 4 after Stage 24), with initial and recovered results shown separately. **[HAVE]** (`figure_data/fig3_outcomes.csv`, `BENCHMARK_LEDGER.csv`)
- b. Domain interpretation:
  - A: ω control drags η by 0.1–0.2 eV;
  - B: gap via bond-length alternation;
  - C: f⁻ at C5 (imidazole) / N2 (triazine), with IP cross-talk.

  **[HAVE]**
- c. Electronic-state continuity evidence (hole identity, stability, root checks). **[HAVE]**
- d. Statistics over a larger, predeclared cohort. **[MISSING]** (n = 2 per application)

## Figure 4 — Physically constrained demonstration and matched conventional comparison

- a. Triazine ring-angle actuator (±2.56° at N2 → Δf⁻ = +0.00987 / −0.01000 e, certified; 0.38 kcal/mol; ~1.5 nN at N2) and acrylonitrile C=C actuator (∓0.0135 Å → Δgap = +100.4 / −99.5 meV; 0.12 kcal/mol; ~1.3 nN). Predicted vs QM, including the retention tests. **[HAVE]** (`figure_data/fig4a_actuator_demonstrations.csv`, `PHYSICAL_CONTROL_RESULTS.json`)
- b. Constraint release → return to R0, showing the clamp is necessary. Cartesian ISR structure vs actuator structure: holding forces and strain ratio 1/r. **[HAVE]**
- c. ISR vs conventional constrained optimisation on six matched coupled challenges: certification, error, strain, QM evaluations, setup vs per-target cost, break-even of 2.6–7.8 targets. CCO more robust (5/6 vs 3–4/6). **[HAVE]** (`BASELINE_COMPARISON.csv`)
- d. A chemical realisation of an actuator setting, e.g. a fused-ring or strained analogue that imposes the N2 ring angle, computed without the artificial clamp, or measured. **[MISSING]**; this is the decisive gap for a flagship claim.

## Extended Data

- ED1 Numerical validation: two-scale derivatives, translation invariance, FD vs analytic IP gradient, F_num, Multiwfn raw-precision equivalence (test T17). **[HAVE]**
- ED2 Electronic-state definitions and continuity: cation state search, hole identity, stability, root checks along every path. **[HAVE]**
- ED3 Curvature reconstruction: stored W (A); 3-D subspace W (Stage 24), with gates C1/C2. **[HAVE]**
- ED4 Cost accounting: setup vs marginal vs certification across Stages 23–25. **[HAVE]**
- ED5 Reproducibility: frozen criteria, hashes, ledgers, integrity verification, and the Stage-23 headline erratum. **[HAVE]**
- ED6 Prior-art table (`NOVELTY_ASSESSMENT.md`). **[HAVE]**
- ED7 Higher-level electronic-structure spot checks of the actuator results (e.g. a different functional or basis). **[MISSING]**

## Narrative outline

1. **Problem.** Forward quantum chemistry maps structure to property, and inverse design usually searches composition. For a given molecule, which distortion, at what strain, would produce a requested change in its electronic reactivity — and when is that question ill-posed?
2. **Formulation.** An energy-metric inverse response with its own error and price model, and explicit certification.
3. **Accuracy and failure.** First-order success where the response is linear. Quantitatively predicted curvature failure. Conditioning-limited coupling. A low-rank curvature correction.
4. **Transfer** across three chemically distinct descriptor classes, reporting failures alongside successes.
5. **Physical realisation as clamped coordinates.** Predicted setting, energy and force; the necessity of the constraint.
6. **Honest comparison** with conventional optimisation: robustness vs amortised cost.
7. **Limits and outlook.** Chemical realisation of actuators, larger cohorts, observables beyond descriptors.

## Outstanding gaps before submission (ranked)

1. **[MISSING]** A chemically realised constraint (scaffold or bridged analogue) reproducing a predicted actuator setting and descriptor change, ideally with an observable.
2. **[MISSING]** A predeclared cohort large enough for statistics, especially coupled targets and open-shell ISR-2.
3. **[MISSING]** Higher-level checks of key endpoints.
4. **[MISSING]** A treatment of the coupled-robustness gap (e.g. an ISR-initialised conventional refinement), if that becomes part of the claim.
5. **[DECISION]** Target venue. The current evidence supports a rigorous methods paper. A flagship claim depends on gap 1.
