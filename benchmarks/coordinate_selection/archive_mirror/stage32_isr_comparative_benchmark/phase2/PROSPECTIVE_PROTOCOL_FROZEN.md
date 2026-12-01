# Frozen prospective protocol — ISR Stage 32 IP clamp pilot v1

**Scientific protocol GO, bounded proof-of-concept scope. No QM execution authorized.** The authoritative machine data are `stage32_isr_comparative_benchmark/phase2/FROZEN_STUDY.json`, `FROZEN_PREDICTIONS.csv` and `FROZEN_UNIT_PLAN.csv`. `SOURCE_DATA_MANIFEST_SHA256.json` records the UTC freeze timestamp and source/artifact hashes. Any scientific change after that freeze requires a separately named amendment before new outcomes, preserving this version.

## 1. Question and populations

Does compliance-informed selection of a geometric actuator produce a feasible, independently target-attaining vertical-IP intervention more often than normalized gradient selection? When both attain the target, how do verified deformation energies compare?

The cohort is two previously exposed molecules, selected in Phase I for disagreement in reference-derivative rankings: s-trans acrolein and vinylacetylene. This is prospective validation of new **clamp outcomes**, not a blind molecular cohort or a population-superiority trial. The original 18/20 agreement and all candidate-universe sensitivities remain part of the interpretation. No equivalent selection is counted as a win.

## 2. Molecular references, states and observable

Use the original `stage28/phaseB/setup/acrolein/system.npz` and `stage28/phaseB/setup/vinylacetylene/system.npz`, their metadata and reference state records. Frozen reference copies are `references/acrolein_R0.xyz` and `references/vinylacetylene_R0.xyz` within Phase II. Their exact numerical atom order/coordinates, archived neutral/cation energies, IP values and connectivity are in `FROZEN_STUDY.json:models`.

Acrolein is neutral singlet RKS with 30 electrons; the vertical cation is charge +1 doublet UKS with 29. Vinylacetylene has 28/27 electrons respectively. Use the isolated tested HOMO-hole cation branch; hole index 0 is an integer orbital label, not a truth value. IP is the neutral/cation total-energy difference at **the identical geometry**; no cation relaxation or HOMO-energy approximation is allowed.

B3LYP-D3(BJ)/aug-cc-pVDZ; grid level 5; SCF energy 1e-10 hartree and gradient 1e-7; maximum 200 SCF cycles. Maximum two lanes, four threads per unit. Reuse the archived g/H and normal modes. No new derivative or electronic Hessian construction belongs to this study. Fixed configuration comparison in the evaluator rejects different state, property or electronic-structure settings.

Targets are **archived reference IP ±.025 eV**, for both molecules. The independent acceptance tolerance is **.002 eV**. Reference checks may verify but may not recenter those targets. Method/basis uncertainty, gas-phase-to-experiment error and mechanical constrained-minimum curvature are outside the claims.

## 3. Candidates and frozen methods

Four distance clamps in each parent, at the signed values in `FROZEN_PREDICTIONS.csv`:

- Acrolein: C1···C3 (ISR), C2–C3 (gradient), C3=O4 (chemistry), C1···O4 (control).
- Vinylacetylene: C1=C2 (ISR), C2–C3 (gradient), C3≡C4 (chemistry), C1···C3 (control).

The opposite target signs reverse the setting change; energies are the frozen harmonic predictions, not future QC outcomes. Every unit starts from the same parent's R0. Hold only the selected scalar distance; minimize neutral energy with all other nuclear coordinates free. No angle-only, Cartesian single-bond-only or full electronic-constraint procedure is substituted. See `ACTUATOR_CONSTRAINT_DEFINITIONS.md` for transformations and restrictions.

A selects the highest compliance retention; B the highest normalized Cartesian property-gradient score; C the Phase-I functional-group heuristic. D solves conventional constrained compliance with identical inputs and must reproduce A. The secondary chemistry alternative selects carbonyl for acrolein and alkene for vinylacetylene. Only its existing panel states are used. All choices/ranks are frozen; no fallback candidate acquisition is included.

All selected coordinates receive the same H/g-based target calibration, geometric relaxation and validator. Thus B/C selection is lower-information, but their delivered structures in this controlled study also use the common derivative calibration. No cold-start cost advantage is inferred from this matching.

## 4. Units and independent validation

Use the exact **22-unit** order in `FROZEN_UNIT_PLAN.csv`: two fresh R0 checks, 16 primary candidate units (four coordinates×two signs×two molecules), four balanced positive-target A/B replicas. These are scientific units containing multiple SCFs, not 22 electronic solves. The Phase-I original 20-unit plan is unchanged in its archive and is superseded only for this new protocol.

Reference check: two independent neutral SCF guesses, three tested cation starts (standard, HOMO-hole and HOMO-1-hole), reference stability/state tests. Verify the selected root reproduces archived neutral energy to 1e-6 hartree and IP to .0002 eV, same-root/neutral-guess differences≤1e-6 hartree, and alternate-hole separation≥.25 eV. Store all attempted root outcomes. A failed reference prevents that block's validation; do not optimize a replacement reference inside the panel.

Candidate unit: neutral distance-constrained optimization at the reference level, converged within 80 steps. Use the exact optimized coordinates, **not a reconstructed modal projection**, for subsequent property calculations. Independent neutral/cation pairs at halfway geometry and endpoint establish reference→half→endpoint continuity; a fresh-guess neutral/cation pair at the exact endpoint checks the root. These are six property SCF calls. The half-point geometry is only a state-continuity check, not a target correction or an extra target success.

Neutral internal/external stability and cation internal stability must pass at the endpoint. S²_cation≤.80; same HOMO hole; occupied-subspace overlaps≥.95 and hole overlaps≥.90. Fresh versus continued neutral energy difference≤1e-6 hartree and IP difference≤.0002 eV. Any changed or ambiguous state fails the declared definition. No unregistered state-rescue or electronic-target-polishing path is added.

The constrained optimizer must meet energy/projected-force/displacement thresholds in `FROZEN_STUDY.json:criteria`. Enforce actual distance to 1e-4 Å, fixed graph, .15 Å maximum aligned atomic displacement, .05 Å bond change, 5° bond-angle change, 15° defined acrolein torsion change, .65 Å closest pair and .10 Å best-fit plane RMS. The nearly linear vinylacetylene torsion is not assigned a spurious defined value. Recompute these from recorded coordinates. Geometry convergence is not a new Hessian proof of constrained mechanical stability.

Each replica repeats the same +target clamp from R0 with independent neutral SCF initialization. Repeat A and B once per molecule. Compare IP, neutral energy and aligned geometry under the fixed limits; do not pick the lower-energy or better-closing run. Reproducible scientific failure remains failure; missing/discordant/numerically ambiguous replicas withhold common comparative interpretation.

## 5. Endpoints and decision rules

Primary S=1 only for a feasible, state-valid, converged, independent target-attaining first planned selection; otherwise S=0 with its failure reason. Primary D_S is the molecule-weighted paired success difference A minus B over the four frozen sign cells. Report per-molecule and per-sign counts. Both methods succeeding is a primary tie. Missing primary/reference/QC records make inference INCONCLUSIVE rather than evidence of equivalence.

Energy, regret, candidate yield, actual cost/success, model energy error and sign/molecule sensitivity are secondary, as specified in `PRIMARY_SECONDARY_ENDPOINTS.md`. Energy comparisons require both selected states to attain the same target band. An incomplete four-candidate oracle censors regret, not the already measured primary success. A lower-energy missed target can never win.

An energy ordering requires magnitude above max(.005 kcal/mol, twice the largest A/B replica energy spread in the molecule), and no opposite ordering after the explicitly diagnostic E/(attained IP change)² normalization. This is not exact-target polishing, a nonlinear rescaling theorem or a global energy minimum. Do not promote a favorable secondary energy result to a primary success-rate advantage.

Complete resolved data may favor A, favor B, tie, or show molecular heterogeneity. Lower A success or an accurate gradient-selected state when A fails is informative negative evidence. A primary tie with lower A energy supports only a secondary, panel-specific energy finding. n=2 molecules cannot establish broad significance or universal superiority. D/A identity never counts as performance separation.

## 6. Costs, stops, failures and provenance

Estimated **4.559 central /11.398 conservative allocated core-hours**; proposed ceiling13/stop12.5. Exact measured anchors, analogue assumptions, unit reservations and required live wall-time abort guards are in `FINAL_COMPUTATIONAL_BUDGET.md`. No new QM is launched in Phase II and no approval file is created.

Before launch, a future operational implementation must check the freeze, environment, method settings, state adapter, scratch paths, resource availability and live allocation guard. That preflight cannot alter scientific choices, introduce unregistered calibration or fit rules to endpoints. The existing D1 runner is not repurposed.

Stop a molecular block on reference reproduction failure. Pause the campaign after two infrastructure/technical failures or at its live allocation stop, keeping all pending cases as not run. Scientific target, SCF, state or geometry failures do **not** selectively stop the opposing method's attempts; continue the frozen order subject to the same budget. There is no early stop for apparent success. Count all consumed time, primitive calls and failures; no new molecule/target or free retry replaces a failed case.

The source manifest hashes original project-relative inputs, Phase-I artifacts and this protocol/prediction/evaluation package, with a local UTC freeze timestamp. Raw future logs, their hashes, atom-indexed coordinates, state diagnostics, costs and result records must be retained separately; none exists as a prospective outcome in this package. The offline evaluator validates raw energy/geometry consistency and applies the frozen rules. Its synthetic tests are explicitly not QM results.

**Phase II stops at this freeze. Phase III and new QM require explicit authorization.**
