# Stage 32 — final scientific report

**Question.** Does ISR-informed (compliance-ranked) structural-actuator selection give a measurable advantage over normalized gradient-only selection when their rankings differ, judged by independent QM under a frozen protocol?

**Answer under the frozen primary endpoint: yes on this panel, descriptively, and narrowly.** ISR attained the ±25 meV vertical-IP target in **4/4** frozen selections and gradient-only selection in **2/4**, so the paired difference is **D_S = +0.50** (`ISR_HIGHER_PRIMARY_SUCCESS`). The advantage comes **entirely from acrolein**; vinylacetylene is a tie. It **disappears in the predeclared bond-only candidate universe** (D_S = 0). It holds only for tolerances between 0.53 and 4.18 meV (exploratory sweep; the frozen 2 meV is unchanged). It cannot be attributed to ISR as distinct from conventional constrained compliance. It is not a general or statistically supported superiority result.

Scope: 22 authorized units (2 reference checks, 16 candidate validations, 4 replicas), all executed, all `DONE`, 2.9534 allocated core-h, B3LYP-D3(BJ)/aug-cc-pVDZ. No QM was run during this finalization.

---

## 1. SCIENTIFICALLY VERIFIED RESULTS

(Recomputed from raw logs and stored arrays by independent code, and identical to the unchanged frozen evaluator.)

### 1.1 Execution integrity
- 22/22 frozen units executed exactly once, serially, after the human authorization, in the frozen order. No other QM exists in Stage 32. Method, basis, grid, dispersion, charges, spins and SCF settings were confirmed in every log.
- All 289 SCFs and all 20 constrained optimizations converged (4–9 steps). All neutral/cation pairs share an identical geometry (fixed-geometry vertical ΔSCF).
- All state diagnostics pass and were re-derived from stored orbitals: S² ≤0.765, HOMO hole, overlaps ≥0.972/0.998. All feasibility guards pass: clamp error ≤8.8×10⁻⁶ Å, displacement ≤0.099 Å, bond change ≤0.047 Å, angle change ≤4.5°.
- Frozen Phase-I/II records, the preparation seal, Stage 0–31 manifests (≥289,000 files) and the original and revised manuscripts are hash-unchanged.
- Frozen evaluator: unchanged, its 12/12 synthetic tests pass, and a re-run is identical to `RUN_001.json`. The late `export_results.py` edit was presentation only.

### 1.2 Primary paired comparison

| Molecule | Target | ISR choice | Gradient choice | ISR error | Gradient error | ISR S | Gradient S | Outcome |
|---|---|---|---|---:|---:|:-:|:-:|---|
| Acrolein | −25 meV | C1···C3 | C2–C3 | +0.096 meV | −4.182 meV | 1 | 0 | ISR only |
| Acrolein | +25 meV | C1···C3 | C2–C3 | +0.527 meV | −4.279 meV | 1 | 0 | ISR only |
| Vinylacetylene | −25 meV | C1=C2 | C2–C3 | +0.008 meV | −0.246 meV | 1 | 1 | tie |
| Vinylacetylene | +25 meV | C1=C2 | C2–C3 | +0.0004 meV | −0.238 meV | 1 | 1 | tie |

ISR 4/4; gradient 2/4; D_S = +0.50; ISR-only 2; gradient-only 0; both succeed 2; both fail 0. Per molecule: acrolein +2, vinylacetylene 0. The positive-in-both-molecules criterion is not met. Both gradient misses fail only the target criterion; feasibility, state and convergence all pass. The misses are reproducible (replica |ΔIP| = 4.9×10⁻⁹ eV).

### 1.3 Secondary endpoints
- **Target error:** ISR had the smallest error of all four candidates in every cell. Mean |error| over the frozen selections: ISR 0.16, gradient 2.24, chemistry 9.15 meV.
- **Energy (eligible cells only, vinylacetylene):** ISR − gradient = −0.031 and −0.024 kcal/mol (ratios 0.66, 0.72), resolved under the frozen rule and concordant after E/ΔIP² normalization. The harmonic model predicted this ordering. The magnitude is ~5% of RT.
- **Regret:** ISR picked the lowest-energy target-attaining candidate of the four in 4/4 cells (regret 0). Gradient regret was 0.031 and 0.024 kcal/mol in vinylacetylene and undefined (failed) in acrolein.
- **Chemistry heuristic:** 2/4 (acrolein C=O misses by −17.3/−19.1 meV at 1.7–2.2 kcal/mol). The chemistry alternative is also 2/4, and its vinylacetylene choice is identical to ISR. The heuristic is worse than ISR and equal to gradient in count.
- **Candidate yield:** 10/16 (acrolein 2/8, only the ISR actuator; vinylacetylene 8/8).
- **Target sign:** outcomes are identical for ±; every failing candidate errs negative at both signs.
- **Reproducibility:** replica–primary |ΔIP| ≤4.9×10⁻⁹ eV, |ΔE| ≤8.2×10⁻¹⁰ kcal/mol, RMSD ≤2.3×10⁻⁸ Å, i.e. ≤2.4×10⁻⁶ of the tolerance. Fresh references reproduce the archive to ≤9.3×10⁻¹² eV.
- **Harmonic energy model:** QM/harmonic 0.90–1.11. The energy order of the four candidates was predicted correctly in 4/4 cells.

### 1.4 Cost
- Validation campaign: 2.9534 allocated core-h (references 0.187, candidates 2.207, replicas 0.559). CPU 2.707 core-h. Wall 44 min. This is 65% of the central estimate.
- Replay per success: ISR 0.178, gradient 0.372 core-h. The difference is due to the success count only; per-unit costs are 0.12–0.16 core-h.
- Including historical inputs, as run: ISR 1.79 vs gradient 1.83 core-h. The historical Hessian (0.786 core-h) is ISR's largest information cost. **No total-cost advantage is established.**

## 2. INTERPRETATION (supported by the numbers, but post hoc or exploratory)

- **Mechanism of the gradient failure.** In acrolein the gradient-preferred C2–C3 clamp delivered the requested *linear* IP response almost exactly (odd part 24.95 meV; linear model at the delivered geometry within 0.22 meV of target). It carried a sign-symmetric *second-order* electronic term of −4.23 meV, confirmed independently by midpoint-chord curvature (−4.31/−4.48 meV). The chemistry and control clamps fail the same way, with larger terms (−18.2, −6.3 meV). The ISR clamp (C1···C3, a bending-type nonbonded separation) has an even term of only +0.3 meV. The ISR/compliance model contains no IP curvature and predicted none, so **ISR chose the more linear actuator without predicting that it would be more linear.**
- **Why the methods tied in vinylacetylene.** Every vinylacetylene clamp is effectively linear (|even| ≤1.4 meV), so any choice attains the target and Hessian weighting changes only the (tiny) deformation energy. One caveat: the vinylacetylene control succeeds through cancellation of a +6.5 meV structural and a −7.9 meV electronic deviation.
- **Compliance and linearity.** Across the 8 actuator families, |even part| tracks the predicted harmonic deformation energy (Spearman 0.95) and anti-tracks retention (−0.86). In acrolein it does **not** track displacement size (the ISR actuator moves the molecule twice as far). This association is exploratory and not causal.

## 3. SPECULATION (not supported by these data)

- That low compliance-weighted strain generally implies low second-order property curvature, which would make compliance ranking a useful proxy for linear controllability.
- That the acrolein result reflects the sensitivity of a carbonyl/π-dominated HOMO to stretching, as opposed to bending, coordinates. No orbital-resolved or IP-Hessian analysis was performed.

## 4. Negative and inconclusive findings

- There is no advantage in vinylacetylene (primary tie). No advantage remains in the bond-only universe (D_S = 0, both selectors fail in acrolein).
- No total-computational-cost advantage. No distinction from conventional constrained compliance. No comparison with full nonlinear constrained optimization (archived CCO 8/9 vs ISR 7/9 stands).
- Whether ISR improves physical interpretation is inconclusive: the decomposition explains the failure, but the ISR model does not.
- The frozen chemistry heuristic failed both acrolein targets badly.
- Replicas test only SCF-guess determinism.

## 5. Scientific significance

This is an honest, pre-registered, fully audited proof of concept. When stiffness-aware and gradient-only rankings disagree, the stiffness-aware choice can be the only one that attains a tight electronic target, and the reason here was the second-order electronic response of the alternative. The evidence base is one decisive molecule. It depends on a nonbonded actuator and on a tolerance window. The advantage belongs to compliance theory generally, not to ISR specifically. It **does not** establish general superiority, efficiency, or new methodology, and it does **not** materially change the manuscript's novelty assessment (`NATURE_MANUSCRIPT_IMPLICATIONS.md`).

## 6. Claim audit summary

| Claim | Verdict |
|---|---|
| Practical actuator-selection advantage | PARTIALLY SUPPORTED |
| Improved independent target attainment | PARTIALLY SUPPORTED |
| Lower energy among target-attaining interventions | SUPPORTED (secondary, one molecule, ~0.03 kcal/mol) |
| Lower total computational expense | NOT SUPPORTED |
| Distinction from conventional constrained optimization | NOT SUPPORTED |
| Improved physical interpretation | INCONCLUSIVE |
| Materially changes Nature novelty assessment | NOT SUPPORTED |

Details with sources, methods, uncertainties and limitations: `SCIENTIFIC_CLAIM_AUDIT.md`. Limitations: `LIMITATIONS.md`.
