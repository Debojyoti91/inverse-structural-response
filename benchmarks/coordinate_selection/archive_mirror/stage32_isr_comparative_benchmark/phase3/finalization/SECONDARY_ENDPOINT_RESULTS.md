# Secondary endpoints

These are secondary by the frozen protocol. None of them changes or adds to the primary result. Sources: `COMPLETE_QM_RESULTS.csv`, `ENERGY_COMPARISON.csv`, `data/ANALYSIS_SUMMARY.json`. Energies are QM neutral deformation E_N(R) − E_N(R0, archived) in kcal/mol. IP errors are in meV.

## A. Continuous target error (all 16 candidates, successes and failures)

| Molecule | Actuator (role) | Signed error −25 meV | Signed error +25 meV | Mean \|error\| | Outcome |
|---|---|---:|---:|---:|---|
| Acrolein | C1···C3 (ISR) | +0.096 | +0.527 | 0.31 | 2/2 success |
| Acrolein | C2–C3 (gradient) | −4.182 | −4.279 | 4.23 | 0/2 |
| Acrolein | C3=O4 (chemistry) | −17.330 | −19.112 | 18.22 | 0/2 |
| Acrolein | C1···O4 (control) | −7.182 | −5.515 | 6.35 | 0/2 |
| Vinylacetylene | C1=C2 (ISR, chem-alt) | +0.008 | +0.0004 | 0.004 | 2/2 |
| Vinylacetylene | C2–C3 (gradient) | −0.246 | −0.238 | 0.24 | 2/2 |
| Vinylacetylene | C3≡C4 (chemistry) | −0.159 | +0.013 | 0.09 | 2/2 |
| Vinylacetylene | C1···C3 (control) | −1.404 | −1.399 | 1.40 | 2/2 |

Per-method mean |error| over the four frozen selections: ISR 0.158 meV (max 0.527), gradient 2.236 meV (max 4.279), chemistry 9.153 meV (max 19.112), chemistry-alt 9.113 meV. ISR had the smallest error in all four cells, including the two vinylacetylene cells where both methods passed (0.008 vs 0.246 and 0.0004 vs 0.238 meV). This continuous ordering is consistent with the primary result. In vinylacetylene it has no practical consequence, because both errors are ≤12% of the tolerance.

Candidate yield: **10/16** candidate states attained the target (acrolein 2/8, only the ISR choice; vinylacetylene 8/8, every candidate including the control).

## B. Deformation energy where both selections succeeded

Eligible cells (both ISR and gradient pass every primary criterion): **vinylacetylene −0.025 and +0.025 eV only.** Acrolein is not eligible, because the gradient state missed the target.

| Cell | ISR (C1=C2) | Gradient (C2–C3) | ΔE = ISR − gradient | Ratio | Resolution | E/ΔIP² ISR vs gradient (kcal mol⁻¹ eV⁻²) | Frozen ordering |
|---|---:|---:|---:|---:|---:|---|---|
| VA −0.025 | 0.0592 | 0.0902 | **−0.0310** | 0.657 | 0.005 | 94.8 vs 141.5 (concordant) | **ISR lower, resolved** |
| VA +0.025 | 0.0615 | 0.0856 | **−0.0241** | 0.718 | 0.005 | 98.4 vs 139.7 (concordant) | **ISR lower, resolved** |

**Secondary finding (VERIFIED):** among target-attaining states, the ISR-selected actuator had 28–34% lower QM deformation energy than the gradient-selected one in both eligible cells. The frozen harmonic model predicted this ordering (0.0603 vs 0.0879 kcal/mol, ratio 0.687), so the QM result confirms that the harmonic ordering survives nonlinear relaxation. It is not a discovery beyond the model. **Magnitude:** 0.024–0.031 kcal/mol is about 4–5% of RT at 298 K (0.593 kcal/mol), so the difference is numerically resolved but energetically very small. It comes from one molecule and cannot be promoted to a primary advantage.

Exploratory note (not a frozen comparison): in acrolein the gradient states cost 0.507/0.438 kcal/mol vs ISR 0.386/0.362, but they missed the target. After E/ΔIP² normalization the acrolein −0.025 eV gradient state (595 kcal mol⁻¹ eV⁻²) would look *cheaper* than ISR (623), because it overshot the IP change. This is why the frozen rule forbids energy comparisons with target-missing states.

## C. Candidate-set regret (best verified feasible of the 4 evaluated)

| Cell | Best target-attaining candidate | ISR regret | Gradient regret | Chemistry regret |
|---|---|---:|---:|---:|
| Acrolein −0.025 | C1···C3 (only success) | 0.000 | undefined (S=0) | undefined (S=0) |
| Acrolein +0.025 | C1···C3 (only success) | 0.000 | undefined (S=0) | undefined (S=0) |
| VA −0.025 | C1=C2, 0.0592 | 0.000 | +0.0310 (52% relative) | +0.0911 (154%) |
| VA +0.025 | C1=C2, 0.0615 | 0.000 | +0.0241 (39%) | +0.0954 (155%) |

The oracle is complete in all four cells. ISR selected the lowest-energy target-attaining candidate in 4/4 cells. "Best" means best among the four frozen candidates of the panel, not the global constrained minimum over all structures. A failed selection's regret is undefined, never a favourable zero.

## D. Chemistry heuristic

| Rule | Selections | Successes | Notes |
|---|---|---:|---|
| Chemistry-FG (frozen) | acrolein C3=O4, vinylacetylene C3≡C4 | **2/4** | Acrolein carbonyl misses by −17.3/−19.1 meV, the worst in the panel, at the highest energy (1.75/2.15 kcal/mol). Vinylacetylene alkyne succeeds at 0.150/0.157 kcal/mol, 2.5× the ISR energy |
| Chemistry alternative (sensitivity) | acrolein C3=O4, vinylacetylene C1=C2 | **2/4** | The vinylacetylene alternative is identical to ISR |

On this panel the frozen chemistry heuristic is **worse** than ISR (2/4 vs 4/4, larger errors, higher energies) and **comparable** to the gradient selector in success count (2/4). Its target errors are larger than the gradient's. Because a chemistry rule exists that coincides with ISR in vinylacetylene, the panel cannot show that ISR found information unavailable to every reasonable chemistry rule.

## E. Computational cost

See `COMPUTATIONAL_COST_AUDIT.md`. In short: the validation campaign cost 2.9534 allocated core-h. The ISR choice reached its successes at 0.178 replay core-h per success vs 0.372 for gradient selection, but only because it had more successes. Per-unit costs are similar (0.119–0.157 core-h). That figure excludes the 0.786 core-h historical Hessian, which ISR needs and gradient selection does not.

## F. Candidate-universe sensitivity

See `CANDIDATE_SET_SENSITIVITY.md`. Bond-only universe: D_S = 0.

## G. Target sign

| Sign | Candidate successes /8 | ISR | Gradient | Mean signed error (8 candidates) |
|---|---:|---:|---:|---:|
| −0.025 eV | 5 | 2/2 | 1/2 | −3.80 meV |
| +0.025 eV | 5 | 2/2 | 1/2 | −3.75 meV |

The outcomes are sign-symmetric: identical success patterns and paired differences (+1 in each sign). Every failing candidate misses **in the same direction (negative signed error) for both target signs**. The −25 meV targets overshoot and the +25 meV targets undershoot. That signature is a sign-even (second-order) IP response, analysed in `PHYSICAL_INTERPRETATION.md`. The two signs are correlated observations within each molecule and are not independent samples.

## H. Reproducibility

Replica vs primary: |ΔIP| ≤ 4.9×10⁻⁹ eV (≤2.4×10⁻⁶ of the 2 meV tolerance), |ΔE| ≤ 8.2×10⁻¹⁰ kcal/mol, RMSD ≤ 2.3×10⁻⁸ Å. Fresh reference vs archive: |ΔIP| ≤ 9.3×10⁻¹² eV. See `REFERENCE_AND_REPLICA_ANALYSIS.md` for what these replicas do not test.

## Model energy error (frozen secondary 6)

QM / harmonic deformation-energy ratio across all 16 candidates: 0.90–1.11. For the selected actuators: ISR 0.97–1.04, gradient 0.93–1.08. The harmonic energy model is accurate to about ±10% at these amplitudes, so the energy ordering among candidates was predicted correctly in every cell.
