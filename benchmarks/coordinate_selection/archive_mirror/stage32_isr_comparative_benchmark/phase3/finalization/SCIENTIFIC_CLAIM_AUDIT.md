# Scientific claim audit

Verdict vocabulary: SUPPORTED / PARTIALLY SUPPORTED / NOT SUPPORTED / INCONCLUSIVE. Verification status: VERIFIED means recomputed from raw logs or stored arrays by `scripts/audit_execution.py` / `analyze_results.py`; SOURCE-REPORTED means taken from in-run records without recomputation. "Exploratory" means post hoc.

## Claims the experiment was designed to test

| # | Claim | Verdict | Numerical result (units) | Source file | Analysis method | Verification | Uncertainty | Key limitation |
|---|---|---|---|---|---|---|---|---|
| 1 | ISR-informed selection gives a practical actuator-selection advantage over normalized-gradient selection when rankings differ | **PARTIALLY SUPPORTED** | Primary successes 4/4 vs 2/4; D_S = +0.50; acrolein +2/2, vinylacetylene 0/2 | `PRIMARY_PAIRED_COMPARISON.csv`, `evaluation/RUN_001.json` | Frozen evaluator; independent recomputation | VERIFIED | Numerical noise ≤5×10⁻⁹ eV ≪ 2.2 meV margin. Statistical: 2 discordant cells in 1 molecule; exact sign test p = 0.5 (descriptive) | Advantage in 1 of 2 molecules; requires the nonbonded C1···C3 actuator (bond-only D_S = 0); holds only for tolerances 0.53–4.18 meV; disagreement-enriched panel |
| 2 | Improved independent target attainment | **PARTIALLY SUPPORTED** | Mean \|error\| ISR 0.158 meV vs gradient 2.236 meV; ISR smallest error in 4/4 cells; gradient misses −4.18, −4.28 meV (limit 2 meV) | `COMPLETE_QM_RESULTS.csv` | Raw-log ΔSCF IP | VERIFIED | As above | In vinylacetylene both methods are well inside tolerance (≤0.25 meV), so the attainment difference has no practical consequence there |
| 3 | Lower energy among target-attaining interventions | **SUPPORTED (secondary, panel-specific)** | Vinylacetylene ΔE(ISR − gradient) = −0.0310 and −0.0241 kcal/mol (ratios 0.657, 0.718); resolution 0.005; E/ΔIP² concordant; ISR regret 0 in 4/4 cells | `ENERGY_COMPARISON.csv` | Frozen energy rule | VERIFIED | Replica spread ≤8×10⁻¹⁰ kcal/mol (numerical only; method error not bounded) | Only 2 eligible cells, both in one molecule; 0.03 kcal/mol ≈ 5% of RT; ordering was already predicted by the harmonic model; cannot be promoted to primary |
| 4 | Lower total computational expense | **NOT SUPPORTED** | Campaign 2.9534 core-h. As-run end-to-end: ISR 1.79 vs gradient 1.83 core-h. ISR's Hessian = 0.786 core-h, not needed for gradient selection. Replay per success 0.178 vs 0.372 reflects success count only | `COMPUTATIONAL_COST_AUDIT.md` | Ledger arithmetic | VERIFIED (Stage-32); SOURCE-REPORTED (Stage-28 ledger) | Wall-based allocation; no sleep detected | A Hessian-free gradient pipeline was not tested; no cold-start or amortized benchmark |
| 5 | Meaningful distinction from conventional constrained optimization | **NOT SUPPORTED** | ISR and conventional compliance (KKT) make identical choices and outcomes in 4/4 cells (max KKT q difference ≤3.6×10⁻¹⁵) | `FROZEN_PREDICTIONS.csv`, `evaluation/RUN_001.json:methods` | Identity by construction | VERIFIED | — | Any advantage shown here belongs equally to conventional compliance. Full nonlinear constrained optimization was not tested. Preserved archive: CCO 8/9 vs ISR 7/9 |
| 6 | Improved physical interpretation | **INCONCLUSIVE** | Gradient miss = sign-even electronic term −4.23 meV (chord β −4.31/−4.48), with linear delivery within 0.22 meV. ISR model predicts even part ≈ +0.2 meV (wrong). Exploratory ρ(\|even\|, harmonic E) = 0.95, n = 8 | `PHYSICAL_INTERPRETATION.md` | Post hoc odd/even + chord decomposition | VERIFIED arithmetic; interpretation exploratory | Correlated families; no IP Hessian | The decomposition explains *what* failed. The ISR model does not explain *why*; no causal link from compliance to IP linearity |
| 7 | Result materially changes the Nature manuscript's novelty assessment | **NOT SUPPORTED** | — | `NATURE_MANUSCRIPT_IMPLICATIONS.md` | Synthesis | — | — | n = 2 molecules; ISR ≡ compliance; advantage is about stiffness-aware selection, not a new method |

## Supporting factual claims

| Claim | Verdict | Number | Status |
|---|---|---|---|
| 22/22 approved units executed, no extra QM | SUPPORTED | 22 records = 22 frozen IDs; one execution invocation; no QM files elsewhere | VERIFIED |
| Method B3LYP-D3(BJ)/aug-cc-pVDZ, correct charges and spins | SUPPORTED | All property and optimizer logs | VERIFIED |
| Frozen thresholds, ranks and candidates unchanged | SUPPORTED | Hash-identical frozen study, predictions and evaluator | VERIFIED |
| Electronic states valid at all points | SUPPORTED | S² ≤0.765; HOMO hole; overlaps ≥0.972/0.998 (orbital re-derivation) | VERIFIED; stability flags SOURCE-REPORTED |
| References reproduce the archive | SUPPORTED | \|ΔIP\| ≤9.3×10⁻¹² eV | VERIFIED |
| Replicas reproducible | SUPPORTED (numerical scope only) | \|ΔIP\| ≤4.9×10⁻⁹ eV, RMSD ≤2.3×10⁻⁸ Å | VERIFIED; tests SCF-guess dependence only |
| Harmonic energy model accurate | SUPPORTED | QM/harmonic 0.90–1.11; candidate energy order predicted in 4/4 cells | VERIFIED |
| Chemistry heuristic worse than ISR | SUPPORTED (panel) | 2/4 vs 4/4; acrolein C=O errors −17.3/−19.1 meV | VERIFIED |
| Outcomes symmetric in target sign | SUPPORTED | Identical success patterns; mean signed errors −3.80/−3.75 meV | VERIFIED |
| Historical data and manuscript unchanged | SUPPORTED | 288,114 + 799 + 99 + 592 + 29 + 25 + 51 hashes; manuscript sha256 6e7be4e5… | VERIFIED |

## Overall classification (Step 10 outcomes A–E)

**A (ISR more successful) under the frozen primary endpoint, qualified by D (result depends on the molecular system and on admitting a nonbonded actuator).** It is not C (success rates differ), not B, and not E (ISR attained 4/4; 10/16 candidates attained the target).
