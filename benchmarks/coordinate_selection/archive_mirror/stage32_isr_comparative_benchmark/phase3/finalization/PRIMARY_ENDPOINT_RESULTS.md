# Primary endpoint — feasible independent target attainment

**Frozen verdict (unchanged evaluator): `ISR_HIGHER_PRIMARY_SUCCESS`.** ISR/compliance selection attained the target in **4/4** frozen selections and normalized-gradient selection in **2/4**. The descriptive paired difference is **D_S = +0.50**. The whole difference comes from **acrolein** (+2 of 2). **Vinylacetylene is a primary tie** (both methods succeed in both signs). The frozen descriptive-consistency criterion (a positive difference in *both* molecules) is **not met**.

Endpoint, as frozen: S = 1 only if the first planned selection converges, passes every state, geometry and clamp criterion, and satisfies |ΔIP − d| ≤ 0.002 eV with d = ±0.025 eV relative to the archived reference IP. The unit of analysis is the molecule × target-sign cell (n = 4 cells in 2 molecular clusters). The 16 candidate validations are not 16 paired comparisons, and the replicas add no sample.

## Frozen selections (verified against `phase2/FROZEN_PREDICTIONS.csv`)

| Molecule | ISR / compliance ranking (retention) | Gradient-only ranking (normalized score) | Chemistry | Chemistry alt. |
|---|---|---|---|---|
| Acrolein | **C1···C3** (0.2104) > C2–C3 (0.1667) > C1···O4 (0.0554) > C3=O4 (0.0406) | **C2–C3** (0.3562) > C1···C3 (0.2945) > C3=O4 (0.2605) > C1···O4 (0.0266) | C3=O4 | C3=O4 |
| Vinylacetylene | **C1=C2** (0.4731) > C2–C3 (0.3249) > C3≡C4 (0.1860) > C1···C3 (0.0544) | **C2–C3** (5.7359) > C1=C2 (4.5680) > C3≡C4 (4.1259) > C1···C3 (0.3487) | C3≡C4 | C1=C2 (= ISR) |

The rankings are identical for both target signs. They match the user-stated frozen rankings exactly, and the rank columns in the CSV are internally consistent.

## Final paired table

| Molecule | Target | ISR choice | Gradient choice | ISR target error | Gradient target error | ISR success | Gradient success | Outcome |
|---|---|---|---|---:|---:|:---:|:---:|---|
| Acrolein | −0.025 eV | C1···C3 | C2–C3 | +0.096 meV | **−4.182 meV** | 1 | 0 | **ISR only** |
| Acrolein | +0.025 eV | C1···C3 | C2–C3 | +0.527 meV | **−4.279 meV** | 1 | 0 | **ISR only** |
| Vinylacetylene | −0.025 eV | C1=C2 | C2–C3 | +0.008 meV | −0.246 meV | 1 | 1 | tie (both succeed) |
| Vinylacetylene | +0.025 eV | C1=C2 | C2–C3 | +0.0004 meV | −0.238 meV | 1 | 1 | tie (both succeed) |

Signed error = actual ΔIP − requested ΔIP. Attained ΔIP: acrolein ISR −24.904 / +25.527 meV, gradient −29.182 / +20.721 meV; vinylacetylene ISR −24.992 / +25.000 meV, gradient −25.246 / +24.762 meV. The two gradient misses failed **only** the target criterion: feasibility PASS, electronic state PASS, optimizer converged. Neither selection failed a feasibility check in any cell.

| Count | Value |
|---|---:|
| ISR primary successes | **4/4** |
| Gradient primary successes | **2/4** |
| Paired success-rate difference D_S (ISR − gradient) | **+0.50** |
| ISR-only successes | 2 (both acrolein) |
| Gradient-only successes | 0 |
| Both successful | 2 (both vinylacetylene) |
| Both failed | 0 |
| Per-molecule difference | acrolein +2/2; vinylacetylene 0/2 |
| Per-sign difference | −0.025 eV: +1; +0.025 eV: +1 |
| Complete primary data / common QC | True / True (references 2/2, replicas 4/4) |

## How strong is this?

- **Descriptive only.** There are two discordant cells, both from the same molecule. Any exact sign test over the discordant cells gives a two-sided p of 0.5 (shown only to make the point), and because the two cells share one molecule the effective independent evidence is one molecule. No inferential claim is made.
- **Panel enrichment.** The two molecules were chosen in Phase I *because* the selectors disagree (18/20 archived molecule–observable cases agree). The result is conditional on disagreement and says nothing about how often an advantage would appear in an unselected population.
- **Candidate universe.** The acrolein disagreement exists only because the nonbonded C1···C3 clamp is admissible. In the predeclared bond-only universe both selectors choose C2–C3, both miss, and **D_S = 0** (ISR 2/4 vs gradient 2/4). See `CANDIDATE_SET_SENSITIVITY.md`.
- **Margin relative to the tolerance (exploratory).** The gradient misses exceed the 2 meV tolerance by 2.18 and 2.28 meV (relative errors 16.7% and 17.1% of the 25 meV target, against the 8% limit). The worst ISR error is 0.53 meV. With the frozen candidates, the ISR advantage would hold for any tolerance from 0.53 to 4.18 meV and disappear at ≥4.28 meV. The frozen 0.002 eV threshold was **not** changed. This sweep only shows how the result depends on it.
- **Numerical robustness.** All decisive margins are ~10⁷ times the measured numerical reproducibility (10⁻¹⁰–10⁻⁹ eV).

## Conclusion under the frozen primary endpoint

Under the frozen primary endpoint ISR did outperform gradient-only selection on this panel: 4/4 vs 2/4, D_S = +0.50. That matches outcome **A**, qualified by outcome **D**: the advantage appears in one of the two molecules and only in the candidate universe that includes a nonbonded actuator. It is a bounded, descriptive, prospective result, not evidence of general superiority.
