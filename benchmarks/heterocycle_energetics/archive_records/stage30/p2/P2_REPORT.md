# Stage 30 P2 — Core screen report: 19 frozen candidates, N1H⁺/N2H⁺ protonation

2026-10-21.

**Rules and freeze**
- Rules: `P2_AMENDMENT_1.md` plus the frozen Stage-30 design. They were hash-frozen with the P2 and replay code at 15:21:23 (`freeze/FREEZE_SHA256.json`, 11 files) before any P2 QM.
- Re-verified after the run: all 11 P2 hashes and all 146 G0 hashes are unchanged.

**Execution**
- QM ran 15:21–18:33: 62 units, 2 lanes × 4 threads, under `caffeinate`, which exited with the driver.
- Records:
  - `run/P2_RESULTS.json`;
  - per-unit `run/units/<uid>/result.json` and `opt.xyz`;
  - `run/ledger.jsonl`;
  - budget decisions in `run/PLAN.json`;
  - replay in `run/REPLAY_RESULTS.json`.
- Levels: geometries B3LYP-D3(BJ)/def2-SVP (L_geo); energies B3LYP-D3(BJ)/aug-cc-pVDZ//L_geo (L_E), electronic only.

**Definitions**
- N_par = δ(X; N2−N1) − δ(tz), where δ(tz) = −11.072 kJ/mol. Negative means N2 protonation is favoured relative to the parent; the target is N_par ≤ τ = −6.66.
- Nothing here is an E1 or E2 certification. Tier 3 (clamp decomposition, PBE0, thermochemistry, V7) was not run.

## 0. Headline

| Item | Result |
|---|---|
| Candidates evaluated | **19 / 19**. All neutrals and all 38 kept cations are valid (stable, gap ≥ 2.87 eV, graph preserved, proton on the intended N with d = 1.021–1.031 Å, ring planar) |
| APPARENT_TARGET_MET (N_par ≤ −6.66) | **7 / 19**: L03, L06, L02, L08, L04, L01, L16 |
| APPARENT_PARTIAL / NONE / OPPOSITE | 5 / 1 / 6 |
| INVALID / FAILED / NOT_RUN (Tier 1–2) | 0 / 0 / 0 |
| **E1_CANDIDATE_UNCERTIFIED** (target met, ρ_par ≥ 0.5 and A_pred/N_par ≥ 0.5) | **0 / 19** |
| E2_CANDIDATE_UNCERTIFIED (target met, E1 clauses not met) | 7 / 19 |
| Minimum check (Hessians) | **7 of 22 planned Hessians ran, all VERIFIED_MINIMUM.** They cover all three species of L03 and of L06, plus the L02 neutral. **15 were NOT_RUN_BUDGET** after a laptop sleep (§7) |
| Cost | **24.344 allocated core-h** (CPU 16.10) of the 25.0 ceiling, under the 24.5 STOP. About 6.9 of this is wall time accrued while the machine slept |

**The screen found seven molecules that meet the functional target. In none of them does the frozen E1 rule attribute the effect to the actuator angle.**
- The largest responses come from chemistry with little or no angle change: L03 SiMe₃, L06 OMe and L08 SMe.
- The strongest angle lever, cyclobuta (L12), misses the target by 0.30 kJ/mol. An opposing remainder is estimated at +4.5 kJ/mol.

## 1. All 19 outcomes (observed)

**Columns**
- θ: neutral N1–N2–C3 angle; Δθ_par is relative to the parent (118.415°) and ρ_par = Δθ_par/2.56143.
- Δθ_ref: relative to the matched reference (parent for C3/ELEC, M for annulation).
- δ: E(N2H⁺) − E(N1H⁺).
- N_M: δ − δ(M), annulation only.
- The class is assigned on N_par, as frozen.

| ID | Modification | Family | Real. | θ (°) | Δθ_par | ρ_par | Δθ_ref | δ (kJ/mol) | **N_par** | N_M | Class | Flag |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| L03 | 3-SiMe₃ | C3 | iv | 119.846 | +1.431 | 0.559 | +1.431 | −34.42 | **−23.34** | | TARGET_MET | E2 |
| L06 | 3-OMe | C3 | iii | 118.541 | +0.126 | 0.049 | +0.126 | −23.92 | **−12.85** | | TARGET_MET | E2 |
| L02 | 3-tBu | C3 | iii | 119.649 | +1.234 | 0.482 | +1.234 | −23.18 | **−12.11** | | TARGET_MET | E2 |
| L08 | 3-SMe | C3 | iii | 118.545 | +0.130 | 0.051 | +0.130 | −19.62 | **−8.54** | | TARGET_MET | E2 |
| L04 | 3-Ph | C3 | iii | 119.524 | +1.109 | 0.433 | +1.109 | −19.56 | **−8.49** | | TARGET_MET | E2 |
| L01 | 3-Me | C3 | iii | 119.163 | +0.748 | 0.292 | +0.748 | −18.04 | **−6.97** | | TARGET_MET | E2 |
| L16 | 5,7-dihydrofuro[3,4-e] | ANN_HET | iv | 119.185 | +0.771 | 0.301 | +1.129 | −17.93 | **−6.86** | −8.26 | TARGET_MET | E2 |
| L12 | cyclobuta-fused | ANN_SAT | iv | 120.455 | +2.040 | 0.797 | +2.399 | −17.43 | −6.36 | −7.75 | PARTIAL | — |
| L18 | 5-Me | ELEC | iii | 117.888 | −0.527 | −0.206 | −0.527 | −16.46 | −5.39 | | PARTIAL | — |
| L14 | benzo-fused | ANN_AROM | i | 118.881 | +0.467 | 0.182 | +0.825 | −16.36 | −5.29 | −6.68 | PARTIAL | — |
| L07 | 3-Cl | C3 | iii | 117.840 | −0.575 | −0.225 | −0.575 | −14.90 | −3.82 | | PARTIAL | — |
| L11 | 3-CF₃ | C3 | iii | 118.182 | −0.233 | −0.091 | −0.233 | −13.05 | −1.98 | | PARTIAL | — |
| L19 | 6-CF₃ | ELEC | iii | 118.192 | −0.222 | −0.087 | −0.222 | −11.54 | −0.46 | | NONE | — |
| L20 | 5-CF₃ | ELEC | iii | 118.568 | +0.153 | 0.060 | +0.153 | −9.99 | +1.09 | | OPPOSITE | — |
| L10 | 3-CN | C3 | iii | 118.087 | −0.328 | −0.128 | −0.328 | −8.02 | +3.05 | | OPPOSITE | — |
| L09 | 3-NH₂ | C3 | iii | 118.352 | −0.063 | −0.025 | −0.063 | −7.30 | +3.77 | | OPPOSITE | — |
| L13 | cyclohepta-fused | ANN_SAT | iii | 117.987 | −0.428 | −0.167 | −0.070 | −6.12 | +4.95 | +3.55 | OPPOSITE | — |
| L05 | 3-F | C3 | iii | 117.546 | −0.869 | −0.339 | −0.869 | −5.15 | +5.92 | | OPPOSITE | — |
| L17 | 6-Me | ELEC | iii | 118.617 | +0.202 | 0.079 | +0.202 | −4.77 | +6.30 | | OPPOSITE | — |

**Denominators and notes**
- Denominators are all 19: TARGET_MET 7/19 (37 %), E1 flag 0/19. No candidate was invalid, failed or unexecuted at Tiers 1–2.
- The class rule uses N_par as frozen. On the matched reference M, L12 (N_M −7.75) and L14 (N_M −6.68) would lie beyond τ. This is reported for information and **does not change the class**.
- **Conformers (L06, L08), with the frozen lowest-L_E-cation rule applied:**
  - In both, the kept neutral is the rotamer with the methyl syn to N2.
  - The lower-energy N2H⁺ comes from the second rotamer, with O or S on the N2 side: N2–H···O 2.44 Å, N2–H···S 2.78 Å.
  - Same-rotamer δ values:
    - L06: −2.04 (s1/s1) vs −23.92 (s2/s2);
    - L08: −12.60 vs −19.62.
  - The L06 response is therefore largely a **conformational / through-space effect of the OMe group**. Its geometric lever is negligible.
- L09: the amino tautomer is confirmed in G0. The cations were run on that tautomer.

## 2. Geometry retention and protonation-energy changes

**Retention of the neutral angle perturbation in the cations.**
- Δθ(XH⁺_N1) is relative to tzH1 (115.076°); Δθ(XH⁺_N2) is relative to tzH2 (124.779°). Both reference angles come from the Stage-27 records, read-only.

| ID | Δθ_par neutral | Δθ N1H⁺ | Δθ N2H⁺ | ID | Δθ_par neutral | Δθ N1H⁺ | Δθ N2H⁺ |
|---|---|---|---|---|---|---|---|
| L12 | +2.040 | +2.002 | +1.814 | L13 | −0.428 | −0.721 | −0.426 |
| L03 | +1.431 | +1.622 | +1.948 | L18 | −0.527 | −0.729 | −0.675 |
| L02 | +1.234 | +1.321 | +1.411 | L07 | −0.575 | −0.143 | −0.445 |
| L04 | +1.109 | +1.071 | +1.092 | L05 | −0.869 | −0.855 | −1.356 |
| L16 | +0.771 | +0.812 | +0.643 | L06 | +0.126 | −0.429 | −0.448 (other rotamer) |
| L01 | +0.748 | +0.834 | +0.948 | L08 | +0.130 | +0.323 | +0.105 (other rotamer) |
| L14 | +0.467 | +0.841 | +0.203 | | | | |

- **The angle perturbation is retained through protonation.** For the 10 candidates with |Δθ_par| > 0.4°, the median cation/neutral ratio is 1.07 (N1H⁺) and 1.00 (N2H⁺).
- The levers are not undone by the proton. The actuator premise, a composition-borne angle that persists in both protonation states, holds.
- **Observed protonation-energy changes.** N_par spans −23.3 to +6.3 kJ/mol, and every Tier-2 value is resolved. Section 1 lists δ and N_par for all 19.

## 3. Predictions vs observations (kept separate)

The predictions are the frozen prior model: A_pred = −5.3034·Δθ_par plus the class prior on the remainder.
- For the 8 G0 probes they were stated before any cation was computed (`G0_REPORT.md` §3).
- For the other 11 they are computed here by the same frozen formula. That formula uses no Tier-2 outcome.

These are **prior statements, not validated probabilities**.

| ID | A_pred | N_pred ± sd | P_prior(N ≤ τ) | **N_obs** | rest_est = N_obs − A_pred | z = (N_obs − N_pred)/sd |
|---|---|---|---|---|---|---|
| L12 | −10.82 | −10.12 ± 3.91 | 0.81 | −6.36 | **+4.47** | +0.96 |
| L03 | −7.59 | −7.59 ± 6.60 | 0.56 | −23.34 | **−15.75** | −2.39 |
| L02 | −6.55 | −6.55 ± 6.53 | 0.49 | −12.11 | −5.56 | −0.85 |
| L04 | −5.88 | −5.88 ± 6.49 | 0.45 | −8.49 | −2.61 | −0.40 |
| L16 | −4.09 | −4.09 ± 6.41 | 0.34 | −6.86 | −2.77 | −0.43 |
| L01 | −3.97 | −3.97 ± 6.40 | 0.34 | −6.97 | −3.01 | −0.47 |
| L14 | −2.47 | −2.47 ± 6.40 | 0.26 | −5.29 | −2.81 | −0.44 |
| L17 | −1.07 | −1.07 ± 8.31 | 0.25 | +6.30 | +7.37 | +0.89 |
| L20 | −0.81 | −0.81 ± 8.31 | 0.24 | +1.09 | +1.90 | +0.23 |
| L08 | −0.69 | −0.69 ± 6.40 | 0.18 | −8.54 | −7.85 | −1.23 |
| L06 | −0.67 | −0.67 ± 6.40 | 0.17 | −12.85 | **−12.18** | −1.90 |
| L19 | +1.18 | +1.18 ± 8.31 | 0.17 | −0.46 | −1.64 | −0.20 |
| L09 | +0.33 | +0.33 ± 6.40 | 0.14 | +3.77 | +3.44 | +0.54 |
| L18 | +2.80 | +2.80 ± 8.31 | 0.13 | −5.39 | −8.18 | −0.99 |
| L11 | +1.24 | +1.24 ± 6.40 | 0.11 | −1.98 | −3.21 | −0.50 |
| L10 | +1.74 | +1.74 ± 6.40 | 0.09 | +3.05 | +1.31 | +0.21 |
| L07 | +3.05 | +3.05 ± 6.40 | 0.06 | −3.82 | −6.87 | −1.07 |
| L05 | +4.61 | +4.61 ± 6.43 | 0.04 | +5.92 | +1.31 | +0.20 |
| L13 | +2.27 | +2.97 ± 3.00 | 0.00 | +4.95 | +2.68 | +0.66 |

**How the priors compare with the outcomes** (descriptive; n = 19, post hoc):
- The priors expected 4.8 target hits; **7 occurred**.
- Brier score 0.206, vs 0.233 for the hindsight base rate.
- The sign of A_pred matched the sign of N_obs in 13/19. The mismatches are L07, L11, L17, L18, L19 and L20: all four electronic controls and two C3 acceptors.
- The observed N_par correlates with Δθ_par:
  - Pearson r = −0.64, slope −6.2 kJ/mol/deg; Spearman −0.59, p = 0.007.
  - Within C3 only: r = −0.80, slope −8.9. This is steeper than s_B and is pulled by L03.
- **This cross-candidate correlation is not a geometric decomposition.** Composition changes chemistry and geometry together, so it cannot separate them.

**Large deviations.**
- L03 is far more favourable than predicted (rest −15.8).
- L06 is likewise (rest −12.2, conformational; §1).
- **L12 is less favourable than predicted:**
  - its remainder +4.5 sits 1.9 σ outside the frozen saturated-annulation prior (+0.7 ± 2.0);
  - the sign matches P5 at Stage 28, where the geometric contribution was opposed.
- The remainder spread across all 19 is mean −2.6, sd 5.9 kJ/mol. That is comparable to τ itself.
- The electronic controls, with |Δθ| ≤ 0.53°, span N_par −5.4 (5-Me) to +6.3 (6-Me). Ordinary positional substitution alone moves N by about ±6 kJ/mol.

## 4. Potential E1 candidates requiring complete certification

**Under the frozen rule there are none (0/19).** Below are the closest cases, each with the clause it fails. They are reported, not reclassified.

| ID | N_par | ρ_par (≥ 0.5?) | A_pred/N_par (≥ 0.5?) | Failing clause | Comment |
|---|---|---|---|---|---|
| **L02 3-tBu** | −12.11 ✓ | 0.482 ✗ (0.046° short) | 0.54 ✓ | ρ | **Closest to E1.** Target met with margin; the estimated geometric share is just over half. Class (iii); neutral is a verified minimum, cations not checked |
| L04 3-Ph | −8.49 ✓ | 0.433 ✗ | 0.69 ✓ | ρ | Largest estimated geometric share among the hits. No Hessians |
| L12 cyclobuta | −6.36 ✗ (0.30 short) | 0.797 ✓ | 1.70 ✓ | target | Strongest lever. The remainder opposes; on the matched reference M, N_M = −7.75. Class (iv); no Hessian (§7) |
| L16 dihydrofuro | −6.86 ✓ | 0.301 ✗ | 0.60 ✓ | ρ | Class (iv) |
| L01 3-Me | −6.97 ✓ | 0.292 ✗ | 0.57 ✓ | ρ | Marginal hit (0.31 below τ) |
| L03 3-SiMe₃ | −23.34 ✓ | 0.559 ✓ | 0.33 ✗ | geometric share | Chemistry-dominated hit. All three species are verified minima |

- Certifying any of these as E1 or E2 needs the frozen V2 (θ₀-clamp counterfactual), V5 (PBE0), V6 (thermochemistry) and V7, i.e. Tier 3.
- Projected Tier-3 costs: L02 9.1, L12 2.9, L03 9.7 core-h. None was run.

## 5. Geometric vs chemical contributions (only what is already calculated)

- **No exact decomposition exists yet.** Every "geometric" number is A_pred, the Stage-27 slope applied to Δθ_par. Its transfer to C3 substituents (H_A) is untested; it was validated only on P5.
- **What the data show:**
  1. **Chemistry dominates the hits.** The three largest responses (L03, L06, L08) have rest_est from −7.9 to −15.8 kJ/mol:
     - L06 and L08 have Δθ ≈ 0.1°;
     - for L06 and L08 a heteroatom placed on the N2 side in the N2H⁺ rotamer gives a candidate mechanism, a through-space N–H···X contact. This is not established.
  2. **For the alkyl and aryl C3 σ-donors (L01, L02, L04), A_pred accounts for an estimated 54–69 % of N.** Their remainders are modest and in the favourable direction (−2.6 to −5.6). This is the only family where geometry plausibly carries half the effect, and it is exactly where the frozen ρ clause narrowly fails.
  3. **Saturated annulation shows an opposing remainder that grows with strain:**
     - P5 +1.7 (Stage 28);
     - L12 +4.5;
     - and, closing direction, L13 +2.7.

     The large cyclobuta opening is therefore partly cancelled chemically. This is the same pattern that defeated P5, now seen at about twice the lever.
  4. **Retention (§2) is near-complete.** The functional response is limited by the remainder, not by loss of the angle on protonation.

## 6. Comparison of the frozen selection strategies (replay, zero QM, descriptive, n = 19)

**Setup**
- Inputs: measured costs (`code/p2_replay_input.py`; post-run assembly helper, sha256 `b8f6c844…`, no scoring logic) and the frozen `p2_replay.py`.
- The A0 budget is 18.51 core-h, the measured Tier 1 + 2 cost for all 19.
- EP1 = TARGET_MET (7/19). **EP2 = E1 flag: 0/19, so no arm can find EP2; every EP2 metric is 0 or "never".**

| Arm | Cost to first EP1 (core-h) | EP1 at 25 % budget (4.63) | EP1 at 50 % (9.25) |
|---|---|---|---|
| A1 random (10,000 perms) | median 2.39 (p10 0.88, p90 4.63) | mean 1.49 | mean 3.23 |
| **A2 chemistry-only BLR** (1,000 seeds) | **median 1.42** (p10 0.88, p90 3.97) | mean 1.43 | mean 2.89 |
| A3 Δθ heuristic | 8.81 | 0 | 1 |
| **A4 ISR-informed** | **8.81** | 0 | 1 |
| A5 chemistry + Δθ (1,000 seeds) | median 7.48 | 0 | mean 2.09 |
| A0 exhaustive (alphabetical) | 6.83 | 0 | 2 |

- **Paying Tier 1 for all candidates up front costs the angle-aware arms A3–A5 6.57 core-h** (35 % of the A0 budget) before they make their first Tier-2 pick.
- Their first pick is L12, the largest Δθ and the top ISR E1 proxy, and it was a near-miss.
- A4's second pick is L03, a hit, but a chemistry-driven one.
- **In this library, ISR-informed ranking did not beat random or chemistry-only selection** for the apparent-target endpoint. It is worse on every frozen EP1 metric.
- The reasons are visible in the data: EP1 is mostly chemistry-driven (§5), and the geometry-informed arms pay for geometry they cannot exploit when E1 = 0.
- Descriptive, outside the frozen metrics: the deterministic arms recover all 7 EP1 at A4 14.28, A3 14.94 and A0 16.86 core-h.
- **With n = 19 and EP2 = 0, this is not a test of acquisition advantage for geometry-mediated design.** It shows that for the raw functional target, chemistry-only search is cheaper.

## 7. Chemical and structural failures, and execution failures

- **Chemical or structural invalidity: none.** All 19 neutrals and 38 kept cations pass every validity rule:
  - no proton migration;
  - no ring opening, including the strained cyclobuta system;
  - the L09 tautomer is retained;
  - all are stable.
- **Functional failures:**
  - 6 OPPOSITE: F, CN, NH₂, cyclohepta, 6-Me, 5-CF₃;
  - 1 NONE: 6-CF₃;
  - 5 PARTIAL: cyclobuta, 5-Me, benzo, Cl, CF₃.
  - The closing levers (F, cyclohepta) behaved as their sign predicted.
  - The opposite-sign results of 6-Me (+6.3) and NH₂ (+3.8) are chemical; their Δθ is ≈ 0.
- **Minimum check (your instruction)**

  | Species | Result |
  |---|---|
  | L03 neutral, N1H⁺, N2H⁺ | VERIFIED_MINIMUM (N1H⁺ has one 9.7i noise mode < 30i; lowest real 17–82 cm⁻¹) |
  | L06 neutral, N1H⁺, N2H⁺ | VERIFIED_MINIMUM (lowest real ≥ 108 cm⁻¹) |
  | L02 neutral | VERIFIED_MINIMUM (lowest real 35 cm⁻¹) |
  | L02 N1H⁺/N2H⁺; L08, L04, L01, L16 (all species); L12 neutral (diagnostic) | **NOT_RUN_BUDGET**: 15 units, projected about 4.4 core-h |

  For L08, L04, L01, L16, the L02 cations and the L12 neutral, every geometry remains a **gradient-converged stationary point, not a verified minimum**. No stability claim is made for them. The two levers you singled out are uncovered: the cyclobuta system and the 3-Ph planar assignment.
- **Execution failure (operational, mine to own).**
  - At 17:25:52 the laptop entered *clamshell sleep on battery* (`pmset` log). `caffeinate` cannot prevent this. It resumed at 18:21:34.
  - The two Hessians then running (HS_L03_N2, HS_L06_N1) accrued about 55 min of sleeping wall time. Their CPU/wall ratios were 0.71 and 0.30, against about 3.6 otherwise.
  - Allocated core-h is wall-based, so about **6.9 core-h of the ledger is sleep time**.
  - The frozen budget rule, applied unchanged, then stopped the remaining 15 Hessians at 18:26:59 (spent 23.78 + reserved 0.62 + projection > 24.5).
  - Nothing was retried, re-prioritised or re-accounted. Both affected Hessians completed normally after wake, and their results are valid.
- **Tier-1/2 technical failures: none.** No retries. 62 units, 0 FAILED_TECHNICAL.

## 8. Cost

| Component | Allocated core-h | Note |
|---|---|---|
| Tier 1 new neutrals (13 units) | 2.184 | 8 G0 probes reused (4.434 in G0) |
| Tier 2 cations (42 units incl. L06/L08 second starts) | 11.937 | |
| Hessians (7 run) | 10.223 | about 6.9 sleep-inflated; about 3.3 compute |
| **P2 total** | **24.344** | ceiling 25.0, STOP 24.5; CPU 16.10 core-h |
| Stage 30 to date (G0 + P2) | 28.78 | |
| Tier 1 + 2 for all 19 (replay A0) | 18.51 | vs 19.25 central projection (0.96×) |

## 9. Integrity

- `stage30/tools/integrity_readonly.py verify`: **PASS**. All 288,114 baseline files outside `stage30/` are unchanged.
- The P2 and G0 freeze hashes are unchanged.
- No earlier-stage verifier was executed. No package or environment was changed.
- One file was added after the freeze: `code/p2_replay_input.py`. It is an input-assembly helper and is disclosed above.

## 10. Recommendation on L21/L23 (3-tBu-P5 and its 5,6-dimethyl matched reference)

**Recommendation: yes, investigate them.** They are now the most informative single experiment for the E1 question. Do it by a pre-registered amendment that freezes the additivity prediction before any QM.

**Why the data point there:**
- **L02 is one 0.046° clause short of the E1 flag** and has the right chemistry: target met at −12.1 with an estimated geometric share of 0.54.
- **P5's ring contributes +0.62°** of opening.
- **Additivity prediction**, a hypothesis to be frozen:
  - Δθ_par ≈ +1.85°, ρ ≈ 0.72;
  - A_pred ≈ −9.8;
  - remainder ≈ −5.6 + 1.7 ≈ −3.9;
  - giving N ≈ −13.7 with A_pred/N ≈ 0.72, which would satisfy every E1-flag clause.
- **L21 is class (ii)**: its ring system is precedented. That makes it the only realistic route to a *realizable* E1 candidate identified by this screen.

**Conditions:**
- L12 shows that more ring strain brings a larger opposing remainder. Add the P5-ring remainder as a stated risk, not a prior.
- Projected cost: about 11.8 core-h central (Tiers 1–2).
- Keep the AC adapter connected and the lid open; this run lost about 6.9 core-h to sleep.

**Before or alongside L21/L23, worth deciding:**
1. **Complete the 15 missing minimum checks** (about 4.4 core-h) if any of L01, L02, L04, L08, L16 or L12 is to be described as a stable structure.
2. **Run a single Tier-3 V2 clamp on L12** (about 2.9 core-h; the cheapest Tier 3, with the highest A_pred/N). It tests directly whether A_pred transfers (H_A) to a composition change. If H_A fails there, the E1 flag for L21 would rest on an unvalidated slope. The alternative is L02 (about 9.1 core-h).

None of these has been started. Per your instruction, no combination extension, certification or further QM has been launched.
