# Stage 31 — Release 2 report: Tier 3a mechanistic validation

Written 2026-10-23 after the run (zero QM in this report).

**Status.** Release 2 is complete. All 27 frozen Tier-3a units ran to DONE. Nothing failed, was retried, was skipped or was NOT_RUN_BUDGET. Tier 3b was not launched, and no QM is running.

**Data.**
- `run/release2/RELEASE2_RESULTS.json` from `release2.evaluate`;
- `run/release2/RELEASE2_REPORT.json` from `tools/report_r2.py`.

**Rules.** `RELEASE2_EXECUTION.md`, hash-frozen before the run in `freeze/FREEZE_SHA256_R2.json`.

**Frame.** Parent frame: Ref = family parent, c_ref = c0.
- Group 1: s_B = −5.3034 kJ mol⁻¹ deg⁻¹, τ = −6.66.
- Group 2: s_B = −145.66 kJ mol⁻¹ Å⁻¹, τ = −3.218.
- Energies are in kJ/mol at L_E (B3LYP-D3(BJ)/aug-cc-pVDZ // L_geo).

**No candidate is certified E1 in this release.** Tier 3a cannot certify: V3 (PBE0), V5, V6 and V7 belong to Tier 3b. The best attainable verdict here is E1_NOT_DETERMINABLE.

---

## 1. Counterfactual results

| | T01 | T02 | T03 | T06 (control) | Q06 (control) |
|---|---|---|---|---|---|
| Role | hypothesis, provisional E1 | hypothesis, provisional E1 (thin) | hypothesis, E2 candidate | chemistry control | chemistry control ⚠ rotamer |
| Δc (certification neutral) | +3.140° | +1.365° | +1.846° | +0.733° | +0.0063 Å |
| ρ | 1.226 | 0.533 | 0.721 | 0.286 | 0.146 |
| **A_pred** (ISR, s_B·Δc) | **−16.65** | **−7.24** | **−9.79** | **−3.89** | **−0.92** |
| Frozen pre-QM A_pred | −16.49 | −8.97 to −7.26 | −9.76 | −3.96 | — |
| **A measured** (B3LYP) | **−17.18** | **−7.59** | **−10.05** | −3.77 ‡ | **−0.96** |
| A measured (PBE0) | −17.35 | −7.65 | −10.15 | −3.78 ‡ | −0.99 |
| u_meth(A) = \|A − A_PBE0\| | 0.16 | 0.06 | 0.10 | 0.01 | 0.03 |
| A − A_pred (relative) | −0.53 (+3.2 %) | −0.35 (+4.8 %) | −0.26 (+2.7 %) | +0.12 (−3.0 %) ‡ | −0.04 (+4.8 %) |
| AGREE band, max(1, 0.25\|A_pred\|) | −20.81 to −12.49 | −9.05 to −5.43 | −12.24 to −7.34 | −4.89 to −2.89 | −1.92 to +0.08 |
| Effective slope A/Δc (vs s_B) | −5.47 | −5.56 | −5.45 | −5.14 ‡ | −152.6 (vs −145.7) |
| **N** (net, Tier 2) | **−22.91** | **−13.42** | **−23.37** | −15.46 | +43.56 ⚠ |
| **C** (fixed-actuator chemistry) | −5.53 | −4.70 | −12.67 | −15.33 ‡ | +46.04 |
| **R** (cation relaxation) | −0.20 | −1.13 | −0.65 | +3.65 ‡ | −1.52 |
| rest = N − A | −5.73 | −5.83 | −13.32 | −11.69 ‡ | +44.52 |
| **γ = A/N** (geometric share) | **0.750** | **0.565** | **0.430** | 0.244 ‡ | −0.022 |
| γ method interval, (A ± u_meth)/N | 0.743–0.757 | 0.561–0.570 | 0.426–0.434 | 0.243–0.245 ‡ | −0.023 to −0.021 |
| Frozen γ_pred (additive / L21 common mode) | 0.893 / 0.747 | — | 0.515 / 0.433 | 0.275 | "not E1" |
| Decomposition determinate | yes | yes | yes | **no** (see §3) | yes |
| Identity A + C + R − N | < 1e-9 | < 1e-9 | < 1e-9 | < 1e-9 | < 1e-9 |

‡ T06 values are measured but **formally indeterminate** under the frozen consistency rule (§3). They are reported, but they do not count in H_A or in any gate.

**Physical-consistency detail** (all frozen checks; Q06 included):
- Clamps held to ≤ 2.2 × 10⁻⁴ ° (tolerance 0.01°) and ≤ 5 × 10⁻⁶ Å (tolerance 10⁻⁴ Å).
- Clamp costs X − rel are positive at every site:
  - T01: 11.39 / 3.55;
  - T02: 12.39 / 3.64;
  - T03: 11.76 / 3.48;
  - T06: 8.63 / 4.64;
  - Q06: 1.88 / 2.32.
- Relaxed, self-clamped and counterfactual cations share one conformer family at every site in every candidate.
- **Unit states.** All 27 units are L_geo-stable (internal and external), with graph preserved and the proton on the declared N. L_E converged with gaps of 3.96–6.07 eV, in core at 48000 MB.

## 2. Agreement between prediction and measurement (H_A)

**Accuracy.**
- In every counterfactual, A lies inside the frozen AGREE band, within 2.7–4.8 % of A_pred.
- In T01, T02 and T03 the measured A is slightly *larger* in magnitude than A_pred, by 0.26–0.53 kJ/mol. The effective slopes, −5.45 to −5.56, exceed s_B = −5.30 by 3–5 %.
- B3LYP and PBE0 give the same A to within 0.01–0.17 kJ/mol.

| Family | Determinate counterfactuals | AGREE | q2 DISAGREE | Reading (frozen §7) |
|---|---|---|---|---|
| G1 (triazine) | T01, T02, T03 | 3 | 0 | **H_A SUPPORTED** (sensitivity reading, "not AGREE" counted as disagreement: also SUPPORTED) |
| G2 (pyrimidine) | Q06 | 1 (q2 NOT_RESOLVED: \|A\| < 1) | 0 | **NOT_ASSESSABLE** (fewer than 2 counterfactuals, by construction) |

T06 (indeterminate) is excluded from the count. Its measured A would also AGREE, but it is not used.

## 3. Controls

**T06 (3-OMe; chemistry control; predicted E2, γ ≈ 0.27).**
- **Outcome: NOT_E1 (FAIL)** because V1 fails (ρ = 0.286 < 0.5). The Tier-3a gate stops, on a decomposition INDETERMINATE.
- **The failed check** is `cf_neutral_strain_nonneg`: E(CFN_T06_s1) − E(T2N_T06) = **−0.069 kJ/mol at L_E**, against the frozen floor of −u_num = −0.05.
- **Diagnosis** (read-only):
  - The clamped neutral is the same conformer family as the kept neutral (6@2:syn-1).
  - Its L_geo strain is +0.128 kJ/mol, which is positive as expected for a 0.73° clamp.
  - Only the aug-cc-pVDZ single point on the clamped L_geo geometry lies 0.069 kJ/mol below the relaxed one: a level-mismatch effect at a very small displacement.
- The frozen rule is applied unchanged, and nothing is reclassified.
- Read **informally**, the measured T06 values match the control's prediction: A −3.77 vs A_pred −3.89, γ 0.244 vs γ_pred 0.275, and C −15.3 carrying the target effect.

**Q06 (4-OMe; chemistry control; frozen conformer provenance; flag CONFORMER_SAMPLING_INCOMPLETE carried).**
- **Outcome: NOT_E1 (FAIL).** V1 (ρ 0.146), V2, V3 (N opposite to the target) and V4 (γ −0.022) all fail.
- The decomposition is determinate. The syn-OMe conformer (6@3:syn-2) was kept in all six cation species, so the Tier-3a block did not leave the frozen conformer family.
- **The rotamer penalty sits almost entirely in C** (+46.0): the fixed-actuator cations at c0 still carry the methyl eclipsed with N3–H. The geometric term is tiny and as predicted: A −0.96 vs A_pred −0.92, inside the band, but |A| < 1, so not resolved.
- The preregistered anti-OMe sensitivity (`RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md`) was **not run**. The frozen Q06 result is unchanged and stays primary.

**Specificity.** No control passes V1 or V4, so there is no control E1 and no specificity warning. Expansion criterion (c), that the controls behave, holds.

## 4. Tier-3a gate and eligibility for further certification

| ID | Gate (determinate and V4) | Frozen verdict at 3a | Failed / unperformed | Eligible for further certification |
|---|---|---|---|---|
| **T01** | CONTINUE (γ 0.750) | E1_NOT_DETERMINABLE | — / V2*, V3, V5, V6, V7 | **yes** |
| **T02** | CONTINUE (γ 0.565; A must be ≤ −6.71, measured −7.59: margin 0.88 kJ/mol) | E1_NOT_DETERMINABLE | — / V2*, V3, V5, V6, V7 | **yes (thin)** |
| T03 | STOP: V4 FAIL (γ 0.430 < 0.5) | NOT_E1 (FAIL) | V4 | no; mechanistically an **E2** |
| T06 | STOP: decomposition INDETERMINATE | NOT_E1 (FAIL) | V1 | no (control) |
| Q06 | STOP: V4 FAIL | NOT_E1 (FAIL) | V1, V2, V3, V4 | no (control) |

\* V2 is UNPERFORMED only because u_num (from the replica) is a Tier-3b measurement. Its AGREE and resolved clauses already hold for T01 and T02.

**Still open for T01 and T02** (Tier 3b; not run):
- V3: N with PBE0 single points of the relaxed cations, and the RESOLVED rule;
- V5: method agreement on N and A;
- V6: thermal free-energy sign and magnitude across 250–400 K, plus qRRHO;
- V7: Hessian-verified minima and a replica within 0.05 kJ/mol.

**T02 margins remain thin** on V1 (ρ 0.533 against 0.5) and V4 (γ 0.565 against 0.5).

## 5. Negative findings

1. **T03 is not an E1.** Its geometric share is 0.430, so the target is met mainly by fixed-actuator chemistry (C −12.67, consistent with the cooperative dihydrofuro chemistry anticipated in the frozen prediction note). The frozen prediction placed T03 on the E1/E2 boundary, at 0.515 additive and 0.433 with the L21 common-mode term; the common-mode variant matched within 0.003. The E2 outcome is preserved, not re-labelled.
2. **No certified E1 exists yet.** Primary validation (protocol §4.3) is still undecided.
3. **T06's decomposition is formally indeterminate** because of a −0.069 kJ/mol level effect (§3). That leaves G1 H_A resting on the three hypothesis counterfactuals.
4. **Group 2 adds no mechanistic validation.** Its only counterfactual (Q06) is unresolved in A, and no Group-2 candidate met the target at Tier 2. Cross-family generalisation remains **not demonstrated**.
5. **The measured A is systematically 3–5 % larger in magnitude than A_pred** in the triazines. This is small, but it has the same sign in all three hypothesis molecules.

## 6. Remaining uncertainties

- **u_num.** It is not measured in Tier 3a (the replica is Tier 3b). Only the 0.05 kJ/mol floor is used. The method spread on A is 0.01–0.17 kJ/mol.
- **Not yet measured.** Thermal corrections, verified minima (Hessians) and N_PBE0 all belong to Tier 3b.
- **Frozen δ_s(parent) = −3.44 for the triazine** is a rounded constant. It enters C and R, but not A, γ or N.
- **The decomposition check compares L_E energies on L_geo geometries.** At sub-degree clamps it can fail by a few hundredths of a kJ/mol for reasons unrelated to chemistry (T06). This is recorded as a limitation of the frozen check form. No rule was changed.
- **Q06's magnitudes (N, C) reflect the syn-OMe rotamer constraint** of the frozen window. The sensitivity protocol is preregistered and awaits your decision.

## 7. Computational cost and operations

| Block | Units | Allocated core-h | CPU core-h | Guard UB | Frozen-model central / high |
|---|---|---|---|---|---|
| T01 | 5 | 5.087 | 4.858 | 9.20 | 7.08 / 8.70 |
| T02 | 6 | 7.664 | 7.335 | 16.85 | 8.43 / 10.35 |
| T03 | 5 | 9.277 | 8.826 | 25.63 | 8.43 / 10.35 |
| T06 | 6 | 4.057 | 3.792 | 7.53 | 3.73 / 4.79 |
| Q06 | 5 | 1.160 | 1.050 | 2.26 | 1.17 / 1.51 |
| **Release 2** | **27** | **27.244** | **25.860** | 61.48 | 28.8 / 35.7 |

**Authorisation.** 27.244 of the 52.0 ceiling and the 51.5 threshold were used, a margin of 24.3. The Release-1 measured-rate projection was 33.3 central and 49.0 high. Cumulative Stage-31 QM: 65.895 + 27.244 = **93.139** allocated core-h.

**Time.** 22:52:04 to 02:17:49, 3.43 h on 2 lanes × 4 threads. CPU/wall was 3.62–3.85 in every unit.

**Guard.**
- All five blocks were admitted. T03 was admitted at 23:05 once T01's first units finished.
- T06 was admitted at 00:04 with commitments of 43.42 + 7.53 = 50.95, just under 51.5. While T03's units were outstanding, the guard was close to binding; a refusal there would only have meant waiting.
- The largest actual/UB was 0.75 (CS_T06_N2). Every step count stayed within its bound: the maximum was 27 against 45 (T02 N2, seed s2), and T03 was 20–23 against 78.
- No waits, adoptions, charges, terminations or watchdog events.

**Power and sleep.**
- The machine was on AC with the lid open throughout. Power was AC at the start and end of every unit.
- There were no power waits and no sleep events from the live detector. The corrected pmset parse shows no sleep interval during the run, so the sleep-overlap charge is 0.

**Memory.** Peak RSS was 37.2 GB per unit and 61.0 GB for both, with no swap in 411 samples.

## 8. Verification

| Check | Result |
|---|---|
| Before QM: `tools/preflight_r2.py pre` | **16/16 PASS** |
| R1 report scripts reproduce `RELEASE1_REPORT.json` | yes |
| Corrected parser reproduces R1 sleep figures (3.226 core-h) | yes |
| R1 headline numbers recomputed | yes |
| Freeze chain (89 files, 4 manifests) | matches |
| `integrity31` | PASS |
| Regression / dry-run / Release-2 suites | 39/39, 58/58, 42/42 |
| After QM: `tools/preflight_r2.py post` | **PASS** |
| Freeze chain still matches | yes |
| `integrity31` (Stages 0–30 unchanged) | PASS |
| `run/pilot` byte-identical to its pre-run snapshot | yes |

The Release-1 ledger was not modified. Its sleep correction is documented separately in `RELEASE1_SLEEP_ACCOUNTING_CORRECTION.md`.

## 9. Summary for review

- **H_A (Group 1) is SUPPORTED.** The ISR-predicted geometric contribution agrees with the independently measured counterfactual A in all three determinate triazine counterfactuals, within 0.26–0.53 kJ/mol (≤ 5 %).
- **Eligible for further certification: T01 and T02.** Both pass the Tier-3a gate, with γ = 0.750 and 0.565.
- **T03 is an E2:** γ = 0.430, as the common-mode prediction anticipated.
- **The controls behave.** Neither is an E1. T06 is formally indeterminate; Q06's effect is chemistry plus rotamer, not geometry.
- **Expansion criteria** (protocol §7):
  - (a) a certified E1: not yet assessable;
  - (b) H_A AGREE in ≥ 2 with no DISAGREE majority: met in G1;
  - (c) controls behave: met.

**Stopped for scientific review.** Tier 3b, the Q06 sensitivity, and anything beyond them need your separate decision and budget.
