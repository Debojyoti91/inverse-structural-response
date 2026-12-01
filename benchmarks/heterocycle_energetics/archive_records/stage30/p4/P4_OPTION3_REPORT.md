# Stage 30 P4: Option 3 report (L21 counterfactual and certification)

2026-10-22.

**Rules:** `P4_AMENDMENT_3.md`, frozen with `code/p4_option3.py` and 18/18 no-QM tests in `freeze/FREEZE_SHA256_A3.json` before any Option-3 QM. Amendments 1–2 are unchanged.

**Records**
- `run/P4_OPTION3_RESULTS.json`: the Amendment-3 report layer, zero QM.
- `run/P4_OPTION3_BASE.json`: the frozen `p4.py report`, redirected.
- `run/PLAN_OPTION3.json`, `run/ledger.jsonl` and `run/units/{CS,CF,PB,HP,RP}_*/result.json`.

`run/P4_RESULTS.json` (the Option-2 report) is unchanged: sha256 905c1d59….

## 0. Summary

| | Result |
|---|---|
| Measured geometric term A_par | **−9.33 kJ/mol**, against the frozen prediction −8.97 (difference −0.36, 4 %). V2 **AGREE** and **RESOLVED** |
| Geometric share γ = A_par/N_par | **0.540** (54.0 % of −17.28). V4 **PASS**; the threshold \|A\| ≥ 8.64 is cleared by **0.69 kJ/mol** |
| Fixed-angle chemistry C_par | **−7.58 kJ/mol** (43.9 %) |
| Cation relaxation R_par | **−0.37 kJ/mol** (2.2 %) |
| PBE0 | A −9.41, C −7.75, R −0.64, N −17.80, γ **0.529**. V5 **PASS** |
| Numerical replica | ΔE = 0.0033 kJ/mol, Δθ = 0.0007°. u_num stays at the 0.05 floor. V7 replica **PASS** |
| Thermochemistry | ΔδG₂₉₈ −16.78; sign negative at 250–400 K and under qRRHO (−16.82). V6 **PASS** |
| **Frozen E1 verdict** | **E1 (PASS)**: V1–V7 all performed and passed (Amendment-3 report layer). Details in §6 |
| Frozen `p4.py report` verdict | E1_NOT_DETERMINABLE, with V6 its only unperformed item. That code hard-codes V6 as incomplete because it cannot read parent frequencies; Amendment 3 was written to close exactly that gap. Every other criterion is identical in both reports |
| Cost | Option 3: **12.210 allocated core-h** (CPU 11.78). P4 total **35.308 of 39.10**. Largest committed value 35.64, under the 38.60 reservation |

**Read the verdict with its margins** (§6):
- γ passes by 0.04 (B3LYP) and 0.03 (PBE0).
- N_par lies 0.65 kJ/mol inside the screening-flag window.
- The result is one molecule, in the parent frame only, with known conformer gaps.

## 1. Measured geometric contribution vs the frozen prediction

| | Value (kJ/mol) |
|---|---|
| δ_s(L21; θ_L21 = 120.1057°): self-clamped cations | −20.345 |
| δ_s(CF; θ₀ = 118.4150°): same composition, angle at θ₀ | −11.017 |
| **A_par = difference** | **−9.329** |
| A_pred = s_B·Δθ_par (frozen) | −8.967 |
| V2 band | [−11.209, −6.725]: **AGREE**, 1.88 inside the nearer edge |
| A_PBE0 | −9.409 (u_meth 0.08). RESOLVED: all clauses met |

**H_A (transfer of the parent response coefficient s_B to a new composition) holds**, to 4 %.
- This is its second test, after P5 vs M (2 %), and the first on a C3-substituted composition.
- The effective slope is A/Δθ = −5.52 kJ/mol/°, against s_B = −5.30.

## 2. Geometric share of the −17.28 kJ/mol net effect

| | B3LYP | PBE0 |
|---|---|---|
| N_par | −17.279 | −17.799 |
| A_par | −9.329 | −9.409 |
| **γ** | **0.540** | **0.529** |
| V4 (γ ≥ 0.5) | **PASS**. Margin 0.69 kJ/mol (≥ 3u_num = 0.15) | PASS |

Your threshold of 8.64 kJ/mol is met: \|A\| = 9.33. The prospective estimate was 51.9 %; the measured share is **54.0 %**.

## 3. Chemistry and relaxation contributions (all separately identified)

**Exact decomposition:** N = A + C + R = −9.329 − 7.577 − 0.373 = **−17.279**, matching the measured N_par to 10⁻¹⁰.

| Term | B3LYP | PBE0 | Meaning |
|---|---|---|---|
| A_par | −9.33 | −9.41 | Angle change θ₀ → θ_L21 at fixed L21 composition |
| C_par | **−7.58** | −7.75 | L21 vs parent with both clamped at θ₀: the electronic substituent effect of the tBu and the fused ring |
| R_par | −0.37 | −0.64 | Change in the cation angle-relaxation bracket: L21 −8.01 vs parent −7.63 |

**Auxiliary values**
- With the unrounded parent constant δ_s(tz; θ₀) = −3.4429 instead of the frozen −3.44, C becomes −7.574 and R −0.376. A is unaffected.
- CF neutral strain: +0.44 kJ/mol (the cost of clamping L21's angle back to θ₀).
- Self-clamp cost relative to the relaxed cations: N1H⁺ +3.79, N2H⁺ +11.80 kJ/mol. The N2H⁺ cation relaxes to 126.6°.

**Validity of the decomposition (gate DETERMINATE)**
- All 5 units passed the state checks: internal and RKS→UKS stable, gaps 4.36–4.71 eV, graph preserved, N–H 1.020–1.025 Å on the declared site, planarity ≤ 0.003 Å.
- Each unit took 11 optimisation steps.
- Every clamp was held to ≤ 0.0001°.
- All units stayed in the syn-N2 tBu rotamer, so there is no conformer mixing.

**Comparison with the Option-2 estimate.** That estimate was rest_est = N − A_pred = −8.31; the measured C + R is −7.95. The non-geometric part is almost entirely fixed-angle chemistry (C). Cation relaxation is negligible.

**Matched frame (L21 − L23), separate and not part of E1**
- N_ref = −3.41 (measured), A_pred,ref = −5.32 (estimate).
- A measured matched-frame A was not obtained: the matched clamp set is Option 4.
- So, with tBu present, the annulation lever alone is still only an estimate. In the parent frame, both levers (tBu ipso + annulation) are credited as geometry, as the frozen E1 definition specifies.

## 4. PBE0 and numerical robustness

**Method**
- PBE0 single points on the relaxed L21 cations: N_PBE0 = −17.80, u_meth 0.52.
- V3 RESOLVED: all clauses met. V5: N agrees (0.52 ≤ 4.32); A agrees (0.08 ≤ 2.33).
- The PBE0 decomposition keeps the same pattern: γ 0.529, C −7.75, R −0.64.

**Numerics**
- The replica, RP_L21_N2, started from a seeded ±0.05 Å perturbation (17 steps). It returned to the same minimum: ΔE 0.0033 kJ/mol, Δθ 0.0007°, syn-N2, state OK.
- Strict V7 reading (≤ 0.05 kJ/mol) **met**; u_num = 0.05 (floor).
- **Limitation:** the replica tests reconvergence from the kept minimum's basin. It does not search other conformers.

## 5. Thermal and conformational checks

**Parent Hessians** (HP_tzH1, HP_tzH2, new in this release)
- Both VERIFIED_MINIMUM.
- They reproduce the stored Stage-27 G_corr(298.15) to 8 × 10⁻⁶ and 5 × 10⁻⁵ kJ/mol, so the parent reproduction check passes.

**ΔδG(N2−N1) vs parent** (kJ/mol; N_el = −17.28)

| T (K) | 250 | 298.15 | 350 | 400 |
|---|---|---|---|---|
| RRHO | −16.85 | −16.78 | −16.70 | −16.62 |
| qRRHO (descriptive except 298) | −16.89 | **−16.82** | −16.75 | −16.69 |

V6 clauses:
- sign: **met**;
- \|ΔδG₂₉₈\| ≥ 8.64: **met**;
- sign at all four T: **met**;
- qRRHO sign at 298.15 K: **met**.

**V6 PASS.**

**Soft modes.** The L21 cations have lowest modes of 40.6 and 41.1 cm⁻¹ (tBu/ring torsions).
- Under qRRHO (ω₀ = 100 cm⁻¹) each L21 cation shifts by about +2.7 kJ/mol. The shifts are almost equal for N1H⁺ and N2H⁺, so the differential is −0.05.
- The parent has no mode below 288 cm⁻¹ (qRRHO shift < 0.01).
- The thermal correction moves N by only +0.50 at 298 K. Low-frequency treatment does not threaten the sign or the magnitude.

**Conformers**
- Every species is the lowest of the declared starts (frozen V7).
- The C and replica units all stayed syn-N2.
- What was **not** sampled is listed in §7.

## 6. Exact frozen E1 verdict

| Criterion | Result |
|---|---|
| V1 ρ_par ≥ 0.5 | **PASS** (0.660) |
| V2 A_par AGREE + RESOLVED | **PASS** |
| V3 N_par ≤ −6.66 + RESOLVED | **PASS** |
| V4 γ ≥ 0.5 | **PASS** (0.540) |
| V5 PBE0 agreement (N and A) | **PASS** |
| V6 thermochemistry | **PASS** |
| V7 states, minima (3/3), conformers (declared), replica | **PASS** |

**Frozen verdict: E1 (PASS), GEOMETRY_MEDIATED_FUNCTIONAL_CONTROL** (benchmark §3.2). This is the first Stage-30 E1; P2 had 0/19.

**How the verdict is reached**
- The frozen `p4.py report` gives E1_NOT_DETERMINABLE only because its V6 is hard-wired as unperformable: `"V6": False`, with no parent frequencies.
- Amendment 3 fixed, before data, how V6 is evaluated with the recomputed parent Hessians. It also applied two stricter readings of frozen rules: V2 RESOLVED and the V7 replica ≤ 0.05.
- Both readings passed, so neither changed the outcome.

**Margin qualifier (Amendment 3 §4): robust**
- V4: margin 0.69 ≥ 0.15, and PBE0 also passes.
- V2: 1.88 inside the band, and A_PBE0 is also inside.

Thin margins remain, though:
- γ exceeds 0.5 by 0.040 (B3LYP) and 0.029 (PBE0).
- N_par is 0.65 kJ/mol inside the screening-flag window.
- Effects outside the frozen error model could move γ across 0.5, notably the unsampled conformers (§7). At fixed A, γ drops below 0.5 if N becomes 1.38 kJ/mol more N2-favouring (N < −18.66), or if A shrinks by 0.69.
- A lower-lying N1H⁺ rotamer would push N the other way (less negative). Its effect on A is unknown, because the clamped units would also change.

## 7. Incomplete certification items (outside the frozen mandatory set; none counted as passed)

1. **L21 N1H⁺ syn-N4 rotamer.** Never started: the protocol declared it only for N2H⁺. The rotamer gap is 1.7 kJ/mol in the neutrals and 7.66 kJ/mol in L23 N2H⁺. A lower N1H⁺ rotamer would change δ_rel, and the C/CF units would then need the same rotamer. **This is the most consequential open item.**
2. **L23 Hessians** (neutral, N1H⁺, N2H⁺). Not run; the L23 species are gradient-converged and state-checked but not verified minima. They affect only the matched frame.
3. **Matched-frame clamp set** (Option 4). Without it, the annulation lever's own geometric term with tBu present is an estimate.
4. **L02 syn-N2 component.** The functional additivity prediction (−13.68) mixed conformers, and the observed N is 3.6 kJ/mol more N2-favouring. The decomposition places that excess in C (chemistry), not in A.
5. **L23 ring-methyl phase** is fixed at the Stage-28 M optimum.
6. **Clamped species** (C units) are constrained stationary points. No minimum check applies to them, by design.

## 8. Costs

| Unit | Alloc core-h | Steps | CPU/wall |
|---|---|---|---|
| CS_L21_N1 | 1.984 | 11 | 3.86 |
| CS_L21_N2 | 1.995 | 11 | 3.86 |
| CF_L21_neutral | 1.400 | 11 | 3.86 |
| CF_L21_N1 | 2.149 | 11 | 3.86 |
| CF_L21_N2 | 2.143 | 11 | 3.86 |
| PB_L21_N1 | 0.432 | | 3.91 |
| PB_L21_N2 | 0.432 | | 3.92 |
| HP_tzH1 | 0.063 | | 3.48 |
| HP_tzH2 | 0.063 | | 3.48 |
| RP_L21_N2 | 1.550 | 17 | 3.86 |
| **Option 3** | **12.210** (CPU 11.78) | | |
| **P4 total** | **35.308** of 39.10 (CPU 33.81) | | |

**Against projection**
- The central projection was 13.84; actual came in 1.63 below it.
- The clamped units took 11 steps against 15 projected.
- PBE0 direct single points took 381–410 s, matching the B3LYP assumption.

**Execution**
- Driver ran 23:33:07–01:27:25, 2 lanes × 4 threads, under `caffeinate -i -m -s`.
- AC power throughout; `ac_waits` is empty.
- `pmset -g log` shows no sleep or wake event in the window, and the CPU/wall ratios show no inflation.

**Integrity**
- `tools/integrity_readonly.py verify`: **PASS** (Stages 0–29 unchanged).
- Freezes: A1 21/21; A2 15/16 and A3 8/9. In both, the only difference is the append-only `ledger.jsonl`, whose first 13 lines match the A3 hash.
- No completed unit was re-run.

## 9. Scientific reading (for review)

**What is established, under the frozen rules**
- L21 opens the actuator angle by 1.69°.
- At fixed composition, that opening alone accounts for −9.33 kJ/mol of N2 preference, as predicted from the parent response coefficient before measurement.
- This is 54 % of the net −17.28 kJ/mol, robust to PBE0, to numerical noise and to 250–400 K/qRRHO thermochemistry.
- By the pre-registered definition, this is **geometry-mediated functional control, not purely chemistry-driven.**

**What it is not**
- **Not geometry-dominated.** Fixed-angle chemistry contributes −7.58 kJ/mol (44 %). The functional additivity prediction missed by 3.6 kJ/mol, and that miss lies in C, not in A.
- **Not a reliable margin.** γ clears 0.5 by 0.03–0.04.
- **Not a general result.** It is one molecule, selected after the P2 screen by a pre-registered amendment, with the N1H⁺ rotamer unsampled.
- **Not an isolated annulation lever.** In the parent frame, the tBu ipso lever and the annulation lever are both credited as geometry. The annulation lever's own geometric term remains an estimate (matched frame not run).

**Implication.** The geometric prediction (H_A) transferred quantitatively. The non-geometric remainder did not. Inverse design here worked on the actuator, but the chemistry term was not forecast.

**Stopped here for scientific review. No further QM has been started**: no Option 4, no L23 Hessians, no N1H⁺ syn-N4, no L02, no other candidate.
