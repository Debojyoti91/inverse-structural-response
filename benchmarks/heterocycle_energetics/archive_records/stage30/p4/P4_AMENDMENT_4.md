# Stage 30 P4 — Amendment 4: L21 N1H⁺ conformational validation (written before any QM)

2026-10-22.

**Your release**
- 6.0 new allocated core-h. The cumulative P4 ceiling becomes **45.10**, which includes the 35.308 already spent.
- Strict reservation **44.60**. Headroom at the start is **9.29** core-h: the 6.0 new plus 3.79 left unused under the Option-3 ceiling. That is the reading of your explicit cumulative threshold.
- The planned central spend is ≤ 6.0 in every branch except "lower", which is the only branch that can use the carried-over 3.79 (§4).

**Preserved, unchanged:**
- all completed units;
- `P4_AMENDMENT_1–3.md`;
- `run/P4_RESULTS.json` (sha 905c1d59…) and `run/P4_OPTION3_RESULTS.json`;
- the frozen code `p4.py` and `p4_option3.py`.

The **frozen Option-3 verdict, E1 (PASS), stays the historical result.** This release reports a revised conclusion separately.

**New units use new uids (CV…).** The frozen selector `p4.kept_cation` reads only T2_* units, so re-running any frozen report reproduces the historical numbers exactly.

New code: `code/p4_conf.py` and `code/p4_conf_tests.py` (18/18 no-QM tests pass, `run/NOQM_TESTS_CONF.json`), hash-frozen with this file in `freeze/FREEZE_SHA256_A4.json`.

## 1. The untested conformer

| Species | tBu rotamer (N2–C3–Cq–C_Me) | Status |
|---|---|---|
| L21 neutral | syn-N2 (kept, 0.5°) and syn-N4 (+1.73 kJ/mol, 179.6°) | both run (T1) |
| L21 N2H⁺ | syn-N2. The syn-N4 start (T2_L21_N2_s2) rotated to syn-N2 (ΔE 0.003) | both tested |
| L21 N1H⁺ | syn-N2 (T2_L21_N1_s1, E_LE −554.8121388 Eh) | **syn-N4 never started** |
| CS/CF N1H⁺ (clamped) | syn-N2 only | |

**Why syn-N4 is the only symmetry-distinct alternative**
- The tBu group is locally C₃. Rotating it by 60° alternates the in-plane methyl between the N2 side (dihedral 0°) and the N4 side (180°); 120° rotations are identical. The 30°/90° eclipsed forms are rotational saddles, not minima.
- The 5-ring envelope flip is the mirror image through the ring plane (the in-plane-methyl tBu is mirror-symmetric), so it is isoenergetic.
- Both rotamers therefore have the same degeneracy (3 × 2), and **no symmetry-number correction applies** to their populations.

## 2. Units (same levels and code paths as P4)

All units use L_geo B3LYP-D3(BJ)/def2-SVP (geomeTRIC), L_E B3LYP-D3(BJ)/aug-cc-pVDZ and L_M PBE0-D3(BJ)/aug-cc-pVDZ. The optimisation units run the frozen `p4.run_unit`; only the input is supplied by the new code.

| uid | What | Start | Clamp |
|---|---|---|---|
| **CV_L21_N1_synN4** | Relaxed N1H⁺ syn-N4. Includes stability, the L_E SP and the L_M SP | `attach(T1_L21_s1 opt, N1, "H")`: the syn-N4 neutral plus a proton on N1, by the Stage-27/P2 rule. This is the T2_L21_N2_s2 rule applied to N1 | none |
| CVS_L21_N1_synN4 | Self-clamp analogue of CS_L21_N1 (conditional) | same start | θ_X = 120.105721° (the kept L21 neutral, unchanged definition) |
| CVF_L21_N1_synN4 | θ₀-clamp analogue of CF_L21_N1 (conditional) | same start, a recorded deviation: the frozen CF chain seeds from the CF neutral, which is syn-N2. The endpoint is the clamped local minimum, so the seed affects only the step count | θ₀ = 118.414955° |
| CVH_L21_N1_synN4 | L_geo Hessian and thermochemistry of the CV geometry (conditional). Verbatim `p4.hessian_thermo`, VERIFIED_MINIMUM rule (no imaginary mode > 30i) | | |

## 3. Classification of CV (fixed now)

**State checks** (P2/P4): L_geo internal and RKS→UKS stability, L_E gap ≥ 1 eV, graph preserved, proton on N1 (d ≤ 1.10 Å and nearest), planarity ≤ 0.10 Å, converged optimisation.
- A failed check or technical failure means **UNRESOLVED** (no retry).

**Energy difference:** ΔE = E_LE(CV) − E_LE(T2_L21_N1_s1), with u_num = 0.05 kJ/mol.

| Class | Condition |
|---|---|
| **CONVERGED_TO_ORIGINAL** | final rotamer syn-N2 and \|ΔE\| ≤ 0.05 |
| **DISTINCT_LOWER** | not CONVERGED_TO_ORIGINAL, and ΔE < −0.05 |
| **DISTINCT_HIGHER** | not CONVERGED_TO_ORIGINAL, and ΔE > +0.05 |
| **DISTINCT_DEGENERATE** | syn-N4 and \|ΔE\| ≤ 0.05; handled like a competitive DISTINCT_HIGHER |
| **Competitive** | ΔE ≤ RT ln 10 = **5.71 kJ/mol** at 298.15 K, i.e. population ≥ about 9 %. This is the Stage-28 anchor |

## 4. Branches and priority (strict reservation applies to every launch)

| CV class | Then |
|---|---|
| CONVERGED_TO_ORIGINAL | stop. No further QM |
| DISTINCT_HIGHER, ΔE > 5.71 | stop. Not competitive |
| DISTINCT_HIGHER or DEGENERATE, ΔE ≤ 5.71 | (1) CVH. (2) CVS + CVF, all-or-nothing, only if CVH is VERIFIED_MINIMUM and ΔG₂₉₈(CV − T2_L21_N1_s1) ≤ 5.71, giving the population-weighted A |
| **DISTINCT_LOWER** | (1) CVS + CVF, all-or-nothing, because A must be recomputed for the new lowest N1H⁺. (2) CVH (minimum, V6) |

CVS and CVF are launched as a pair only if spent + both projections ≤ 44.60. A pair that does not fit is NOT_RUN_BUDGET, with no partial run.

## 5. Conformer-consistent re-evaluation (fixed now; zero QM)

**Lowest-conformer rule** (the frozen "everything else relaxed" definition):
- At each constraint (relaxed, θ_X, θ₀), E(L21H1⁺) = the minimum over the N1H⁺ rotamers computed at that constraint.
- N2H⁺ is unchanged: its syn-N4 start does not persist.
- Then δ′_rel, δ′_s(X; θ_X), δ′_s(CF; θ₀), N′, A′, C′, R′ and γ′ follow from the frozen formulas, with frozen δ(tz), δ_s(tz; θ₀) = −3.44, A_pred and s_B.
- If a clamped syn-N4 energy is missing where the relaxed syn-N4 is lowest, A′ is **NOT DETERMINED**.

**Revised conclusion** (separate from the historical verdict):

| Case | Revised conclusion |
|---|---|
| Relaxed lowest N1H⁺ unchanged (CONVERGED or HIGHER) | N, A, C, R, γ are unchanged by construction: **E1 conclusion conformationally validated** for this degree of freedom. If a clamped syn-N4 (CVS/CVF) ran and is lower at its clamp, A′ is recomputed by the rule above. γ′ < 0.5 would then be reported as NOT_E1 under reassessment |
| DISTINCT_LOWER | The V1–V7 rules are re-applied with the new N1H⁺ (V1, V7 replica on N2H⁺ and parent data unchanged): V2 (A′ AGREE + RESOLVED with PBE0 A′); V3 (N′ ≤ τ + RESOLVED; PBE0 N′ from the CV L_M and PB_L21_N2); V4 (γ′ ≥ 0.5); V5; V6 (with CVH); V7 (CV, CVS, CVF states; CVH minimum) |

Outcomes in the DISTINCT_LOWER case:
- **REVISED_E1_PASS:** all performed and passed.
- **REVISED_NOT_E1:** any performed criterion fails.
- **E1_UNRESOLVED_UNDER_CONFORMATIONAL_REASSESSMENT:** anything required is unperformed (budget, failure, missing clamp).

**Population sensitivity** (reported only, never a verdict):
- Two-rotamer Boltzmann averages at 298.15 K: G_eff = −RT ln Σ exp(−G_i/RT), with equal degeneracies.
- Applied to the relaxed N1H⁺, giving the populated N, with E_el, and also with G₂₉₈ if CVH ran.
- Applied to each clamp where both rotamers exist, giving the populated A and γ.

## 6. Cost projection (measured P4 L21 unit costs; zero QM; `run/CONF_PROJECTION.json`)

| Unit | Central | High | Measured analogue used |
|---|---|---|---|
| CV (opt + stab + 2 SPs) | 2.32 | 3.56 | T2_L21_N1_s1 (17 steps) + PB SP; high = the 36-step rotating T2_L21_N2_s2 + SP |
| CVS | 1.98 | 2.51 | CS_L21_N1 (11 steps); high +9 steps at 52.3 s |
| CVF | 2.15 | 2.67 | CF_L21_N1; high +9 steps |
| CVH | 1.65 | 2.08 | HS_L21_N1 (central), HS_L21_N2 (high) |

| Branch | New spend, central | New spend, high | Cumulative central |
|---|---|---|---|
| CONVERGED or not competitive | 2.32 | 3.56 | 37.63 |
| HIGHER, competitive (CVH, then the pair) | 3.97 → 8.11 | 5.64 → 10.82 | 39.28 → 43.42 |
| LOWER (pair, then CVH) | 6.45 → 8.11 | 8.74 → 10.82 | 41.76 → 43.42 |

- In the high case of a 3-unit branch, CVH (or the pair) may not fit under 44.60. It is then NOT_RUN_BUDGET, and the relevant item is reported as unresolved.
- Projections are multiplied by the running median measured/projected ratio of completed units in this release.

## 7. Execution and stop

- 2 lanes × 4 threads.
- No launch without AC power. The driver runs under `caffeinate -i -m -s`.
- After the run: `pmset` sleep check, read-only integrity check, and checks of the A1–A3 freezes.
- **Stop after this validation.** No L23, no matched-frame study, no scaffold search, no further certification.
