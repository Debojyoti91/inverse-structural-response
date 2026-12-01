# T02-ENS: alternative-conformer geometric decomposition of T02, execution proposal (Part C)

**Status: DRAFT PROPOSAL. NOT FROZEN, NOT APPROVED, NOT EXECUTED.** Written 2026-10-23, zero QM. Machine-readable unit list: `T02_ENSEMBLE_SPEC_DRAFT.json`.

**Label.** T02-ENS is a **separately labelled robustness experiment.**
- The frozen T02 verdict **E1 (PASS) for the kept lowest-energy conformer pair** (Release 3) is unchanged, whatever T02-ENS finds.
- T02-ENS never enters Stage-31 counts, H_A tallies, expansion criteria or any frozen classification.
- Before any QM, this protocol, its spec and its analysis code must be hash-frozen under a new manifest (`freeze/FREEZE_SHA256_T02ENS.json`) together with an approval file and a budget ceiling (the R2/R3 pattern).

## 1. Question

Does the geometric share γ ≥ 0.5 found for the kept T02 conformer pair hold across the C3-isopropyl rotamer ensemble? The ensemble consists of two families:
- **syn-N4** (label `6@2:syn-3`; methine toward N4): the kept neutral (Δθ +1.366°, ρ 0.533) and the kept N1H⁺;
- **syn-N2** (label `6@2:syn-1`; methine toward N2): the kept N2H⁺; the alternative neutral (+2.24 kJ/mol L_E, Δθ +1.684°, ρ 0.658) and the alternative N1H⁺ (+1.53).

The near-degenerate N2H⁺ rotamers (0.58 kJ/mol) are the reason the ensemble γ is undetermined.

## 2. What already exists (reused, never recomputed)

| Species | syn-N4 family | syn-N2 family |
|---|---|---|
| Neutral, relaxed | T1_T02_s1 → T2N_T02 (L_E, stability); HS_T02_neutral | T1_T02_s2 (L_geo only) + T1SP_T02_s2 (L_E) |
| N2H⁺ relaxed | T2_T02_N2_s1 (L_E) | T2_T02_N2_s2 (L_E) + PB_T02_N2 (L_M) + HS_T02_N2 + RP_T02_N2 |
| N1H⁺ relaxed | T2_T02_N1_s1 (L_E) + PB_T02_N1 + HS_T02_N1 | T2_T02_N1_s2 (L_E) |
| Neutral clamped at c₀ | CFN_T02_s1 | CFN_T02_s2 |
| N2H⁺ clamped at c₀ | — | CF_T02_N2 |
| N1H⁺ clamped at c₀ | CF_T02_N1 | — |
| N2H⁺ clamped at c_X | — | CS_T02_N2 (at 119.781°, the **kept syn-N4 neutral's** angle) |
| N1H⁺ clamped at c_X | CS_T02_N1 (119.781°) | — |

## 3. Decomposition conventions (declared before data)

### Primary: family-consistent decomposition (convention F)

For each rotamer family r, all five species come from family r. The clamp is that family's own relaxed-neutral actuator value c_X,r:
- c_X,syn-N4 = 119.781°;
- c_X,syn-N2 ≈ 120.099° (taken from the re-converged neutral of unit F0 below).

The decomposition is the frozen `decomp.decompose`, unchanged:

  A_r = δ_s(X_r; c_X,r) − δ_s(CF_r; c₀),  C_r = δ_s(CF_r; c₀) − δ_s(tz; c₀),  R_r = [δ_rel(X_r) − δ_s(X_r; c_X,r)] − [δ_rel(tz) − δ_s(tz; c₀)],  N_r = A_r + C_r + R_r (identity checked to 10⁻⁹).

Rationale: each rotamer family is a distinct structure whose own neutral geometry encodes its own actuator change, so prediction and measurement refer to the same object (A_pred,r = s_B·Δc_X,r).

### Secondary: fixed-clamp decomposition (convention K)

All cations are clamped at the kept neutral's angle (119.781°), as in the frozen T02 certification. Family-consistent pairs then isolate cation-rotamer effects at fixed geometry. This needs one extra unit (K1).

The frozen kept-pair decomposition (mixed families) is quoted unchanged as the reference row.

### Ensemble weighting (declared before data)

- **Conformer free energy:** G_r(T) = E_L_E,r + Gcorr_r(T) (RRHO at L_geo, unscaled frequencies, 1 atm, T = 250 / 298.15 / 350 / 400 K), over **distinct minima only** (`io.same_structure`, 2×10⁻³ Å).
  - Degeneracy g_r comes from the converged point group: g = 2 for a C₁ rotamer with a non-superimposable mirror partner, else 1; σ_rot = 1 (C₁/C_s).
  - qRRHO (`p4.qrrho_dG`) is a sensitivity.
- **Neutral-family weights** w_r = g_r exp(−G_r/RT) / Σ g exp(−G/RT), from the neutral rotamers. The actuator is a property of the neutral.
- **Ensemble functional effect (primary observable):** N_ens(G) = [G_ens(N2H⁺) − G_ens(N1H⁺)] − δG(tz), with G_ens(site) = −RT ln Σ_r g_r exp(−G_r/RT) over that site's distinct cation minima, and the parent δG from the frozen HP_tz units. Electronic analogue N_ens(E) is reported alongside (Release 3 already gives N_ens(E) = −13.80).
- **Ensemble geometric share (primary):** γ_ens = Σ_r w_r A_r / Σ_r w_r N_r, using convention F at 298.15 K. Linear weighting preserves A + C + R = N.
- **Secondary readings:**
  - per-family γ_r;
  - min_r γ_r over families with w_r ≥ 0.10;
  - γ_ens with target-site cation weights in place of neutral weights;
  - all of the above at PBE0 (L_M);
  - the 250–400 K range.

## 4. Units to run (new QM)

Each unit uses the frozen Stage-31 machinery and frozen levels: L_geo B3LYP-D3(BJ)/def2-SVP optimisation with geomeTRIC Stage-27 criteria, L_geo stability, L_E and L_M single points, `ISR31_MAXMEM_MB=48000`, 4 threads. Seeds follow the frozen conformer-consistency rule: a clamped cation is seeded from the neutral of its own family, with the proton attached by the frozen `attach_h`.

| Unit | Kind | Charge | Start (seed) | Clamp | Levels | Needed for | Est. alloc core-h (measured analogue) |
|---|---|---|---|---|---|---|---|
| **F0** T2N_T02_s2 | relaxed neutral re-convergence | 0 | T1_T02_s2 | — | stability, L_E, L_M | syn-N2 neutral state check; c_X,syn-N2; G | 0.65 (T2N_T02 0.54 + L_M) |
| **F1** CS_T02_N2_synN4 | clamped cation | +1 | T1_T02_s1 | 119.781° | stability, L_E, L_M | F: A_syn-N4 | 1.13 (CS_T02_N1, 12 steps) |
| **F2** CF_T02_N2_synN4 | clamped cation | +1 | CFN_T02_s1 | c₀ | stability, L_E, L_M | F: A, C (syn-N4) | 1.13 (CF_T02_N1) |
| **F3** CS_T02_N2_synN2 | clamped cation | +1 | F0 | c_X,syn-N2 | stability, L_E, L_M | F: A_syn-N2 | 1.78 (CS_T02_N2, 27 steps) |
| **F4** CS_T02_N1_synN2 | clamped cation | +1 | F0 | c_X,syn-N2 | stability, L_E, L_M | F: A_syn-N2 | 1.86 (T2_T02_N1_s2, 30 steps) |
| **F5** CF_T02_N1_synN2 | clamped cation | +1 | CFN_T02_s2 | c₀ | stability, L_E, L_M | F: A, C (syn-N2) | 1.75 (CF_T02_N2, 26 steps) |
| **K1** CS_T02_N1_synN2_K | clamped cation | +1 | T1_T02_s2 | 119.781° | stability, L_E, L_M | convention K only | 1.86 |
| **P1** PB_T02_N2_synN4 | L_M single point | +1 | T2_T02_N2_s1 | — | L_M | N_r and γ_r at PBE0 | 0.11 |
| **P2** PB_T02_N1_synN2 | L_M single point | +1 | T2_T02_N1_s2 | — | L_M | same | 0.10 |
| **H1** HS_T02_neutral_synN2 | Hessian | 0 | F0 | — | RRHO 250–400 K | w_r (G) | 1.30 |
| **H2** HS_T02_N2_synN4 | Hessian | +1 | T2_T02_N2_s1 | — | RRHO | G_ens(N2H⁺) | 1.43 |
| **H3** HS_T02_N1_synN2 | Hessian | +1 | T2_T02_N1_s2 | — | RRHO | G_ens(N1H⁺) | 1.43 |
| *R1 (optional)* RP_T02_N2_synN4 | replica (seeded ±0.05 Å) | +1 | T2_T02_N2_s1 | — | L_E | u_num for the near-degenerate N2H⁺ pair | 1.27 |

## 5. Cost estimate

| Block | Central | High (×1.3 steps) |
|---|---|---|
| Electronic decomposition, convention F (F0–F5, P1–P2) | 8.51 | 10.9 |
| Convention K (K1) | 1.86 | 2.4 |
| Free energies (H1–H3) | 4.16 | 4.6 |
| Optional replica (R1) | 1.27 | 1.7 |
| **Total without R1 / with R1** | **14.5 / 15.8** | **17.9 / 19.6** |

- **Suggested authorisation:** ceiling 20.0 core-h, strict stop 19.5, with the R2-style guard. Admission uses max(20, 1.5 × the family's maximum observed steps); syn-N2 seeds needed 23–30 steps.
- **Wall time:** about 2 h on 2 lanes × 4 threads. AC power, lid open, `caffeinate -i -m -s`, the `ops2` lid gate.
- **Staging option:** run F0–F5, P1–P2 and K1 first (10.4 central). Run H1–H3 only if a family's γ_r is within 0.1 of 0.5 or the electronic ensemble γ is within 0.05 of 0.5. **Recommendation: run all**, because population weighting needs G and the margins are expected to be thin (§7).

## 6. Numerical and state checks (frozen forms; nothing new)

1. Every unit is DONE, L_geo internally and externally stable, L_E converged with a gap ≥ 1 eV, graph preserved, proton on the declared N.
2. Clamps are held within 0.01°.
3. **Conformer identity:** the C3-iPr label of every species in a family equals the family label. A unit that converges to the other family is recorded as `CONVERGED_TO_OTHER_FAMILY`. It is not rerun with altered settings, and that family's decomposition is INDETERMINATE.
4. Frozen `decomp.consistency`: clamp cost ≥ −u_num; same conformer family per site; CF-neutral strain ≥ −u_num at L_E. The **L_geo strain is reported beside it as a diagnostic only** (the T06 level-mismatch lesson); the frozen L_E form decides.
5. Identity A + C + R − N < 10⁻⁹.
6. Distinct minima by `io.same_structure` before any population. A seed that relaxes into an existing minimum is counted once (the P4-A4 lesson).
7. Hessians: no imaginary mode beyond 30i (VERIFIED_MINIMUM); lowest real modes reported; parent Gcorr reproduces within 0.05 kJ/mol.
8. u_num = max(0.05, |replica ΔE|) if R1 is run; otherwise the 0.05 floor.

## 7. Pre-data expectations (computed today from stored units; recorded so the result can be judged against them)

| Family pairing | N (L_E, stored) | Δc of its neutral | A_pred = s_B·Δc | A_pred/N | γ if the +2–5 % H_A bias recurs |
|---|---|---|---|---|---|
| kept (N2H⁺ syn-N2 / N1H⁺ syn-N4), frozen | −13.42 | 1.365° | −7.24 | 0.540 | measured 0.565 |
| syn-N4 / syn-N4 | **−12.84** | 1.366° | −7.24 | 0.564 | ≈ 0.58–0.59 |
| syn-N2 / syn-N2 | **−14.95** | 1.684° | −8.93 | 0.597 | ≈ 0.61–0.63 |
| neutral-weighted (electronic w 0.711 / 0.289) | −13.45 | — | −7.73 | 0.575 | ≈ 0.59–0.60 |

- **Margin.** The syn-N4 family passes γ ≥ 0.5 only if |A_syn-N4| ≥ 6.42, against A_pred 7.24: a margin of 0.8 kJ/mol (11 %).
- **Uncertainty in the decomposition.** The N2-site clamp term is known only for syn-N2 (CS − CF = −5.47 kJ/mol). The syn-N4 N2H⁺ clamp term (F1 − F2) is the decisive unknown, because the iPr methine sits next to N2 in one family and away from it in the other.

## 8. Interpretation rules (declared before data)

| Outcome class | Rule |
|---|---|
| **ENSEMBLE_GEOMETRY_MEDIATED** | Both family decompositions DETERMINATE; γ_r ≥ 0.5 for every family with w_r ≥ 0.10 at B3LYP; γ_ens ≥ 0.5 at both B3LYP and PBE0 at 298.15 K; sign of N_ens(G) = σ with \|N_ens(G)\| ≥ \|τ\| |
| **ENSEMBLE_WEIGHTED_ONLY** | γ_ens ≥ 0.5 at both levels, but some family with w_r ≥ 0.10 has γ_r < 0.5 |
| **NOT_ENSEMBLE_ROBUST** | γ_ens < 0.5 at B3LYP (whatever PBE0 says) |
| **INDETERMINATE** | any family decomposition fails a frozen consistency check, or a unit converges to the other family; values reported, no class |

- **Functional result**, reported separately: N_ens(G) and N_ens(E) against τ. Release 3 already showed that every electronic pairing meets τ.
- **H_A per family:** A_r vs A_pred,r in the frozen AGREE band. Reported, and never added to the Stage-31 H_A count.
- **Temperature and qRRHO:** a class that changes within 250–400 K, or under qRRHO, is reported as "temperature-sensitive". The primary class is the 298.15 K RRHO value.
- **Manuscript wording by outcome:**
  - ENSEMBLE_GEOMETRY_MEDIATED → "T02's geometric attribution holds over its rotamer ensemble".
  - ENSEMBLE_WEIGHTED_ONLY → "holds on population average but not for every rotamer".
  - NOT_ENSEMBLE_ROBUST → "T02's E1 certification applies to the kept conformer pair only. On ensemble average the target is met mainly through non-geometric terms." T01 then remains the only ensemble-robust prospective E1.
- **In every case:** the frozen T02 E1 (PASS) is unchanged, and T02-ENS appears in a separate table labelled "robustness experiment, not part of the pre-registered certification".

## 9. What T02-ENS cannot establish

Conformer completeness beyond the two seeded iPr families (other ring-puckering or cation-only rotamers are not searched); solvent effects; level-of-theory robustness beyond PBE0 single points; anything about the methodological questions of Part D.
