# Stage 30 P4 — Amendment 1: focused L21/L23 follow-up (pre-registration, written before any P4 QM)

2026-10-21.

**Authorisation and scope**
- Your release: L21/L23 only; ceiling **15.0 allocated core-h**; strict reservation **STOP 14.5**.
- This document and the P4 code/build outputs are hash-frozen in `freeze/FREEZE_SHA256.json` before the first P4 unit.
- Nothing here changes any frozen Stage-30 threshold. Items marked **[NEW]** define quantities that did not exist before (the additivity tests); they are fixed now, before data.

**Deviation from the frozen pilot plan (recorded)**
- `PILOT_PLAN_AND_COST.md` made P4 conditional on Gate G2 (≥ 1 certified E1 after Tier 3), and P4 included L15, L22 and L24.
- G2 was never evaluated: no Tier 3 ran.
- You released L21/L23 directly. L15, L22 and L24 are **not run**.
- No other candidate, no 19-candidate re-screen and no unrelated QM is included.

## 1. Chemical identities and atom mapping (from the frozen P0 build)

| ID | Name | Mapped SMILES | InChIKey | Formula | Realisability (P0) |
|---|---|---|---|---|---|
| L21 | 3-tert-butyl-6,7-dihydro-5H-cyclopenta[e]-1,2,4-triazine (3-tBu-P5) | `[n:1]1[n:2][c:3](C(C)(C)C)[n:4][c:5]2CCC[c:6]12` | DXXAUPFZHWYVGH-UHFFFAOYSA-N | C₁₀H₁₅N₃ | (ii): ring system made (ChemistryOpen 2025); compound not found |
| L23 | 3-tert-butyl-5,6-dimethyl-1,2,4-triazine | `[n:1]1[n:2][c:3](C(C)(C)C)[n:4][c:5](C)[c:6]1C` | AIQJBTDEPQEHAA-UHFFFAOYSA-N | C₉H₁₅N₃ | (iii): SureChEMBL only |

**Atom map** (0-based, identical in every species; the proton is appended last)
- Core: N1 = 0, N2 = 1, C3 = 2, N4 = 3, C5 = 4, C6 = 5.
- tBu: quaternary carbon 6, methyls 7–9.
- L21: ring CH₂ 10 (on C5), 11, 12 (on C6).
- L23: ring methyls 10 (on C5) and 11 (on C6).
- Actuator: ∠N1–N2–C3 (atoms 0–1–2). Protonation sites: N1 (0) and N2 (1).

**Mapping rule:** the geomeTRIC bond graph must be preserved. For cations, the proton must sit on the intended N (d ≤ 1.10 Å and closer than any other heavy atom). This is the P2 rule, unchanged.

## 2. References and conformer protocol

### 2.1 References (frozen)

| Frame | Definition | Role |
|---|---|---|
| **Parent (E1 frame)** | θ₀ = 118.41495533° (Stage 27); δ(tz; N2−N1) = −11.07199 kJ/mol (L_E); N_par(X) = δ(X) − δ(tz); ρ_par = (θ_X − θ₀)/2.56143 | All E1 criteria V1–V7, unchanged |
| **Matched chemical reference** | L23 (same C3 tBu; the C5–C6 ring opened to 5,6-dimethyl, the P5/M logic). Δθ_ref = θ(L21) − θ(L23), ρ_ref = Δθ_ref/2.56143, N_ref = δ(L21) − δ(L23) | Isolates the annulation lever with tBu present. Reported, not an E1 criterion |
| **Components** | L02 (P2: Δθ_par +1.2344°, N_par −12.110); P5 (Stage 28: Δθ_par +0.6215°, N_par −1.5722); M (Stage 28: Δθ_par −0.3584°, N_par +1.3974) | Additivity tests (§4) |

### 2.2 Conformer protocol (frozen)

**Neutral starts: two per molecule.** This is the CSV-declared count (`n_conformer_starts` = 2).

| Start | L21 | L23 |
|---|---|---|
| s1 | P0 start 1. tBu "syn-N4": the near-in-plane methyl points to the N4 side, the L02 rotamer family | P0 start 1. tBu syn-N4. Ring-methyl phase = the Stage-28 M lowest phase: one in-plane C–H syn to the adjacent ring N on each methyl. Stage 28 found the +60° phase 9.4–10.4 kJ/mol higher for M, MH1, MH2 and MH4 |
| s2 | s1 with the tBu rotated +60° about C3–Cq: the "syn-N2" rotamer | s1 with the tBu rotated +60° (syn-N2) |

**Why these starts:**
- P0's start 2 for L21 is the reflection of start 1 with the envelope flipped. It does not sample the second tBu rotamer, so it is replaced by the tBu-rotated start (`build/STARTS.json`).
- The 5-ring envelope pucker is symmetry-related once the tBu is symmetric, so one pucker is used.
- The L23 ring-methyl phase is fixed at the measured M optimum rather than re-sampled. This is a budget decision, recorded as a limitation.

**Selection and cation starts:**
- The lowest L_E (B3LYP-D3(BJ)/aug-cc-pVDZ//L_geo) start is kept. Every start's energy is reported.
- Cations N1H⁺ and N2H⁺: s1 is built from the kept neutral by the Stage-27 `attach` rule.
- **Conditional second N2H⁺ start:** if the kept neutral is the syn-N2 rotamer, a second N2H⁺ start is built from the lowest syn-N4 neutral. That rotamer keeps the in-plane methyl away from N2–H. The lowest-L_E cation is kept.
- N4H⁺ is not computed. It enters none of V1–V7 for N2−N1.

**State checks for every species (P2 rule):**
- L_geo internal and RKS→UKS stability;
- L_E converged with HOMO–LUMO gap ≥ 1 eV;
- graph preserved;
- triazine ring planarity ≤ 0.10 Å;
- proton mapping for cations.

## 3. Acceptance criteria — applied unchanged

| Quantity | Rule (source) |
|---|---|
| Geometry retention V1 | ρ_par classes: SUSTAINED ≥ 0.5, WEAK 0.2–0.5, NONE \|ρ\| < 0.2, OPPOSITE ≤ −0.2 (`BENCHMARK_AND_BASELINES.md` §3.1) |
| Net functional effect | Tier-2 class: APPARENT_TARGET_MET if N_par ≤ τ = −6.66 kJ/mol; PARTIAL / NONE / OPPOSITE as in P2 Amendment 1 §4. V3 additionally needs RESOLVED (PBE0 same sign, \|N_PBE0\| ≥ 1, u_meth < \|N\|, \|N\| ≥ 3u_num) |
| Mechanistic contribution | V2: A_par (θ₀-clamp counterfactual) AGREE with A_pred = −5.3034·Δθ_par within max(1.0, 0.25\|A_pred\|). V4: γ = A_par/N_par ≥ 0.5, with A and N negative |
| Uncertified screening flag | E1_CANDIDATE_UNCERTIFIED: target met, ρ_par ≥ 0.5 and A_pred/N_par ≥ 0.5 (P2 rule). **A flag, never a classification** |
| E1 | V1 SUSTAINED + V2 AGREE + V3 + V4 + V5 + V6 + V7, all performed and passed. **If any required item is unperformed, the verdict is E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE. If any performed item fails, it is NOT_E1.** L21 is never classified E1 with any certification item missing |
| Minimum (V7 part) | Analytic L_geo Hessian; VERIFIED_MINIMUM if no imaginary mode > 30i cm⁻¹ |

**Exact decomposition (formulation §5)**, with the counterfactual if it runs:
- A_par = δ_s(L21; θ_L21) − δ_s(CF; θ₀);
- C_par = δ_s(CF; θ₀) − δ_s(tz; θ₀), with δ_s(tz; θ₀) = −3.44 (Stage 27);
- R_par = [δ_rel(L21) − δ_s(L21; θ_L21)] − (−7.63);
- A + C + R = N_par exactly.

**V6 limitation known now:** the Stage-27 parent records hold 298 K corrections only, with no frequency list. ΔδG₂₉₈ vs the parent can be computed; the 250–400 K and qRRHO robustness clauses cannot. **V6 therefore cannot be completed inside this release**, so an E1 certification is impossible here by construction.

## 4. Additivity tests [NEW, frozen now]

| Test | Observed | Additive expectation | Band | Classes |
|---|---|---|---|---|
| Geometry, parent frame | Δθ_par(L21) | Δθ(L02) + Δθ(P5) = **+1.8559°** | ±0.25° (≈ 0.1 in ρ) | ADDITIVE / SUBADDITIVE / SUPERADDITIVE |
| Geometry, L23 | Δθ_par(L23) | Δθ(L02) + Δθ(M) = +0.8760° | ±0.25° | same |
| Geometry, matched | θ(L21) − θ(L23) | Δθ(P5) − Δθ(M) = +0.9799° | ±0.25° | same |
| Frozen CSV sign prediction | Δθ_par(L21) > Δθ_par(L02) **and** > Δθ_par(P5) | — | — | PASS / FAIL |
| Function, parent frame | N_par(L21) | N(L02) + N(P5) = **−13.682** | max(1.0, 25 %) = ±3.42 | ADDITIVE / MORE / LESS N2-favouring |
| Function, L23 | N_par(L23) | N(L02) + N(M) = −10.713 | ±2.68 | same |
| Function, matched | δ(L21) − δ(L23) | N(P5) − N(M) = −2.970 (the Stage-28 P5-vs-M value) | ±1.0 | same |

**The only two-substituent additivity evidence already in hand.** Recomputed from frozen P2 and Stage-28 records; zero QM; not a prediction for L21.
- M (5,6-dimethyl) vs the single 5-Me (L18) and 6-Me (L17):
  - geometry: Δθ −0.358° vs −0.527 + 0.202 = −0.325°, so nonadditivity −0.03°;
  - function: N +1.40 vs −5.39 + 6.30 = +0.91, so nonadditivity +0.49 kJ/mol.
- Both substituents sit at C5/C6 there. **The C3 + annulation combination in L21 has never been tested.**

## 5. Prospective L21 prediction — what it is and what it is not

**Recorded prediction** (`build/PREDICTION.json`; from the component records, not refitted):

| Quantity | Additive value |
|---|---|
| Δθ_par | **+1.856°** (θ 120.271°) |
| ρ_par | **0.725** |
| A_pred = s_B·Δθ | −9.84 kJ/mol |
| rest = rest(L02) + rest(P5) | −5.56 + 1.72 = −3.84 |
| **N_par** | **−13.68 kJ/mol** |
| Estimated geometric share A_pred/N | **0.72** |

**This is an additive-component hypothesis, not an ISR-certified prediction.**
- An ISR-certified statement would need, for L21 itself:
  - the measured A_par from the θ₀ counterfactual (V2), which tests whether s_B transfers to this composition (H_A);
  - the measured remainder C + R;
  - V5–V7.
- Here, by contrast, both the geometry and the remainder are borrowed from two separately measured molecules and assumed to add.
- **The "geometric share 0.72" is an A_pred estimate.** It is not a decomposition.

**Uncertainty sources identified now:**

1. **Nonadditive deformation.** Both levers redistribute the same six ring angles: the C3 ipso-angle narrowing, and C5–C6 exo-angle compression.
   - ρ ≥ 0.5 survives a deficit of up to **−0.575°**, i.e. if L21 retains ≥ 69 % of the additive opening.
   - The only measured two-substituent case (M) was additive within 0.03°. No C3 + annulation case exists.
2. **Scaffold electronic effects (remainder nonadditivity).**
   - The single-substituent chemical scale in this system is about ±6 kJ/mol: the P2 electronic controls gave 5-Me −5.4 and 6-Me +6.3 at \|Δθ\| ≤ 0.53°.
   - A σ-donor at C3 adjacent to N2 plus ring alkylation adjacent to N1 may saturate cation stabilisation, which is typical of multiple alkyl donors.
   - At the additive geometry, the flag clauses hold for rest ∈ **[−9.84, +3.18]**: rest ≥ A_pred (γ ≥ 0.5) and N ≤ τ. That is a nonadditivity allowance of −6.0 to +7.0 kJ/mol.
   - The L12 result (rest +4.5 for a strained ring) shows annulation remainders can exceed their prior.
3. **H_A (transfer of s_B).** Validated once (P5 vs M, matched frame, −5.30 vs −5.20); never on a C3 substituent. If the counterfactual does not run, every geometric/non-geometric split reported for L21 is an A_pred estimate, labelled as such.
4. **Cation relaxation (R)** is not observable without the clamp set. The parent bracket is −7.63 kJ/mol. A composition-dependent change in it is included in "rest" and cannot be separated.
5. **Conformers:**
   - tBu rotamer pairs are sampled;
   - the L23 ring-methyl phase is fixed;
   - the cation tBu rotamer follows the kept neutral, except for the conditional second N2H⁺ start.

**No probability is attached to the prediction.** The frozen class priors are not validated probabilities.

## 6. Measured-rate cost estimate and gate (zero QM; `build/COST_ESTIMATE.json`)

**Model** (fitted to the 65 completed Stage-30 G0/P2 optimisation units and the 5 Hessians unaffected by sleep):
- per-step L_geo time, stability and aug single-point time vs def2-SVP basis count, with exponents 2.8–3.3;
- Hessian time with exponent 3.86;
- L21 has 257 basis functions, L23 243;
- steps assumed: 13 central and 17 high for relaxed species; 14/18 for clamped species. The measured median for the largest Stage-30 species is 12.5, p90 ≈ 17.

| Block (priority order) | Units | Central | High |
|---|---|---|---|
| **E, essential** | L21 + L23 neutrals (2 starts each); N1H⁺, N2H⁺ of both; L21 Hessians (neutral, N2H⁺, N1H⁺) | **14.42** | 16.78 |
| C, counterfactual (all-or-nothing) | L21 self-clamped N1H⁺/N2H⁺ at θ_L21; CF neutral at θ₀; CF N1H⁺/N2H⁺ at θ₀ (each with B3LYP + PBE0 SPs) | 7.10 | 8.16 |
| P, PBE0 single points | relaxed L21H1⁺, L21H2⁺ | 0.27 | 0.27 |
| R, replica | L21H2⁺ from a seeded ±0.05 Å start (u_num) | 1.27 | 1.48 |
| H23, reference minima | L23 Hessians (neutral, N2H⁺, N1H⁺) | 4.24 | 4.88 |
| Conditional | second N2H⁺ start per molecule (only if the kept neutral is syn-N2) | 1.27 each | |

**Gate decision (recorded before QM)**

**Essential experiment:**
- Its central estimate, 14.42, is within STOP 14.5 by only 0.08 core-h. **It fits at the central estimate.**
- It does not fit in the high case (16.8). There is a material chance that the last L21 Hessian(s), or the conditional N2H⁺ start, cannot launch under the reservation rule. Any such unit is NOT_RUN_BUDGET and reported.
- **It proceeds.**

**Full E1 comparison:**
- E + C + P + R needs **23.1 core-h central (26.7 high)**.
- Completing V6 additionally needs parent frequency lists (tzH1/tzH2 L_geo Hessians, about 0.1 core-h; outside this release).
- The complete matched comparison (L23 Hessians plus the matched-frame clamp set, about 4.3) needs about 31.
- **Block C is therefore NOT_RUN_BUDGET by rule.** It launches only if, at the decision time, spent + the whole-block projection ≤ 14.5; a partial counterfactual cannot give A_par.
- The required budget is reported.

## 7. Execution and accounting rules

- **Order:** E-T1 (4 neutral starts) → E-T2 (cations, conditional second N2H⁺) → E-HS (L21 neutral, N2H⁺, N1H⁺) → C (block rule) → P → R → H23.
- **Lanes and launch rule:** 2 lanes × 4 threads. A unit launches only if spent + reserved + its projection ≤ 14.5.
- **Projections:** the §6 unit estimate × the running median measured/estimate ratio for its kind (optimisation / Hessian / SP). Units with CPU/wall < 3.0 are excluded from the ratio.
- **NOT_RUN_BUDGET** units are never retried with altered settings.
- **Power and sleep:**
  - no unit launches unless `pmset -g batt` reports AC power; waits are logged;
  - the driver runs under `caffeinate -i -m -s`;
  - after the run, the `pmset -g log` sleep intervals inside the run window are listed. Every unit's CPU/wall ratio is recorded, and units below 3.0 are flagged.
  - Allocated core-h (wall × 4) stays the binding ledger quantity. Any sleep-inflated part is reported separately and never subtracted from the ledger.
- **Levels and code:**
  - levels and functions are those of G0/P2 (verbatim Stage-27);
  - the Hessian with temperatures and frequency list, and qRRHO, are verbatim Stage-28 copies;
  - the clamp is geomeTRIC `$set angle 1 2 3 θ`, as in Stages 27–28.

## 8. Reported after completion (and then stop)

1. Observed vs frozen predicted geometry.
2. Observed vs frozen predicted functional change.
3. Geometric and non-geometric contributions:
   - exact, only if block C ran;
   - otherwise estimates, labelled as such, plus the matched-pair comparison.
4. Minima, conformers, electronic-state checks.
5. E1 verdict by the rule above.
6. Costs (with any sleep accounting) and limitations.
7. Whether the result justifies full certification or further design.

No other QM is started.
