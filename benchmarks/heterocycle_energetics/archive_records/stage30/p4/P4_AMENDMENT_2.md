# Stage 30 P4 — Amendment 2: Option 2 continuation (written before any further QM)

2026-10-21.

**Your release**
- Option 2 only.
- Total ceiling **25.0 allocated core-h**, including the 6.896 already spent.
- Strict reservation **24.5**.

**Unchanged and preserved**
- `P4_AMENDMENT_1.md`: identities, atom map, references, conformer protocol, E1 criteria, additivity bands, recorded predictions.
- `build/PREDICTION.json` and the four completed Tier-1 units. None is re-run.

**What this amendment changes:** scope, ceiling and gating only.
- The new driver `code/p4_resume.py` launches units through the frozen `p4.py unit <uid>`; the unit code is unchanged.
- It is hash-frozen with this document in `freeze/FREEZE_SHA256_A2.json`.

## 1. Reference check (done before resuming)

Only the parent frame enters the frozen E1 tests. The L23 frame is a separate, labelled comparison.

**Parent frame (the frozen E1 frame)**

| Quantity | Definition | L21 value | Source |
|---|---|---|---|
| Δθ_par | θ(L21, kept conformer) − θ₀ = 120.1057 − 118.4150 | **+1.691°** | BENCHMARK V1; formulation §4 |
| ρ_par | Δθ_par / 2.56143 | 0.660, V1 SUSTAINED | |
| A_pred | s_B·Δθ_par = −5.3034 × 1.6908 | **−8.97 kJ/mol** (a prediction, never a measurement) | formulation §5 |
| Net functional shift | **N_par = δ(L21; N2−N1) − δ(tz; N2−N1)**, with δ(tz) = −11.07199 kJ/mol (Stage-27 L_E) | to be measured | V3, τ = −6.66 |
| Uncertified flag | N_par ≤ τ, ρ_par ≥ 0.5, A_pred/N_par ≥ 0.5 | window **−17.93 ≤ N_par ≤ −6.66** | P2 Amendment 1 §4 |
| Measured geometric term | A_par from the θ₀ same-composition clamps | **not run** (Option 3) | V2, V4 |

**Matched frame (L23 reference)**

| Quantity | Definition | L21 value | Role |
|---|---|---|---|
| Δθ_ref | θ(L21) − θ(L23) = 120.1057 − 119.1018 | **+1.004°** (ρ_ref 0.392) | Reported. V1 says "ρ_ref reported for matched pairs" |
| N_ref | δ(L21) − δ(L23) | to be measured | Matched-pair additivity test (Amendment 1 §4: P5 − M = −2.970, band ±1.0). **Not an E1 criterion** |
| A_pred,ref | s_B·Δθ_ref = −5.3034 × 1.004 | −5.32 kJ/mol (prediction) | Labelled estimate of the annulation lever's geometric part, with tBu present |

**How the two frames relate**
- The parent frame credits **both** composition-borne angle changes as geometry: the C3 tBu ipso lever and the annulation lever, total +1.691°.
- The matched frame isolates the **annulation lever only** (+1.004°). The difference, θ(L23) − θ₀ = +0.687°, is approximately the tBu lever (L02, syn-N4: +1.234°) plus the 5,6-dimethyl effect (M: −0.358°), minus about 0.175° because the kept conformer is syn-N2.
- **The frozen E1 test** (`BENCHMARK_AND_BASELINES.md` §3.1–3.2: ρ_par, A_par by θ₀ clamps, N_par vs parent, γ = A_par/N_par) **is defined only in the parent frame.** The ±1.004° value does not enter V1–V7.
- The Stage-28 continuity benchmark (§3.3) is a labelled side table for the annulation family.
  - Applied by analogy to L21 vs L23, its geometry clause (ρ_ref ≥ 0.5) is **not met** (0.392). Its functional clause (N_ref ≤ −6.66) will be reported as measured.
  - That analogy is reported separately and never enters E1/E2.

**Consistency verdict: no consequential inconsistency.**
- Every frozen functional and mechanistic criterion refers to the parent.
- The parent-frame quantities (Δθ_par, A_pred, τ, δ(tz)) are at the same levels (L_geo angle; L_E electronic energies) as the frozen definitions.
- The flag window [2A_pred, τ] = [−17.93, −6.66] follows directly from the frozen flag rule with the kept-conformer Δθ_par. No criterion is changed.

**Two caveats, recorded, not resolved by changing any test**
1. **Mixed conformers in the frozen prediction.** The additive prediction (N −13.68, Δθ +1.856) used the L02 component measured in the syn-N4 conformer only. The kept L21 conformer is syn-N2.
   - The prediction is preserved unchanged and compared as frozen.
   - The conformer mismatch is reported alongside as a known source of difference. The geometry already shows it: −0.165° overall, +0.010° within the same conformer.
2. **A_pred is a prediction.** A measured geometric contribution needs the same-composition counterfactual (Option 3). Under Option 2 no geometric/non-geometric split is measured. The only splits reported are:
   - rest_est = N_par − A_pred (labelled estimate);
   - the matched-frame analogue.

## 2. Scope and order (Option 2)

**Step 1, functional evaluation**
- Cations for L21 and L23:
  - N1H⁺ s1 and N2H⁺ s1 from the kept (syn-N2) neutral;
  - the conditional second N2H⁺ start (s2) from the syn-N4 neutral. Amendment 1 triggers it because both kept neutrals are syn-N2.
- The lowest-L_E cation per site is kept.
- Every cation gets the P2/P4 state checks:
  - L_geo internal and RKS→UKS stability;
  - L_E gap ≥ 1 eV;
  - graph preserved;
  - proton mapping;
  - ring planarity.

**Gate (your instruction, operationalised with the frozen flag rule)**
- Step 2 launches only if both hold:
  - L21's neutral and both kept cations pass the state checks;
  - L21 carries the frozen **E1_CANDIDATE_UNCERTIFIED** flag: N_par ≤ −6.66, ρ_par ≥ 0.5 and A_pred/N_par ≥ 0.5. Equivalently, **−17.93 ≤ N_par ≤ −6.66** kJ/mol.
- Otherwise: stop; no Hessian.

**Step 2, minimum checks**
- Analytic L_geo Hessians of L21's kept neutral, N2H⁺ and N1H⁺, in that order.
- VERIFIED_MINIMUM if no imaginary mode > 30i cm⁻¹.

**Not launched (out of scope):**
- block C (counterfactual);
- P (PBE0);
- R (replica);
- H23 (L23 Hessians);
- any L02 or other candidate.

**Reported as unperformed:** V2, V4, V5, the V3 RESOLVED clause, V6, and the replica part of V7.

## 3. Budget and execution

**Launch rule:** spent (P4 ledger) + reserved (running projections) + the unit's projection ≤ **24.5**. The ceiling is 25.0.

**Projections**
- Cations: the measured-rate re-projection (`run/REPROJECTION.json`): L21 1.648, L23 1.418 core-h each. These are multiplied by the running median measured/projected ratio of completed cations.
- Hessians: the Amendment-1 model (1.66 / 1.79 / 1.79), multiplied by the running ratio of completed Hessians.
- Option-2 total projected **21.34 central**, about 23.4 in the high case.

**Execution**
- 2 lanes × 4 threads.
- No launch unless `pmset` reports AC power.
- The driver runs under `caffeinate -i -m -s`. Sleep intervals and per-unit CPU/wall are checked afterwards; the allocated core-h ledger stays binding.
- A completed unit is never re-run. A budget-skipped unit is NOT_RUN_BUDGET and is never retried.

**No-QM tests:** `run/NOQM_TESTS_RESUME.json`, 13/13, including gate decisions on synthetic N values −12 (pass), −5, −19 and +2 (fail).

## 4. Reporting categories (kept separate)

1. **Demonstrated structural deformation:** Δθ_par, Δθ_ref and cation angles (measured).
2. **Measured functional response:** δ, N_par, N_ref (measured, electronic).
3. **Predicted geometric contribution:** A_pred, A_pred,ref and rest_est (predictions and estimates).
4. **Measured geometric contribution:** **not available.** It needs the counterfactual, which is not run.
5. **Full E1 certification:** **not available under Option 2.** The verdict is computed by the frozen rule:
   - NOT_E1 if any performed criterion fails;
   - otherwise E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE.

   **L21 is never labelled an E1 success** on the basis of A_pred/N.
