# Stage 30 P4: Option 2 report (L21/L23)

2026-10-21. Rules: `P4_AMENDMENT_1.md` (frozen, unchanged) and `P4_AMENDMENT_2.md` (frozen before any Option-2 QM).

**Records**
- `run/P4_RESULTS.json`, written by the frozen `code/p4.py report` (zero QM)
- `run/PLAN_RESUME.json`, which holds the launch decisions and the gate
- `run/ledger.jsonl`
- `run/units/*/result.json`

The frozen report prints `ceiling 15.0 / stop 14.5`; those are the Amendment-1 constants. Amendment 2 supersedes them: ceiling **25.0**, STOP **24.5**.

## 0. Summary

| | Result |
|---|---|
| Step 1 (functional) | Done. 6/6 cation units valid. **L21 N_par = −17.28 kJ/mol** |
| Gate | **PASS.** −17.93 ≤ −17.28 ≤ −6.66; ρ_par 0.660; A_pred/N 0.519. L21 carries the frozen flag **E1_CANDIDATE_UNCERTIFIED** |
| Step 2 (minimum checks) | Done. L21 neutral, N1H⁺ and N2H⁺ are all **VERIFIED_MINIMUM**: 0 imaginary modes, lowest real mode 38–41 cm⁻¹ |
| Frozen functional additivity | L21 and L23 parent frame: **MORE_N2_FAVOURING**, outside the band. Matched L21 − L23: **ADDITIVE** |
| E1 verdict (frozen rule) | **E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE.** No performed criterion fails. Unperformed: V2, V4, V5, V3-RESOLVED, V6 (T range), V7 replica. **Not an E1 success** |
| Cost | **23.097 allocated core-h total** (Option 2: 16.201) against the 25.0 ceiling. CPU 22.03 core-h. No sleep inflation |

**Caution on the flag.** It holds by thin margins on both inequalities:
- N_par is **0.65 kJ/mol** inside the lower edge of the window.
- A_pred/N is **0.019** above 0.5.

Neither the method uncertainty (PBE0) nor the numerical uncertainty (replica) has been measured. Whether the flag survives them is therefore unknown.

## 1. Demonstrated structural deformation (measured, L_geo)

**Neutrals** (from Tier 1, unchanged)
- L21, kept syn-N2: θ 120.106°, **Δθ_par +1.691°**, ρ_par **0.660** (V1 SUSTAINED).
- L23, kept syn-N2: Δθ_par +0.687°.
- Matched frame: θ(L21) − θ(L23) = **+1.004°**, ρ_ref 0.392. Frozen class ADDITIVE against P5 − M = +0.980.

**Retention in the cations** (Δθ against the parent cations of the same site)

| | θ N1–N2–C3 (°) | Parent cation θ | Δθ (°) | Ratio to neutral Δθ_par |
|---|---|---|---|---|
| L21 N1H⁺ | 116.661 | tzH1 115.076 | **+1.585** | 0.94 |
| L21 N2H⁺ | 126.632 | tzH2 124.779 | **+1.853** | 1.10 |
| L23 N1H⁺ | 115.576 | tzH1 115.076 | +0.501 | 0.73 |
| L23 N2H⁺ | 125.723 | tzH2 124.779 | +0.944 | 1.37 |

The composition-borne opening survives protonation at both sites.

## 2. Measured functional response (L_E electronic, B3LYP-D3(BJ)/aug-cc-pVDZ)

**Cation starts** (all state checks pass)
- L_geo stability: internal and RKS→UKS stable.
- L_E gap: 4.45–5.00 eV.
- Structure: graph preserved; proton on the declared site (N–H 1.021–1.025 Å); triazine planarity ≤ 0.0021 Å.

| Unit | Seed (rotamer) | Final tBu rotamer | Opt steps | E rel. to kept (kJ/mol) | Kept |
|---|---|---|---|---|---|
| T2_L21_N1_s1 | syn-N2 | syn-N2 | 17 | 0 | ✓ |
| T2_L21_N2_s1 | syn-N2 | syn-N2 | 12 | 0 | ✓ |
| T2_L21_N2_s2 | syn-N4 | **syn-N2**, rotated during optimisation | 36 | +0.003 (same minimum) | |
| T2_L23_N1_s1 | syn-N2 | syn-N2 | 13 | 0 | ✓ |
| T2_L23_N2_s1 | syn-N2 | syn-N2 | 12 | 0 | ✓ |
| T2_L23_N2_s2 | syn-N4 | syn-N4 | 12 | **+7.66** | |

**Functional values**

| Quantity | L21 | L23 | Matched L21 − L23 |
|---|---|---|---|
| δ(N2−N1) (kJ/mol) | **−28.351** | −24.937 | **N_ref = −3.414** |
| N_par = δ − δ(tz) [δ(tz) = −11.072] | **−17.279** | −13.865 | |
| Frozen additive prediction | −13.682 | −10.713 | −2.970 |
| ε = observed − prediction | **−3.596** | −3.152 | −0.444 |
| Frozen band | ±3.421 | ±2.678 | ±1.0 |
| Frozen class | **MORE_N2_FAVOURING** (0.18 beyond the band) | **MORE_N2_FAVOURING** | **ADDITIVE** |
| Apparent class (τ = −6.66) | APPARENT_TARGET_MET | (N ≤ τ; flag rule applies to L21 only) | |
| Window [−17.93, −6.66] | **inside**, 0.65 above the lower edge | | |

**Matched-frame functional clause** (Stage-28 analogy, reported only): N_ref ≤ −6.66 is **not met** (−3.41). Its geometry clause was also not met (ρ_ref 0.392).

**Reading of the additivity result** (measured facts first, then a labelled inference)
- Both molecules are about 3.2–3.6 kJ/mol more N2-favouring than the frozen sums.
- Their difference is additive to within 0.44 kJ/mol. The excess is therefore **common-mode**: it lies in what L21 and L23 share, namely the C3-tBu component together with its interaction with 5,6-substitution. It does not lie in the annulation lever.
- **Inference, not tested:** the L02 component was measured in the syn-N4 rotamer only, while every kept species here is syn-N2.
  - In L23 the rotamer preference grows from 1.64 kJ/mol (neutral) to 7.66 kJ/mol (N2H⁺).
  - In L21 the syn-N4 N2H⁺ start does not even persist; it rotates to syn-N2.
  - Rotamer–site coupling of this size could account for the common-mode excess.
  - Testing it needs the L02 syn-N2 rotamer, or the L21/L23 syn-N4 N1H⁺ cations. **Neither is in scope, and neither was run.**

## 3. Predicted geometric contribution (a prediction, never a measurement)

| | L21 parent frame | Matched frame |
|---|---|---|
| A_pred = s_B·Δθ | **−8.97 kJ/mol** | −5.32 |
| Measured N | −17.28 | −3.41 |
| A_pred / N | **0.519** | 1.56 |
| rest_est = N − A_pred | −8.31 | +1.91 |

These ratios are estimates. They use the local parent slope s_B and assume the actuator's response transfers to a different composition, which is exactly what V2 would test.

- In the parent frame, the estimate puts about half of N on the angle and about half on everything else.
- In the matched frame, the annulation lever's measured functional effect (−3.41) is **smaller** than its predicted geometric part (−5.32). This means a positive non-geometric remainder for that lever.

## 4. Measured geometric contribution: **not available**

A_par needs the same-composition θ₀ clamps (block C, Option 3). These were not run, so V2 and V4 are **NOT_RUN**. No geometric/non-geometric split has been measured.

## 5. Full E1 certification: **not available under Option 2**

| Criterion | Status |
|---|---|
| V1 ρ_par ≥ 0.5 | **SUSTAINED** (0.660) |
| V2 A_par agrees with A_pred | **NOT RUN** (no counterfactual) |
| V3 N_par ≤ τ | **met** (−17.28) |
| V3 RESOLVED (PBE0, u_num, u_meth) | **NOT EVALUATED** (no PBE0, no replica) |
| V4 γ = A_par/N ≥ 0.5 | **NOT RUN.** The estimate A_pred/N = 0.519 is not a substitute |
| V5 PBE0 agreement | **NOT RUN** |
| V6 ΔδG | **PARTIAL** (details below) |
| V7 states | **pass** (3/3 L21 species) |
| V7 minima | **3/3 VERIFIED_MINIMUM** |
| V7 conformers | lowest of the declared starts |
| V7 replica | **NOT RUN** |

**V6 detail**
- ΔΔG298 vs tz = **−16.78 kJ/mol**. The sign matches N, and the magnitude is ≥ ½|N|.
- L21-only ΔG(N2−N1) changes by only 0.10 kJ/mol over 250–400 K; the qRRHO shift is −0.05.
- The parent T range and qRRHO are **not evaluated**, because the Stage-27 records hold 298 K only.

**Frozen verdict:** **E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE**. No failed criteria; six unperformed items.

**L21 is not labelled an E1 success.** The estimated geometric share (0.52) is not evidence for one.

## 6. Unperformed checks (explicit; none treated as passed)

- Counterfactual block C (5 units): this leaves V2, V4 and A_par undetermined.
- PBE0 single points: V5, V3-RESOLVED.
- Replica: u_num, the V7 replica.
- Parent tzH1/tzH2 frequency lists: the V6 T range and qRRHO.
- Not run:
  - L23 Hessians: L23 cations and neutral are gradient-converged and state-checked, but not verified minima;
  - N1H⁺ syn-N4 starts: not declared by the protocol;
  - L02 syn-N2;
  - any other candidate.

## 7. Cost and execution

**Execution**
- 2 lanes × 4 threads.
- AC power throughout; `ac_waits` empty.
- Driver ran 20:29:23–22:50:17 under `caffeinate -i -m -s`.

**Per-unit cost**

| Unit | Finished | Wall (min) | Alloc core-h | Projection at launch | CPU/wall |
|---|---|---|---|---|---|
| T2_L21_N2_s1 | 20:53 | 24.3 | 1.621 | 1.648 | 3.84 |
| T2_L21_N1_s1 | 20:57 | 28.4 | 1.892 | 1.648 | 3.84 |
| T2_L23_N1_s1 | 21:19 | 21.6 | 1.442 | 1.512 | 3.83 |
| T2_L21_N2_s2 | 21:40 | 46.9 | **3.126** | 1.621 | 3.82 |
| T2_L23_N2_s1 | 21:40 | 21.2 | 1.413 | 1.442 | 3.83 |
| T2_L23_N2_s2 | 21:56 | 16.3 | 1.084 | 1.535 | 3.86 |
| HS_L21_neutral | 22:25 | 28.3 | 1.888 | 1.663 | 3.72 |
| HS_L21_N2 | 22:28 | 31.2 | 2.082 | 1.792 | 3.77 |
| HS_L21_N1 | 22:50 | 24.8 | 1.653 | 2.034 | 3.82 |
| **Option 2** | | | **16.201** | | |
| **P4 total** | | | **23.097** (ceiling 25.0) | central plan 21.34 | |

**Budget**
- Every launch satisfied spent + reserved + projection ≤ 24.5. The largest committed value was 23.43, at the HS_L21_N1 launch.
- The +1.76 core-h over the central plan comes mainly from T2_L21_N2_s2. It took 36 steps (13 assumed) because its syn-N4 seed rotated to syn-N2.

**Sleep accounting**
- `pmset -g log` shows one event: **20:40:17, "Entering DarkWake state due to 'Clamshell Sleep' … Using AC"**. The lid was closed at that point, contrary to the open-lid instruction.
- `caffeinate` held PreventSystemSleep, and no sleep/wake pair followed.
- Every unit spanning or following 20:40 has CPU/wall 3.72–3.86, the same as before. There was **no wall-clock inflation**; the allocation ledger is accurate.

**Integrity**
- `tools/integrity_readonly.py verify`: **PASS**. 288,114 files of Stages 0–29 unchanged.
- Amendment-1 freeze: 21/21 unchanged.
- Amendment-2 freeze: 15/16 unchanged. The exception is `run/ledger.jsonl`, which is append-only: its first 4 lines still match the frozen hash.

## 8. What this means for the decision on Option 3 (for your review; nothing launched)

**In favour of the counterfactual**
- L21 is the first Stage-30 composition to carry the frozen uncertified E1 flag with **verified minima**.
- Its deformation is clean and additive, and it is retained in both cations.

**Against reading too much into it**
- The flag holds by narrow margins (0.65 kJ/mol; ratio 0.519).
- The functional sum is non-additive in a common-mode way that points at tBu-rotamer/site coupling. That is a **non-geometric** effect, the kind that would lower γ if A_par comes in near A_pred.
- The matched frame shows the annulation lever giving less function than its predicted geometric share.

**Only a measurement can decide:** the counterfactual (Option 3, about 13 core-h plus about 0.1 for the parent frequencies) is the step that measures A_par and settles V2 and V4.

No further QM has been started: no Option 3, no L02, no other candidate.
