# Stage 30 P4 — Amendment 3: Option 3 continuation (written before any Option-3 QM)

2026-10-21.

**Your release**
- Option 3 only, with 16.0 new allocated core-h.
- Cumulative P4 ceiling **39.10**, including the 23.097 already spent.
- Strict reservation **38.60**: a unit launches only if spent + reserved (running units) + its projection ≤ 38.60. Headroom at the start is **15.50 core-h**.

**Unchanged and preserved**
- `P4_AMENDMENT_1.md` and `P4_AMENDMENT_2.md`: identities, atom map, references, conformer protocol, E1 criteria V1–V7, decomposition formulas, additivity bands and the recorded predictions.
- The frozen unit code `code/p4.py` (unchanged; every C, P and R unit runs through `p4.py unit <uid>`).
- All 13 completed units, `run/P4_RESULTS.json` (Option-2 report, sha256 905c1d59…) and the ledger history. **None is re-run or rewritten.**
- New code: `code/p4_option3.py` (driver, parent-Hessian unit, gate, report layer) and `code/p4_option3_tests.py` (18/18 no-QM tests pass, `run/NOQM_TESTS_OPTION3.json`). Both are hash-frozen with this document in `freeze/FREEZE_SHA256_A3.json`. The Option-3 report writes `run/P4_OPTION3_RESULTS.json`. The frozen `p4.py report` logic is called in-process with its output redirected to `run/P4_OPTION3_BASE.json`, so `run/P4_RESULTS.json` is not overwritten.

**Out of scope:** Option 4 (the matched-frame clamp set), L23 Hessians (H23), L02 syn-N2, N1H⁺ syn-N4 starts, other candidates and library expansion.

## 1. Frozen quantities this release measures

**Parent frame (the E1 frame).** These are the frozen definitions (formulation §5; Amendment 1 §3), quoted, not re-derived:

| Term | Definition | Units supplying it |
|---|---|---|
| δ_s(X; θ_X) | E(L21H2⁺) − E(L21H1⁺), both cations with ∠N1–N2–C3 clamped at θ(L21 kept neutral) = 120.10572°, everything else relaxed | CS_L21_N2, CS_L21_N1 |
| δ_s(CF; θ₀) | the same for L21's own composition with the angle clamped at θ₀ = 118.41496° in the neutral and both cations | CF_L21_neutral (seed and strain), CF_L21_N2, CF_L21_N1 |
| **A_par** | δ_s(X; θ_X) − δ_s(CF; θ₀) | |
| **C_par** | δ_s(CF; θ₀) − δ_s(tz; θ₀), with δ_s(tz; θ₀) = −3.44 (frozen constant in `p4.py`) | |
| **R_par** | [δ_rel(L21) − δ_s(X; θ_X)] − [δ_rel(tz) − δ_s(tz; θ₀)] | |
| N_par | δ_rel(L21) − δ_rel(tz) = −17.2787 (measured, Option 2) | A + C + R = N_par exactly |

**All three terms are separately identified** by the five C units, because every δ_s in the formulas is a measured difference of two clamped cations.
- C_par and R_par depend on the parent constant. The frozen −3.44 is the Stage-27 value rounded; the unrounded value is −3.44288. C and R shift by ∓0.0029 kJ/mol, and A does not depend on it. This is reported, not changed.

**Pass regions fixed now** (A_pred = s_B·Δθ_par = −5.3034 × 1.69077 = −8.9668 kJ/mol; N_par = −17.2787):

| Criterion | Rule (frozen) | Numerical region for A_par |
|---|---|---|
| V4 geometric share | γ = A_par/N_par ≥ 0.5, A and N negative | **A_par ≤ −8.6393** (\|A\| ≥ 8.64, your threshold) |
| V2 agreement | \|A − A_pred\| ≤ max(1.0, 0.25\|A_pred\|) = 2.2417, same sign | −11.2085 ≤ A_par ≤ −6.7251 |
| V2 RESOLVED (benchmark §3.1; the Stage-28 rule) | \|A\| ≥ 1.0 and ≥ 3u_num; PBE0 A same sign with \|A_PBE0\| ≥ 1.0; u_meth(A) = \|A − A_PBE0\| < \|A\|; all involved species pass state checks | |

The frozen `p4.py report` evaluates V2 as AGREE only. **Its RESOLVED clause is missing**, so the Option-3 layer applies the full benchmark V2 (AGREE and RESOLVED). This is a stricter reading of a frozen rule, fixed before data.

**Matched frame (L21 − L23).** Kept separate and never part of E1.
- The measured N_ref is −3.414, and the estimate A_pred,ref is −5.32.
- A measured matched-frame A needs the matched clamp set (CF at θ(L23), L23 self-clamps), which is Option 4 and **not run**. The matched-frame split stays an estimate.

## 2. Order, gate and stop rules

**Priority 1: block C.** Units in frozen order: CS_L21_N1, CS_L21_N2, CF_L21_neutral, then CF_L21_N1 and CF_L21_N2, which need CF_L21_neutral.
- Frozen all-or-nothing rule: the block launches only if spent + the whole-block projection ≤ 38.60.

**Go/no-go gate.** Evaluated with zero QM once all five C units have records. These rules are fixed now, before any C energy exists.

1. **Determinacy.** The decomposition is DETERMINATE only if all of the following hold:
   - all five C units are DONE;
   - each passes the P2/P4 state checks (L_geo internal and RKS→UKS stability, L_E gap ≥ 1 eV, graph preserved, planarity ≤ 0.10 Å, proton on the declared site);
   - each ends in the **syn-N2 tBu rotamer**, the rotamer of all three kept relaxed L21 species.

   A unit that fails technically is not retried with altered settings. A rotamer change is not re-selected, and no other conformer is substituted. Either case makes the decomposition **INDETERMINATE**, because A would then mix a conformational energy into the angle term.
   - **INDETERMINATE → stop.** Verdict E1_NOT_DETERMINABLE (decomposition incomplete).
2. **V4 by the frozen point rule.**
   - **V4 FAIL → stop.** No Priority-2 unit is launched. Verdict NOT_E1 (E1 failure), reported with the full A, C, R values.
   - **V4 PASS → continue to Priority 2.** V2 is evaluated and reported at the gate either way. A V2 DISAGREE does not stop the run, because your instruction ties continuation to the geometric-share criterion. It does, however, already fix the frozen verdict at NOT_E1.

**Priority 2** (only after a V4 PASS), in this order:
1. PB_L21_N1 and PB_L21_N2: PBE0 single points on the relaxed L21 cations (V5 N, V3 RESOLVED). The PBE0 A comes from the C units, which carry PBE0 single points.
2. HP_tzH1 and HP_tzH2 **[NEW unit kind]**: parent cation L_geo Hessians at the Stage-27 geometries (`stage27/run/sp/tz{H1,H2}/opt.xyz`).
   - Level: identical to Stage 27 and the HS units (B3LYP-D3(BJ)/def2-SVP, grid 4, `mol_rks` from the frozen g0 module).
   - Thermochemistry: the verbatim `p4.hessian_thermo` (250/298.15/350/400 K, frequency list).
   - These are placed before R because they cost about 0.1 core-h and V6 cannot be evaluated without them. The frozen relative order C → P → R is kept.
3. RP_L21_N2: the replica (seed 2026102130, ±0.05 Å, frozen unit code).

Each unit launches under the strict reservation. A unit that does not fit is NOT_RUN_BUDGET, is never retried, and its criterion is reported as unperformed.

## 3. Criteria evaluated after Priority 2 (frozen, with two stated readings)

- **V3:** N_par ≤ −6.66 and RESOLVED (Stage-28 rule, with u_num from the replica).
- **V5:** \|N − N_PBE0\| ≤ max(1.0, 0.25\|N\|) **and** \|A − A_PBE0\| ≤ max(1.0, 0.25\|A\|).
- **V6** (benchmark §3.1), all of:
  - ΔδG₂₉₈ vs tz has the sign of N_el, and \|ΔδG₂₉₈\| ≥ 0.5\|N_el\|;
  - the sign holds at 250, 298.15, 350 and 400 K (RRHO);
  - the sign holds under qRRHO at 298.15 K (the verbatim `qrrho_dG`: Grimme, ω₀ = 100 cm⁻¹, α = 4, B_av = 10⁻⁴⁴ kg m²; the Stage-28 Q4 precedent).

  Details of the V6 evaluation:
  - ΔδG(T) = [δ_rel(L21) + ΔG_corr,L21(T)] − [δ_rel(tz) + ΔG_corr,tz(T)], where ΔG_corr is the N2H⁺ minus N1H⁺ correction.
  - **Parent reproduction check:** the recomputed tzH1 and tzH2 G_corr(298.15) must reproduce the stored Stage-27 values to ≤ 0.05 kJ/mol each.
    - If they do, the 298 K clauses use the stored Stage-27 values (as in Option 2), and the T range and qRRHO use the recomputed ones.
    - If they do not, every V6 clause must hold with both the stored and the recomputed parent values. Otherwise V6 is NOT_DETERMINABLE.
  - Soft modes: the L21 species have lowest modes of 38–41 cm⁻¹. Harmonic and qRRHO results are both reported, and the qRRHO shift is reported per species.
  - **Reported descriptively, not gating:** qRRHO at 250/350/400 K, a stricter reading.
- **V7:** all of:
  - state checks of every species (the three relaxed L21 species and the five C units);
  - the three L21 Hessians VERIFIED_MINIMUM (done);
  - lowest of the declared conformer starts;
  - **replica reproduces E(L21H2⁺) to ≤ 0.05 kJ/mol.**

  The benchmark V7 text says "reproduces E to ≤ 0.05 kJ/mol (u_num floor)". The frozen `p4.py` only converts the replica into u_num. This amendment applies the benchmark text, the stricter reading. A replica that differs by > 0.05 kJ/mol fails V7, and u_num = \|ΔE\| also enters V3/V2 RESOLVED.

## 4. Verdict rule (frozen Amendment-1 logic, unchanged)

- **NOT_E1 (FAIL):** any performed criterion fails.
- **E1_NOT_DETERMINABLE:** no performed criterion fails, but any required item is unperformed, or the decomposition is INDETERMINATE.
- **E1 (PASS):** V1 SUSTAINED, V2 (AGREE + RESOLVED), V3 (τ + RESOLVED), V4, V5, V6, V7, all performed and passed.

**Margin qualifier.** It is reported separately and never changes the frozen verdict. For the V4 and V2 margins and the N-window margin, it states whether:
- \|margin\| ≥ 3u_num; and
- the same clause holds with PBE0 (γ_PBE0 = A_PBE0/N_PBE0 ≥ 0.5; A_PBE0 inside the V2 band).

A frozen PASS whose margin does not meet this is reported as **"PASS, not robust to method/numerical uncertainty"**.

**Outstanding after Option 3, by construction**
- **Matched frame:** L23 Hessians and the matched clamp set (Option 4).
- **Conformers:** N1H⁺ syn-N4 starts (not declared, so not a V7 requirement, but a conformer gap); the L02 syn-N2 component; the L23 ring-methyl phase.
- **Counterfactual species:** the clamped C species are constrained stationary points, so no minimum check applies to them.

## 5. Cost projection (measured direct-SCF rates; zero QM; `run/OPTION3_PROJECTION.json`)

**Rates** are taken from the completed L21 units, which are all aug-cc-pVDZ direct SCF at 411–443 bf. The in-core fits are not used.

| Component | Measured rate |
|---|---|
| Cation L_geo step | 52.3 s (median of 51.5 / 52.3 / 54.6) |
| Neutral L_geo step | 48.3 s |
| Cation stability | 454 s; neutral 425 s |
| B3LYP aug single point | cation 378 s; neutral 334 s |
| PBE0 aug single point | taken equal to B3LYP: measured PBE0/B3LYP 0.94–1.03 in Stages 27–28. No direct-SCF PBE0 has been timed yet |
| Overhead | 10 s per unit |

**Steps**
- Clamped cations: central 15, high 20. Measured relaxed L21 cations from the same seeds took 12 and 17 steps; Stage-28 clamped units took 13–15 steps against 14–16 relaxed.
- CF neutral: central 12, high 18.
- Replica: central 20, high 30. Stage 27/28 replicas took 1.2–1.3× their originals, and the perturbation covers the flexible tBu.

| Block | Central | High |
|---|---|---|
| C (5 units) | 10.78 | 12.26 |
| P (2 PBE0 SPs) | 0.86 | 0.95 |
| HP (2 parent Hessians) | 0.10 | 0.20 |
| R (replica) | 2.10 | 2.68 |
| **Option 3** | **13.84** | **16.09** |
| Cumulative (23.097 +) | **36.93** | **39.18** |

- Block C fits in every case (cumulative high 35.36).
- Under the high case the last unit, the replica, would not fit the 38.60 reservation. It would then be NOT_RUN_BUDGET, and V7/V3 RESOLVED would be unperformed.
- A 36-step clamped unit, like T2_L21_N2_s2, costs about 3.1 core-h. One such unit in C keeps the replica in reach; two such units likely do not.
- **Running recalibration:** each projection is multiplied by the median measured/projected ratio of completed Option-3 units of the same kind (opt, sp, hess), excluding units with CPU/wall < 3.0.

## 6. Execution

- 2 lanes × 4 threads, as frozen.
- No launch unless `pmset -g batt` reports AC power.
- The driver runs under `caffeinate -i -m -s`.
- After the run, the `pmset -g log` sleep and wake events in the run window and every unit's CPU/wall are listed. The allocated core-h (wall × 4) stays the binding ledger quantity.
- After the run, `tools/integrity_readonly.py verify` and the A1/A2 freezes are checked read-only.
- **Stop after this release** for scientific review.
