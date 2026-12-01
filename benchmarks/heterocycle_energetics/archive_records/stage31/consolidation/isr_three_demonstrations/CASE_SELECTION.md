# ISR — three demonstrations: case selection

> **Erratum (2026-10-26, Phase 2).** The Case-3 statements below about Stage-17 pole margins (5.43 and 4.03, "roots beyond a pole", "the margin rule flags only 2 of 4") are wrong: the margins are 5.43e-8 and 4.03e-5, and the frozen rule flags 4 of 4 pole-attributed paths. See `ERRATUM_PHASE1.md` and `POLE_RULE_VALIDATION.md`. The text below is otherwise unchanged Phase-1 content.

Written 2026-10-26.
- **Zero QM.** No SCF, optimisation, Hessian or other electronic-structure job was run.
- No file outside `stage31/consolidation/isr_three_demonstrations/` was created or changed.
- Every recomputed number comes from `evidence_checks.py`. It reads archived arrays and records only, writes `EVIDENCE_CHECKS.json`, and stores the SHA-256 of each of its 28 input files.

| File | Content |
|---|---|
| `CASE_SELECTION.md` | this file: Task A inventory summary, Task B selection, per-case evidence and limits |
| `CANDIDATE_INVENTORY.csv` | Task A: every candidate with the 12 requested attributes |
| `EVIDENCE_LEDGER.csv` | Task C: claim-by-claim status (VERIFIED / SOURCE-REPORTED / INCONCLUSIVE / FAIL), sources, missing dependencies |
| `GAP_ASSESSMENT.md` | can the existing data answer all three questions without new QM? |
| `ANALYSIS_PLAN.md` | exact zero-QM post-processing needed for manuscript-ready results |
| `evidence_checks.py`, `EVIDENCE_CHECKS.json` | the read-only recomputation behind every VERIFIED number |

**Status words (Task C).**
- **VERIFIED**: recomputed from archived arrays, or read from a machine-readable result record and found to agree with the report.
- **SOURCE-REPORTED**: stated in archived documentation; not reconstructed here.
- **INCONCLUSIVE**: the archive does not settle it.
- **FAIL**: contradicted by the source data.

---

## 1. Selection in one table

| | Case 1: does ISR work? | Case 2: what does ISR teach? | Case 3: when should we trust ISR? |
|---|---|---|---|
| **System** | 1,2,4-triazine (C₃H₃N₃, 9 atoms, 21 modes), closed-shell singlet | same molecule, same solution | methylaminyl radical CH₃NH• (6 atoms, 12 modes), neutral doublet |
| **Stage** | 23 (ISR-1 + certification); 25 (actuator QM) | 23 setup arrays; 25 actuator screen and QM | 11 (prospective ISR-1/ISR-2 + QM), 12 (diagnosis + nonlinear QM benchmark), 13 (prospective guard) |
| **Observable** | Hirshfeld condensed f⁻ at N2, f⁻ = q(N−1) − q(N); R0 value 0.1932 e | same | ω_pub from the energy-ordered α HOMO/LUMO; R0 value 1.0800 eV |
| **Target** | Δf⁻(N2) = ±0.010 e (band 0.0008 e, frozen pre-QM) | — | Δω = ±0.05 eV (band 0.002 eV, frozen pre-QM) |
| **Equation solved** | full 21-mode first-order ISR: Q = Δ K⁻¹J / (JᵀK⁻¹J) | mode, energy and internal-coordinate decomposition of that Q | full 12-mode ISR-1 **and** full ISR-2 KKT, (K − λW)Q = λb, with the production root rule |
| **Headline (VERIFIED)** | QM Δf⁻ +0.010055 / −0.009843 e (closure 0.55 % / 1.57 % of target); QM/harmonic energy 0.9998 / 0.9995 | 6 out-of-plane modes carry exactly zero coupling; 6 of 15 in-plane modes carry 90 % of the compliance; the displacement opens ∠N1–N2–C3 by 2.04°, and that one angle retains 79.6 % of the response (QM 0.00789 vs 0.00796 e) | ISR-1 passes (0.35 / 1.84 meV), ISR-2 fails (11.4 / 44.2 meV), with no electronic event and no W error. The cause is an antisymmetric methyl-torsion response pole (margins 0.020 / 0.0070). At −0.05 eV the true constrained minimum is a 60° conformational change at 43 % of the ISR-1 energy |

The two molecules are used deliberately:
- Cases 1 and 2 are the same solution. Case 2 explains the displacement that Case 1 certifies.
- Case 3 uses a different molecule because it must show a genuine limit, and the triazine has none in the tested range.
- Case 3 also uses the full second-order equations. Case 1 does not need them: the triazine target is in the linear regime, where ISR-2 was neither needed nor run.

---

## 2. Task A — evidence discovery (summary; full attributes in `CANDIDATE_INVENTORY.csv`)

Sources searched:
- the consolidated audits (`SCIENTIFIC_AUDIT.md`, `counterfactual/*.md`, `FIGURE_PLAN.md`, `LITERATURE_BASELINE_MATRIX.md`);
- the stage reports for Stages 0–6, 11–13, 15, 17, 23, 25 and 28;
- the stored arrays (K, b/J, W, normal modes), challenge and target records, path tables, and nonlinear benchmark files.

| ID | Candidate | Full ISR solved? | Independent QM closure | Prospective? | Verdict |
|---|---|---|---|---|---|
| C1-A | 1,2,4-triazine Δf⁻(N2) ±0.010 e, ISR-1 (S23) + actuator (S25) | yes (21-mode ISR-1) | yes, both signs; energy ratio 0.9998 / 0.9995 | criteria frozen pre-QM; molecule chosen purposively (D) | **Case 1 + Case 2** |
| C1-B | hydroxymethyl Δω ±0.02…±0.10 eV, ISR-1 and ISR-2 (S0–6) | yes (9-mode ISR-1 and ISR-2) | yes, 12 endpoints | no: development molecule; the 0.002 eV band was set in Stage 6 after the Stage 3/5 results | supporting panel for Case 1 (second order) and Case 3 (ISR-1 range) |
| C1-C | bromomethyl Δω ±0.05/±0.10 eV, ISR-2 (S11) | yes | yes; ISR-2 closure ≤ 0.19 meV at all four targets | yes (selected before W) | prospective radical alternative to C1-B |
| C1-D | 1,2,3-triazine and 1,2,5-thiadiazole f⁻ scalar (S28) | yes (ISR-1) | yes | yes (seeded draw) | external replication of C1-A |
| C1-E | acrylonitrile Δgap ±100 meV, ISR-1 (S23) + C=C actuator (S25) | yes | yes | purposive (D) | alternative closed-shell Case 1; less connected to Cases 2/3 |
| C1-F | η and joint ω/η control on B2/B4/B5 (S20–22) | yes | yes | no: RL-derived development radicals | not selected |
| C2-alt | hydroxymethyl mode decomposition | yes | yes | no | alternative Case 2; its harmonic energy misses QM by +39 % (ISR-1) and +61 % (ISR-2) at +0.05 eV |
| C3-A | methylaminyl Δω ±0.05 eV (S11–13) | yes (ISR-1 and ISR-2) | yes, plus a nonlinear constrained-QM reference | yes (S11 cohort frozen before W) | **Case 3** |
| C3-B | Stage-17 pole/locality failures (cyanomethyl, ethyl, methyloxidanyl, cyano(methyl)aminyl, +0.05) | yes | yes, plus nonlinear QM references | yes (purposive, frozen pre-QM) | prospective recurrence of the C3-A mechanism (supporting) |
| C3-C | azanyl −0.05 eV frontier crossing (S7–9) | yes | yes | no | alternative Case 3; an electronic-event limit, cured by branch-aware continuation |
| C3-D | acrylonitrile coupled gap/IP (S23–25), cos_K 0.975 | ISR-1 yes; reduced ISR-2 refused by rule | ISR-1 endpoint rejected; **no method certified** (CCO not converged) | purposive | alternative Case 3 (ill-conditioning), but there is no reference solution |
| C3-E | dimethylphosphanyl −0.05 eV energy excess 137 % (S15) | yes (accepted ISR-2) | yes, plus a nonlinear reference | development audit | supporting the energy-upper-bound lesson |
| C3-F | 1,2,5-oxadiazole and 2H-tetrazole SETUP_INVALID (S28) | no (stopped before ISR) | — | yes | state-definition limit before ISR; not an ISR validity limit |
| X-1 | Stage 31 T01/T02 | **no**: Δθ from additive increments; A_pred = s_B·Δc is parent-calibrated first-order sensitivity | counterfactual QM of a different quantity | yes | **excluded** (constraints 7, 8) |
| X-2 | Stage 27 clamp ladder | no (forward clamp) | — | D | context only: its Δδ is a signed reaction-energy difference, not a deformation energy |
| X-3 | Q06 rotamer artefact (S31) | no (composition layer) | — | yes | excluded: conformational ambiguity of the decomposition, not of ISR |

---

## 3. Case 1 — Does ISR work? 1,2,4-triazine, Δf⁻(N2) = ±0.010 e

**Physical question.** Given only the energy Hessian K and the property gradient J at the minimum R0, can ISR predict a nuclear displacement that moves a closed-shell condensed reactivity index to a prescribed value? And does an independent QM calculation at the predicted geometry confirm the target and the predicted energy cost?

**Why this case.**
1. It solves the full multidimensional ISR equation (all 21 vibrational modes), not a one-coordinate surrogate. The stored Q equals Δ K⁻¹J/κ to 3×10⁻¹⁷ (VERIFIED).
2. The displacement was predicted from R0 data alone. The criteria were frozen (`stage23/freeze/FREEZE_SHA256.json`, 13:23:46), the setup was written at 13:57:44, and the challenge record at 14:03:35 on 2026-10-20.
3. The independent QM endpoint closes for both signs: +0.010055 e and −0.009843 e, i.e. 0.55 % and 1.57 % of the target, against an 8 % band.
4. The harmonic energy is confirmed. Prediction: 0.3023 kcal/mol (Δ²/2κ, positive by construction). QM: 0.3023 and 0.3022 kcal/mol (ratios 0.9998 and 0.9995).
5. Stage 25 adds a second, physically different QM test of the same model: the single-angle actuator (Case 2).
6. A prospective replication exists in the same descriptor class. In Stage 28, f⁻ scalar targets on 1,2,3-triazine and 1,2,5-thiadiazole were certified (SOURCE-REPORTED). Scalar targets were 18/18 when the setup was valid.

**Supporting panel (second-order equations, development molecule).** Hydroxymethyl, Δω = +0.05 eV:
- ISR-1 closure 8.95 meV;
- full ISR-2 closure −0.71 meV, with KKT residual 3.5×10⁻¹⁸ (VERIFIED);
- ISR-2 passes at all six targets ±0.02…±0.10 eV; ISR-1 passes only at ±0.02 eV.

It must be labelled development: the 0.002 eV band was fixed in Stage 6, after the Stage 3/5 results. Bromomethyl (Stage 11, prospective) is the prospective radical alternative.

**Conventional comparison.**
- ISR-1 is mathematically the first exact-Hessian SQP step from a minimum (`MATCHED_METHOD_ANALYSIS.md` E1). No new minimisation theorem is claimed.
- The matched practical comparator is the Stage-23 CCO. It was run on the triazine **coupled** target only: certified in 6 iterates, strain 0.297 vs 0.304 kcal/mol, and it held the IP better (0.04 vs 6.8 meV drift). It was not run on the scalar target.
- A metric-free (Euclidean) gradient step would need 1.42× the harmonic strain for the same first-order change (M4). That is a model-level number that was never QM-tested.
- Across 9 coupled challenges, the CCO certified 8/9 and ISR 7/9. No superiority is claimed.

**Limitations (must be stated).**
- The target is small: 5 % of f⁻, rms displacement 0.0093 Å, max atom 0.019 Å, 0.51 kT. This is the linear regime by design. The case shows that ISR works where its model holds, not that the model always holds; Case 3 covers that.
- The molecule was chosen purposively in the Stage-23 feasibility audit; the C1-D replication is the prospective counterpart.
- The f⁻ gradient J was taken at one finite-difference scale (0.003 Å). Only the IP gradient has an independent check (FD vs analytic, 1.8×10⁻⁵).
- Certification uses the same functional and basis (B3LYP-D3(BJ)/aug-cc-pVDZ, Multiwfn Hirshfeld). It is an independent calculation, not an independent method.
- The IP drifts by −18.9 / +5.3 meV, against a first-order prediction of ∓12.1 meV (see Case 2).
- A change in f⁻ is not a demonstrated change of reactivity or of protonation selectivity (Stage 27: f⁻ gave the sign, not the magnitude).

---

## 4. Case 2 — What does ISR teach? Anatomy of the triazine solution

**Physical question.** Why does the molecule respond the way it does? Which motions carry the response and why? What does it cost? Can a distributed 21-mode displacement be read as one chemically meaningful coordinate?

**What the archived data already show (VERIFIED unless marked).**

1. **Symmetry selection rule.** The 6 out-of-plane modes (319.6, 385.4, 793.6, 860.2, 991.2, 1015.1 cm⁻¹) have zero coupling: J_i²/K_i < 10⁻¹², and Q_i ~ 10⁻¹¹.
   - All of the response is in-plane, including the two softest modes' share (zero).
   - The softest modes are not the compliant ones: compliance is b_i²/k_i, and b_i vanishes by symmetry for f⁻ of a planar molecule.
2. **The response is distributed.** The compliance κ_f = JᵀK⁻¹J = 0.10377 e² Eh⁻¹ needs 6 of the 15 in-plane modes for 90 %.
   - Leading shares: 634.9 cm⁻¹ 28.7 %, 1600.7 cm⁻¹ 20.4 %, 1068.9 cm⁻¹ 14.0 %, 1024.0 cm⁻¹ 11.2 %, 1102.6 cm⁻¹ 8.6 %, 727.4 cm⁻¹ 7.2 %.
   - In ISR-1 each mode's share of the harmonic deformation energy equals its share of κ, since E_i/E = (J_i²/K_i)/κ. The stored energy shares (0.2868, 0.2036, 0.1396) equal the recomputed compliance shares.
   - The mode characters (which ring deformations these are) are not yet assigned (ANALYSIS_PLAN §2.3).
3. **One collective coordinate.**
   - Projected linearly onto internal coordinates, the 21-mode displacement opens ∠N1–N2–C3 (the ring angle at the reactive N2) by 2.038°. This equals the Stage-25 screen value 2.0378°.
   - That single angle carries retention r = cos²_{K⁻¹}(J, ∇θ) = 0.796. The next coordinates are far behind: ∠N2–N1–C6 0.519, N2···C5 0.393.
   - QM test: clamping only the angle at 2.038° and relaxing the rest gives Δf⁻ = 0.00789 e, against r·Δ = 0.00796 e (Stage 25).
4. **Price of the response (positive harmonic deformation energy).**
   - ISR-1: ΔE = Δ²/2κ = 0.302 kcal/mol (1.26 kJ/mol, 0.51 kT at 298 K); QM 0.302.
   - Single-angle route to the full target: 0.380 kcal/mol = ΔE_ISR/r (1.257×). The QM gives 0.375 / 0.385 kcal/mol. That is 0.987 / 1.013 of the pre-QM prediction, or 0.995 / 1.004 by the certification ratio, which is harmonic-at-realised-structure (two definitions; both are recorded).
   - Holding force 0.0265 / 0.0276 Eh rad⁻¹ (QM) vs 0.0271 predicted, ≈ 1.5 nN on N2.
5. **Cross-talk is predicted in its odd part.** QM IP changes are −18.85 meV (+) and +5.26 meV (−).
   - The odd part, −12.06 meV, equals the first-order prediction J_IP·Q = −12.09 meV.
   - The even part, −6.80 meV, is second-order IP curvature. ISR-1 does not model it, since no W_IP exists for the scalar case.
   - This is a clean separation of first- and second-order response that needs no new QM.

**Lessons, and what is not a lesson.**
- **Lessons.**
  - Compliance, not softness, selects the motions.
  - A symmetry selection rule removes half the vibrational space.
  - A distributed normal-mode response can still have a dominant, chemically local internal coordinate at the reactive atom.
  - The energetic price follows in closed form (Δ²/2κ, and 1/r for a single-coordinate realisation).
  - These are compliance-theory statements (Brandhorst & Grunenberg 2008, inverted). The contribution is the inverse direction and its QM confirmation, not new mathematics.
- **Not a lesson.** That f⁻ is the physical mechanism of the triazine's protonation selectivity. Stage 27 showed post hoc that it gave the sign only; the magnitude follows the cations' own angle preferences.
- **Energy bookkeeping (constraint 9).**
  - The 0.302 / 0.380 kcal/mol here are positive harmonic deformation energies.
  - They must not be put on the same axis as the signed protonation-energy differences: Stage 27 Δδ = −13.31 / +13.86 kJ/mol at ±2.561°, and Stage 31 A, C, R.
  - The signed quantities are reaction-energy differences between clamped species, and A_pred = s_B·Δc is a parent-calibrated first-order sensitivity.

**Alternative considered.** Hydroxymethyl has the same decomposition data (Stage 1/4).
- Its compliance is split between a soft 518 cm⁻¹ mode (41.1 %) and the stiffest mode, 3836 cm⁻¹ (32.5 %; O–H stretch by frequency, character not yet confirmed). That is an even sharper "compliance ≠ softness" example.
- It is not the primary choice because its harmonic energy misses QM by +39 % (ISR-1) and +61 % (ISR-2) at +0.05 eV, so the energy lesson does not hold there. It can be shown as a contrast panel.

---

## 5. Case 3 — When should we trust ISR? Methylaminyl, Δω = ±0.05 eV

**Physical question.** When does the local inverse response stop being trustworthy? Can the failure be recognised from ISR's own quantities before or without endpoint QM? And what is the physically correct answer when ISR is wrong?

**Why this case.** It is a genuine physical and numerical limit, not an arbitrary failure. Every alternative explanation was tested and excluded with archived data. It covers four of the user's limit types at once:
- second-order prediction deterioration;
- an ill-conditioned response (a pole);
- QM-closure failure;
- conformational ambiguity of the true solution.

**Evidence.**

| Quantity | −0.05 eV | +0.05 eV | Status |
|---|---|---|---|
| ISR-1 QM closure | +0.35 meV (PASS) | +1.84 meV (PASS, 0.16 meV inside band) | VERIFIED |
| ISR-1 QM/harmonic energy | 1.014 | 0.989 | VERIFIED |
| ISR-2 QM closure | +11.41 meV (FAIL) | +44.23 meV (FAIL) | VERIFIED |
| ISR-2 QM/harmonic energy | 1.54 | 5.29 | VERIFIED |
| Electronic event on path | NO_EVENT | NO_EVENT | VERIFIED (record) |
| W two-scale | STABLE; nearest poles move < 0.05 % with W(0.006) | same | VERIFIED |
| QM closure of the W(0.006) endpoint | +11.40 meV | +44.26 meV | SOURCE-REPORTED (Stage 11) |
| Nearest poles 1/Λ; linear multiplier | −3.919; λ_lin = −6.830 (beyond the pole) | +2.203; λ_lin = +6.830 | VERIFIED |
| Selected root λ, pole margin, condition number | −3.840, 0.0204, 3.9×10³ | +2.188, 0.0070, 1.5×10⁴ | VERIFIED |
| Displacement inflation \|q₂\|/\|q₁\| | 2.15 | 2.60 | VERIFIED |
| Torsion share of ISR-2 harmonic energy | 21 % | 53 % | VERIFIED |
| Root enumeration (Sturm, 6 real roots) and 329 SLSQP starts | ISR-2 root = global surrogate minimum | same | SOURCE-REPORTED (Stage 12) |
| Nonlinear constrained-QM minimum | 0.002705 Eh; methyl torsion +60.4°; rms 0.263 Å; outside the local envelope | 0.005572 Eh; torsion +0.5°; local | VERIFIED (benchmark record) |
| ISR-1 energy excess over that minimum | +135 % | +11 % | VERIFIED |

**Mechanism.**
- The 257 cm⁻¹ C–N torsion has almost no first-order coupling: 0.07 % of κ.
- Its curvature-to-stiffness ratio is W₁₁/K₁ = 0.211, 4.7 times that of any other mode.
- The two tuning modes nearest λ = 0 are mirror-antisymmetric and torsion-dominated, so ω is nearly even in them.
- The linear multiplier lies beyond both of those poles. The quadratic model can then reach the target only near a pole, where it fixes a large torsion amplitude from second-order terms alone, far outside their range.

**What it teaches about trust.**
1. **Higher order is not automatically safer.** ISR-1 closes and ISR-2 fails. Stage 17 recorded the same pattern prospectively (methyloxidanyl +0.05: 1.96 → −15.9 meV; ethyl +0.05: 35.5 → 77.1 meV).
2. **The failure is visible in ISR's own quantities.**
   - In the Stage-12 pool, pole margin, |q₂|/|q₁| and condition number separate methylaminyl from all 17 passing cases: margin ≥ 0.219, inflation ≤ 1.14, cond ≤ 590.
   - That separation is descriptive (one failing radical), and no threshold is calibrated by it.
   - The Stage-13 guard froze thresholds before its prospective cohort. That cohort produced 14/14 SAFE and 14/14 PASS, so the guard's specificity was observed but its **sensitivity was never tested**.
   - In Stage 17, two pole failures had margins below 0.1 (cyanomethyl +0.05: 0.0003; cyano(methyl)aminyl +0.05: 0.0056). Two did not (methyloxidanyl +0.05: 5.43; ethyl +0.05: 4.03; roots beyond a pole).
   - So the frozen margin rule alone would miss half of the Stage-17 pole cases. Whether the other two guard criteria catch them is INCONCLUSIVE until ANALYSIS_PLAN §3.4 is run.
3. **Closure is not optimality.** ISR-1 closes within the band, but the true constrained minimum at −0.05 eV is a 60° methyl rotation, a conformational change at 43 % of the ISR-1 energy. The harmonic deformation energy of a validated ISR structure is an upper bound on the lowest constrained energy (Stage-16 frozen interpretation). It is not the minimum.
4. **The sign matters physically.** At +0.05 eV the true minimum is local and symmetric, and the ISR-1 structure is only 11 % above it. The second-order surrogate predicts a torsional global minimum for both signs, so it cannot tell the two cases apart.

**Limitations.**
- One radical carries the full diagnosis.
- The Stage-12 separations are descriptive.
- The +0.05 eV ISR-1 pass has a thin margin, and the benchmark is local, not global.
- The −0.05 eV benchmark's R0-referenced event label is TRACKING_AMBIGUITY, caused only by the rotated methyl group. A stepwise path check gives NO_EVENT (SOURCE-REPORTED).
- Alternatives that were not chosen:
  - acrylonitrile ill-conditioning (C3-D): no method produced a certified reference solution, so it cannot show what the correct answer is;
  - azanyl −0.05 (C3-C): an electronic-event limit that the event layer already handles, so it is a weaker lesson about the response model itself.

---

## 6. Compliance with the stated constraints

| # | Constraint | How it is respected |
|---|---|---|
| 1–3 | No QM; no modification | Zero QM; only this directory written; inputs hashed |
| 6 | No new minimisation theorem | ISR-1 ≡ first exact-Hessian SQP step; ISR-2 ≡ second-order surrogate KKT; actuator ≡ inverted compliance. Stated in every case |
| 7–8 | Stage-31 predictions are not full-ISR geometry predictions | Stage 31 is excluded (X-1); no Stage-31 number is used as ISR validation |
| 9 | Deformation energy vs signed reaction energy | Kept on separate axes (Case 2 bookkeeping; ledger rows E-*) |
| 10 | No universal superiority | CCO 8/9 vs ISR 7/9 quoted wherever a comparison appears |
| 11 | 418 radicals ≠ 418 validations | No population claim. The 418 matched structures are a descriptor population, not ISR validations. Case-level evidence only |
