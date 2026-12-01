# KSI–ISR second-order response validation (Wu–Boxer Table S5, WT)

**Verdict: PASS WITH QUALIFICATIONS.** This is the original benchmark's acceptance rule, unchanged, applied with the endpoint-blind integration-grid equivalence gate of amendment 3.

**If the gate is read literally,** as the pre-specified significance test, the verdict is **NOT BENCHMARKABLE**. Section 2 explains why. Both readings are recorded in `SECOND_ORDER_VALIDATION.json`.

- **Second-order ISR matches our own DFT endpoints.** ΔF₂ = k·s + ½k₂s², using derivatives taken only from |s| ≤ 0.05 Å, gives +0.7% at s = 0.10 Å and −3.3% at s = 0.20 Å. Both errors are within about 1 numerical standard error.
- **The linear expansion misses by +16% and +33%.** That was the first-order failure, and it is reproduced here.
- **The qualifications:**
  - The reconstructed reference still differs from the published one: Tyr16 O···O is 2.552 Å against 2.48 Å.
  - So the predictions sit about 22% below the published Table S5 shifts. That gap is a reference error, not a truncation error.
  - The original PASS tier requires agreement with the published values within 20% and a reference match, and neither is met.

The first-order benchmark and its FAIL verdict are unchanged; no parent-directory file was modified. This is external validation against published calculations, **not** experimental validation.

## 1. What was computed

Everything matches the first-order benchmark exactly:
- the reconstructed 62-atom WT reference (`../geometries/cluster_reference.xyz`);
- B3LYPG/6-31G(d,p) (6D), no density fitting, DFT grid level 4;
- the rigid Tyr16 translation along O_L→O16;
- the MK Coulomb field from the Tyr16 and Asp103 hydroxyl O and H, averaged over the probe C and O nuclei and projected on C→O.

| Geometry | SCF | Evaluations: density (points/Å²) × orientations |
|---|---|---|
| s = 0 | 10⁻¹¹ | 20×30, 40×30, 80×10 |
| ±0.05 Å | 10⁻¹¹ | 20×10, 40×30, 80×10 |
| ±0.03 Å | 10⁻¹¹ | 40×30 |
| DFT grid level 5 at −0.05, 0, +0.05 | 10⁻¹¹ | 40×5 |
| Gradient-tight reference (orbital gradient 10⁻⁸) | — | 40×5 |
| Endpoints +0.10, +0.20 Å (after freezing) | 10⁻¹¹ | 40×30 |

That is 310 ESP fits, 188 min of ESP time and 15 min of SCF, on 18 threads, all local. The old +0.10/+0.20 endpoints were never used for curvature.

**Order of operations.** The protocol (`SECOND_ORDER_PROTOCOL.json`) was written before any second-order geometry. Three amendments were each written before the data they govern:
1. Persistence after Mac sleep, a reduced density study, and a precision-only rule for the orientation count. It came before any s ≠ 0 field.
2. Redefining the SCF-tightness check, before freezing.
3. The integration-grid equivalence gate, after freezing but before any endpoint.

The predictions were frozen at 2026-11-29T21:09:30Z (`SECOND_ORDER_FROZEN_PREDICTIONS.json`, SHA-256 `5e06576a…`). Endpoints were computed afterwards, by a script that refuses to run without the frozen file.

## 2. ESP numerical noise and convergence (`ESP_NUMERICAL_CONVERGENCE.csv`)

**The source of the noise.**
- The charge-fit solver is not responsible. Normal equations and an SVD solve agree to 3×10⁻¹¹ e, and cond(A) = 1.4×10³.
- The noise comes from the MK point set, i.e. how well finite surface points sample the excluded-volume surface. Buried-atom charges amplify it.
- Orientation SD of F at s = 0: 0.39, 0.31 and 0.22 MV/cm at 20, 40 and 80 points/Å². Using the same orientations at every geometry removes only part of it. At h = 0.05 Å, each orientation's k₂ still scatters by about 154 MV/cm/Å².
- The remedy is averaging over 30 identical orientations at every geometry. The first-order run used 5 orientations and h ≤ 0.01 Å, which made F″ unresolvable (+72 ± 618).

| Check | Result | Criterion | Status |
|---|---|---|---|
| k₂ precision (h = 0.05, 30 orientations) | SE 24.1 MV/cm/Å² | ≤ max(0.15 × 210.7, 25) = 31.6 | met |
| Density convergence, k₂(0.05) | −153 ± 25 (20), −211 ± 24 (40), −197 ± 38 (80) | pairwise within 2 combined SE | met (low power: 10 orientations at 20 and 80) |
| Orientation count, k₂(0.05) | −194 ± 79 (5), −198 ± 49 (10), −197 ± 32 (20), −211 ± 24 (30) | — | stable within SE |
| Step consistency, k₂(0.03) − k₂(0.05), paired | −14.5 ± 49.6 | within 2 SE | met (low power) |
| DFT grid level 5 − level 4, paired | Δk₂ = −0.008 ± 0.0024; ΔD = +0.0025 ± 0.00003; ΔF(0) = −7×10⁻⁶ MV/cm | literal: within 2 paired SE | **failed literally**; passes amendment-3 equivalence (0.013 ≤ 24.1) |
| SCF tightness (orbital gradient 10⁻⁸ vs production 3×10⁻⁷) | max \|ΔF\| = 6×10⁻⁶ MV/cm | — | negligible |
| Reproduces first-order reference field | max \|ΔF\| = 2.2×10⁻⁵ MV/cm | — | yes |

**Why the literal grid gate fails.**
- Level-4 and level-5 fields share identical MK point sets, so their paired difference has almost no noise (SE 0.0024).
- That makes it possible to resolve a systematic grid effect of 0.004% of k₂, about 1/3000 of k₂'s own uncertainty.
- The pre-specified test asked whether that difference is statistically zero, not whether it is negligible. That was a design flaw on my part.
- Amendment 3 replaces it with an equivalence bound, written before endpoints existed and without reference to any endpoint value. It is still a post-hoc change, which is why both verdicts are reported.

**The 10⁻¹² Eh SCF check could not converge.** After 200 cycles the energy still moved by 1.4×10⁻¹⁰ Eh per cycle, the numerical noise floor, while the orbital gradient had reached 3×10⁻⁹. The check was redefined on orbital gradient (amendment 2), and its log is kept.

## 3. Curvature (`CURVATURE_CONVERGENCE.csv`; field averaged over C and O; 30 orientations)

| Component | D(0.03) | D(0.05) | k, Richardson | k₂(0.03) | k₂(0.05) | k₂, Richardson | Primary k₂ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Total | 78.26 | 78.07 | **78.36 ± 1.10** | −225 ± 69 | −211 ± 24 | −233 ± 97 | **−210.7 ± 24.1** |
| Tyr16 | 86.85 | 86.75 | 86.92 ± 0.84 | −253 ± 52 | −233 ± 19 | −265 ± 72 | −233.3 ± 19.0 |
| Asp103 | −8.60 | −8.67 | −8.55 ± 0.33 | +28 ± 20 | +22.5 ± 6.5 | +31 ± 28 | +22.5 ± 6.5 |

k is in MV/cm/Å and k₂ in MV/cm/Å².

- k agrees with the first-order value (78.50 ± 1.99).
- **The curvature is negative and resolved** at about 9σ, and the two step sizes agree.
- It comes almost entirely from Tyr16. Asp103 curves weakly the other way.
- All four field-position conventions give negative k₂ with step agreement (midpoint −215 ± 26, O −349 ± 31, C −72 ± 18). The sign is not an artefact of where the field is evaluated.

## 4. Forward predictions vs DFT endpoints (`LINEAR_VS_SECOND_ORDER_COMPARISON.csv`)

DFT endpoints use the same protocol: 30 orientations, same SCF settings, ΔF paired by orientation against s = 0. They are +6.738 ± 0.043 and +11.843 ± 0.047 MV/cm, the same as the first-order protocol's 6.773 and 11.846, so the improved protocol did not change the observable appreciably.

Total field, ΔF in MV/cm:

| s (Å) | Prediction | ΔF | DFT endpoint | Error vs DFT | Rel. | z | Published | Error vs published |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | first-order frozen, k·s | 7.850 | 6.738 | +1.112 ± 0.204 | +16.5% | 5.5 | 8.7 | −0.85 |
| 0.10 | **second order** | **6.783 ± 0.145** | 6.738 | **+0.045 ± 0.137** | **+0.7%** | 0.3 | 8.7 | −1.92 |
| 0.20 | first-order frozen, k·s | 15.700 | 11.843 | +3.857 ± 0.402 | +32.6% | 9.6 | 14.7 | +1.00 |
| 0.20 | **second order** | **11.458 ± 0.485** | 11.843 | **−0.385 ± 0.476** | **−3.3%** | −0.8 | 14.7 | −3.24 |

| Over s = 0.10 and 0.20 (total) | MAE vs DFT | RMSE vs DFT | MAE vs published | RMSE vs published |
|---|---:|---:|---:|---:|
| First-order (frozen) | 2.48 | 2.84 | 0.93 | 0.93 |
| Second order | **0.22** | **0.27** | 2.58 | 2.66 |

**Per residue.**
- Tyr16: second order is −0.5% and −5.1%; linear is +15.4% and +30.3%.
- Asp103 is small in absolute terms. Second-order errors are +0.08 and +0.30 MV/cm (10% and 19%, but inside the 1 MV/cm floor); linear errors are −0.06 and −0.20 MV/cm.
- The Asp103 curvature is the least well determined term.
- Using the first-order k instead of k_R changes the second-order result by less than 0.03 MV/cm.

**Separating the two error sources** (total field):

| s | Reference error (our DFT − published) | Truncation error, linear | Truncation error, second order |
|---|---:|---:|---:|
| 0.10 | −1.96 | +1.11 | +0.05 |
| 0.20 | −2.86 | +3.86 | −0.39 |

Second order removes the truncation error. What is left against Table S5 is the reference difference. Our reference sits 0.072 Å further out, where the published curve is already flatter, and its MK reference field is −64.7 against −74.5 MV/cm. The first-order prediction looked close to the published shifts only because its truncation error happened to cancel the reference error.

## 5. Verdict under the original acceptance criteria (unchanged)

| Gate | Result |
|---|---|
| Second-order prediction within max(10%, 1 MV/cm) of own DFT at both s | **yes** (0.7%, 3.3%) |
| Linear prediction within the same tolerance | no (16%, 33%) |
| Within 20% of published shifts | no (−22%, −22%) |
| Reference reconstruction (10% field, 0.03 Å distance) | no (first-order record) |
| Numerical validation, literal pre-specified gate | no (grid significance test) |
| Numerical validation with amendment 3 | yes |

So the verdict is **PASS WITH QUALIFICATIONS** with the amendment-3 gate, and **NOT BENCHMARKABLE** under the literal gate.

## 6. Coordinate-constrained inverse (`SECOND_ORDER_INVERSE_PREDICTIONS.csv`)

Solving ½k₂s² + ks − ΔF = 0 with k = 78.36 and k₂ = −210.7:
- The turning point is s* = −k/k₂ = 0.372 Å.
- The largest shift the quadratic can reach is k²/(2|k₂|) = 14.57 MV/cm.

| Target | Discriminant | Local branch s | Other root | Linear s | Published s | Needed by own DFT |
|---|---:|---:|---:|---:|---:|---:|
| +8.7 MV/cm | 2474 | **0.136 ± 0.004 Å** | 0.608 Å (beyond s*, not physical) | 0.111 | 0.10 | 0.135 |
| +14.7 MV/cm | −55 | **no real root** | — | 0.188 | 0.20 | ≈0.278 (extrapolated) |

- **+8.7 MV/cm:** the local branch gives 0.136 Å. Our own DFT curve needs 0.135 Å, which confirms internal consistency.
- **Neither inverse reproduces the published displacements.** That is the same reference difference again, not a truncation error.
- **+14.7 MV/cm lies above the quadratic's maximum.** A second-order expansion about our reference cannot invert it. The tested range ends at 0.20 Å (ΔF ≈ 11.8), so this target is outside the validated domain anyway.
- **Not independent.** The inverse is the algebraic reciprocal of the forward model, not a second validation. The reference is crystallographically constrained and not stationary along s, so no minimum-energy optimality is claimed.

## 7. Validated range and recommendation

**Validated range.**
- Second-order electronic response along the rigid Tyr16 coordinate is validated against same-protocol DFT for **0 ≤ s ≤ 0.20 Å**, tested at 0.03, 0.05, 0.10 and 0.20 Å, with total error ≤ 3.3% and ≤ 0.4 MV/cm.
- Negative s is tested only to −0.05 Å (stencil points).
- The linear term alone holds within 10% only up to about 0.05–0.08 Å.
- Beyond 0.20 Å it is untested. The quadratic turns over at 0.37 Å, so it must not be extrapolated there.

**Should you proceed to the full Hessian-weighted minimum-energy ISR?** Yes, but conditionally, and not as a further Wu–Boxer validation.

What this benchmark establishes:
- the field response to one prescribed structural coordinate is quadratic to within its numerical uncertainty over 0.2 Å;
- k and k₂ can be resolved at reasonable cost.

What it does not establish: anything about the structural or energetic side of ISR. That side needs the Hessian, a stationary or explicitly constrained reference, and a multidimensional displacement space.

Conditions that follow from these results:
- include the field-curvature (k₂) term, or restrict displacements below about 0.05–0.08 Å;
- start from a relaxed or explicitly constrained reference;
- compare against your own same-protocol DFT, because the published reference geometry cannot be reproduced (2.48 Å is not in 5KP4 or 1OH0);
- control MK grid noise with the 30-orientation paired protocol, or with a smoother charge model that is validated against MK first.

## Files

- **This study:**
  - `SECOND_ORDER_PROTOCOL.json` and `SECOND_ORDER_PROTOCOL_AMENDMENT_{1,2,3}.json`
  - `STAGE1_ORIENTATION_DECISION.json`
  - `ESP_NUMERICAL_CONVERGENCE.csv`, `CURVATURE_CONVERGENCE.csv`
  - `SECOND_ORDER_FROZEN_PREDICTIONS.json` and `.sha256`
  - `SECOND_ORDER_FORWARD_PREDICTIONS.csv`, `SECOND_ORDER_INVERSE_PREDICTIONS.csv`
  - `LINEAR_VS_SECOND_ORDER_COMPARISON.csv`, `SECOND_ORDER_VALIDATION.json`
  - Figure: `SECOND_ORDER_COMPARISON.{pdf,svg,png}`
    - (a) ΔF(s) with first- and second-order ISR, stencil points, endpoints and published shifts;
    - (b) truncation error against own DFT, with the ±10% criterion;
    - (c) 1-D inverse, showing the 14.7 MV/cm no-root region.
- **Code** (`scripts/`): `so_evaluate.py` (checkpointed evaluator; the as-launched v1 is archived in `raw/`), `so_stage1_decision.py`, `so_freeze.py`, `so_report.py`. They import `../scripts/wb.py` read-only.
- **Structures and charges:** `geometries/` (all displaced geometries); `charges/` (MK charges for every evaluation).
- **Raw:**
  - `raw/` holds per-evaluation rows (`*.rows.jsonl`), consolidated records (`*.json`), SCF logs, densities (`*_dm.npy`) and chain logs;
  - the failed 10⁻¹² SCF log is kept as `raw/tightref_sp0_000_scf_1e-12_UNCONVERGED_200cycles.log`.
- **Provenance notes:**
  - Mac sleep (05:11–12:40) stretched wall time.
  - About 15 min of unsaved s = +0.05 evaluations were lost when I stopped the first chain without noticing that s = 0 had already finished; its saved SCF density was reused.
  - No completed result was recomputed.
