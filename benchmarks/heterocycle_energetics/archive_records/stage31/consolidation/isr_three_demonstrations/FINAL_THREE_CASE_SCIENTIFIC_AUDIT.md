# Final three-case scientific audit (Phase 2)

Written 2026-10-26.
- **Scope.** Quantitative completion of the three provisionally approved ISR demonstrations, by read-only post-processing of archived data.
- **No QM.** No new quantum-chemical calculation was run.
- **No frozen file was modified.** All 217 archived inputs are hash-verified as unchanged. Every CSV/JSON output regenerates byte-for-byte (`REPRODUCIBILITY.md`).

**Case selection.** No archived evidence contradicts the Phase-1 selection, so the three cases stand. One Phase-1 statement about Stage-17 detection ("2 of 4") was wrong and is corrected in `ERRATUM_PHASE1.md`. It does not affect the selection.

---

## 1. Compact scientific summary

**Case 1 — ISR works in its validated regime.**
- **Prediction.** For 1,2,4-triazine, the full 21-mode first-order ISR solution predicted a displacement (max atom 0.019 Å) to change f⁻(N2) by ±0.010 e.
- **Independent QM at exactly that geometry** gives +0.010055 / −0.009843 e: errors of 0.55 % and 1.57 % of the target, 7 % and 20 % of the frozen band.
- **Energy.** The QM deformation energy equals the harmonic prediction to 0.9998 / 0.9995.
- **Provenance.** All values were recomputed from raw Multiwfn charges and raw SCF energies. The criteria were frozen before the QM.
- **Replication.** A separate prospective seeded study (Stage 28) certified 4/4 f⁻ targets on two other heterocycles.

**Case 2 — Why the molecule responds as it does.**
- **Symmetry.** It removes all 6 out-of-plane modes exactly (|J| ≤ 2×10⁻¹¹).
- **Distribution.** The compliance spreads over 6 in-plane modes (90 %): ring-angle deformation 45 %, ring stretching 42 %, C–H in-plane bending 12 %.
- **Collective coordinate.** These motions combine into an in-plane counter-rotation of the adjacent ring nitrogens: ∠N1–N2–C3 opens by 2.05° and ∠C6–N1–N2 closes by 1.70°, with bond changes ≤ 0.006 Å.
- **Single-angle actuator.**
  - Clamping that one angle keeps 79.6 % of the response harmonically, 78.9 % in QM.
  - Reaching the full target through it costs exactly 1/r = 1.257× the minimum strain (QM 0.987 / 1.013 of prediction).
  - An unweighted gradient step would cost 1.417× (model only).

**Case 3 — When not to trust a local inverse response.**
- **Outcome.** For the methylaminyl radical at Δω = ±0.05 eV, first-order ISR closes (0.35 / 1.84 meV), but second-order ISR fails (11.4 / 44.2 meV). There is no electronic event, no W error, and no root-selection error.
- **Mechanism.** The required multiplier (±6.83) lies beyond two antisymmetric, torsion-dominated response poles (+2.20 / −3.92). The surrogate therefore reaches the target only next to a pole, with a diverging methyl-torsion amplitude.
- **The correct answer** at −0.05 eV is a different conformer: a 60° methyl rotation at 42.5 % of the ISR-1 energy.
- **Detection.** The frozen Stage-13 pole rule, applied out of sample to Stage 17, caught all 4 pole failures and 6/9 failures overall.

---

## 2. Numerical agreement and errors

| Conclusion | Value (units) | Exact source / record | Method | Status | Limitation |
|---|---|---|---|---|---|
| Triazine ISR-1 reproduces from archived inputs | stored Q = Δ·K⁻¹J/κ to 2.8×10⁻¹⁷; QM geometry = r0 + N·Q to 4.9×10⁻¹³ Å | `stage23/setup/triazine124/system.npz`; `challenge.json` attempts[0].Q; `isr1/qm/*_N.out` [INPUT] | recomputation + parsed coordinates | VERIFIED | — |
| QM change, +0.010 e target | +0.01005485 e; error +5.485×10⁻⁵ e (0.549 %) | `isr1/qm/s1.00_mwfn/*.log` + `r0_qm/mwfn_r0/*.log`, Hirshfeld atom 2 | q(N−1) − q(N), raw 8-decimal | VERIFIED | same method as the gradient |
| QM change, −0.010 e target | −0.00984324 e; error +1.568×10⁻⁴ e (1.568 %) | `triazine124_scalar_m/...` | same | VERIFIED | same |
| Energy ratio QM / Δ²/2κ | 0.99982 (+), 0.99947 (−) | `s1.00_N.out`, `r0_qm/n0.out`; `s23_engine.validate_cs` | raw SCF energies | VERIFIED | single point at an unrelaxed structure |
| Stage-23 denominator | 14 full / 4 partial / 6 rejected (24) | `stage23/run/CHALLENGES.csv` | count | VERIFIED; "16 full" headline FAIL | — |
| Stage-28 f⁻ replication | 4/4 certified, errors 0.19–5.67 % | `stage28/phaseB/run/challenges/*_scalar_*/challenge.json` | record | VERIFIED (record) | domain C failed T1 because of SETUP_INVALID molecules |
| Out-of-plane coupling | 6 modes, \|J\| ≤ 1.8×10⁻¹¹, share 1.0×10⁻¹⁹ | `system.npz` (J_fminus, N) | parity overlap ±1 to 2×10⁻¹⁵ | VERIFIED | — |
| 90 % of κ in 6 in-plane modes | cumulative 0.9003 | `system.npz` | ranked c_i/κ | VERIFIED | — |
| ∠N1–N2–C3 opening | +2.038° (linear), +2.046° / −2.029° (finite) | `system.npz` | Wilson row × Q; finite angle | VERIFIED | — |
| Retention of the angle clamp | r = 0.795581 (harmonic); QM 0.007885 e = 78.9 % of target | `stage25/run/ACTUATOR_SCREEN.json`; `demo/triazine124_p_isr_value` raw Multiwfn | K⁻¹-metric cos²; QM constrained optimum | VERIFIED | one coordinate, one molecule |
| Single-angle vs full-response energy | 0.3800 vs 0.3023 kcal mol⁻¹ (×1.257); QM 0.3750 / 0.3848 vs 0.3023 | `demo/*_full/constrained_N.out`; `system.npz` | ΔE_ISR/r; raw SCF | VERIFIED | QM procedures differ (constrained optimum vs single point) |
| Stage-25 ratios | 0.987 / 1.013 (vs pre-QM 0.3800); 0.995 / 1.004 (certification; denominator ½qᵀKq of the realised structure) | `demo/*_full/demo.json`; `s25_qm.demo` | rebuilt from parsed geometry | VERIFIED | — |
| Unweighted vs Hessian-weighted step | 1.417× harmonic strain | `system.npz`; `MATCHED_METHOD_RESULTS.json` M4 | minimum-norm in vibrational subspace | VERIFIED (model only) | never QM-tested |
| Methylaminyl ISR-1 errors | +0.355 / +1.838 meV | `stage11/methylaminyl/target_qm/*.fingerprint.json` | ω = μ²/2η from stored α frontier energies | VERIFIED | +0.05 margin 0.16 meV |
| Methylaminyl ISR-2 errors | +11.411 / +44.231 meV | same | same | VERIFIED | — |
| Roots | 6/6 real roots per sign; λ agree to 2×10⁻¹²; selected = lowest | `stage12/model/stationary_roots.json` | independent spectral enumeration + inertia | VERIFIED | Stage-12 SLSQP search SOURCE-REPORTED |
| Poles and symmetry | +2.2031 / −3.9193; parity −1.000 / −0.9999; κ share 0.02 % / 0.06 % | `stage10/.../stage1/*.npy`, `stage11/methylaminyl/W_omega_modes*.npy` | generalised eigenproblem; reflection overlap | VERIFIED | approximate Cs (0.014 Å) |
| Conformational branch | 60.36° rotation; 0.0027046 Eh = 42.5 % of the ISR-1 QM energy | `stage12/benchmark_path_qm/qm_00049.fingerprint.json`; `nonlinear_benchmark.json` | dihedrals from stored coordinates | VERIFIED | 4-start local search, not global |
| Frozen rule on Stage 17 | TP 6, FN 3, FP 1, TN 5 (+1 not classifiable) | `stage17/run/radicals/*/candidates.json`, `endpoints/full_*.json` | predeclared rule, metrics recomputed to 2.8×10⁻¹² | VERIFIED | n = 15, descriptive |
| Conventional baseline | CCO 8/9 vs ISR 7/9; triazine coupled first-target cost 2.61 vs 3.02 alloc core-h | `stage25/BASELINE_COMPARISON.csv`; `SCIENTIFIC_AUDIT.md` | record | SOURCE-REPORTED (9-challenge count) / VERIFIED (record) | CCO seeded with ISR gradients |

---

## 3. Strongest physical insight from Case 2

**A distributed, symmetry-filtered vibrational response collapses onto one chemically local coordinate.**
- The electronic change at N2 is "paid for" by soft in-plane ring motions spread over six normal modes. No single mode carries more than 29 %.
- The Hessian weighting combines them into an in-plane counter-rotation of the two adjacent nitrogens (N2 opens, N1 closes).
- Consequently one internal coordinate, the ring angle at the reactive atom, captures 79.6 % of the response. The QM-confirmed price of using only that coordinate is exactly the reciprocal of that fraction.

These are closed-form consequences of established constrained-compliance theory. The new content is quantitative confirmation by independent QM: 0.7885 vs 0.7956×10⁻² e, and 0.375 / 0.385 vs 0.380 kcal mol⁻¹.

What it does not show: that f⁻ drives the triazine's protonation selectivity. Stage 27 found the sign only; the magnitude comes from the cations' own angle preferences.

## 4. Actual cause of failure in Case 3

**Second-order (quadratic-surrogate) pole breakdown driven by the methyl torsion, compounded by a lower conformational branch.**
1. The C–N torsion has negligible first-order coupling (0.07 % of κ) but the largest curvature-to-stiffness ratio (W₁₁/K₁ = 0.21, 4.7× any other mode).
2. Two mirror-antisymmetric tuning modes containing it put response poles at +2.20 and −3.92, inside the required multiplier ±6.83.
3. The surrogate can then meet the target only next to a pole, at margins 0.007 / 0.020 and condition numbers 10⁴. There it prescribes a 30–40° straight-line torsion with displacement inflated 2.2–2.6×.
4. Fourth-order terms dominate at that amplitude, and the straight-line extrapolation also stretches C–H bonds (0.30 Å at +0.05 eV). QM therefore gives 1.5× and 5.3× the harmonic energy and misses the target by 11 and 44 meV.

**Not the cause:** electronic events (NO_EVENT, gaps ≥ 0.55 eV, overlaps ≥ 0.9992), the W finite-difference scale (poles stable to < 0.05 %, same failure with W(0.006)), or root selection (the selected root is the lowest of the 6 real roots).

At −0.05 eV the physically correct answer is a different conformer (a 60° methyl rotation). No local Taylor model around R0 can represent it.

## 5. Does the frozen pole diagnostic predict failures?

**Partially.**
- **Sensitivity 6/9; specificity 5/6** on the 15 classifiable Stage-17 paths. The rule was applied unchanged and out of sample, after a locked predeclaration.
- **Pole failures:** detects all 4 of the pole-attributed failures (margins 10⁻⁸–10⁻³).
- **Misses:**
  - two non-local/curvature failures just inside its thresholds (cond 848 vs 1000; ratio 1.16 vs 1.50);
  - one electronic-event failure, which is the event layer's job.
- **Conservative flag:** one passing path (cond 1270).
- **Within Stage 13:** the rule never fired (14/14 SAFE, all PASS), so it had no sensitivity test there.

It is a useful screen for pole-type breakdown only. It must be used with the structural-envelope and event gates, and it must not be retuned on these data.

---

## 6. Unresolved evidence issues

| Issue | Status | What would resolve it |
|---|---|---|
| Single-scale (0.003 Å) f⁻ gradient for the triazine | INCONCLUSIVE as a general numerical claim (closure bounds it for this target) | two-scale stencil (new QM, ~1–2 core-h, optional) |
| No cross-method check at the 1,2,4-triazine endpoints | INCONCLUSIVE | PBE0 single points + Multiwfn at 2 endpoints and R0 (new QM, ~0.1–0.2 core-h, optional) |
| Constrained optimality of the scalar ISR-1 endpoint | INCONCLUSIVE | a constrained QM optimisation at fixed Δf⁻ (new QM, optional) |
| Stage-12 global surrogate SLSQP search, pole-partner QM closures, path polynomial fit | SOURCE-REPORTED | re-reading the Stage-12 records in detail (zero QM; not required for the conclusions) |
| Stage-12 pool separation over 10 radicals | SOURCE-REPORTED | recompute from stored Stage-7/11 arrays (zero QM) |
| CCO 8/9 vs ISR 7/9 pooled count | SOURCE-REPORTED | recount from Stage-25/28 baseline records (zero QM) |
| PED percentages | VERIFIED with a stated approximation (diagonal-F capture 0.87–1.75) | full-F PED or an alternative coordinate set (zero QM) |
| Phase-1 "2/4 detection" statement | **FAIL** (corrected) | done (`ERRATUM_PHASE1.md`) |
| Stage-23 "16 full" headline | **FAIL** (pre-existing erratum) | use 14 / 4 / 6 |

**No indispensable calculation is missing.** All three questions are answered at manuscript level from archived data.

## 7. Constraints honoured

- ISR is presented as standard constrained Hessian-weighted minimisation (first exact-Hessian SQP step; second-order KKT; inverted compliance). No new theorem is claimed.
- No computational superiority is claimed. The only matched total-cost record favours CCO for one target.
- No Stage-31 angle prediction or parent-calibrated sensitivity is used as full-ISR evidence.
- Harmonic deformation energies are kept separate from signed reaction-energy terms.
- The 418 matched radicals are not treated as ISR validations.
- No source-reported value was converted to VERIFIED without recomputation or a raw-record read. Phase-1 statuses are preserved, and Phase-2 statuses are added in separate columns.

## 8. Exact paths

Base directory: `/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/consolidation/isr_three_demonstrations/`

- **Figures:**
  - `figures/Figure1_triazine_ISR_closure.pdf` / `.png`
  - `figures/Figure2_triazine_mechanism.pdf` / `.png`
  - `figures/Figure3_methylaminyl_breakdown.pdf` / `.png`
- **Reports:** `CASE1_RESULTS.md`, `CASE2_RESULTS.md`, `CASE3_RESULTS.md`, `MODE_CHARACTER_ANALYSIS.md`, `POLE_RULE_PREDECLARATION.md`, `POLE_RULE_VALIDATION.md`, `COMPARATIVE_INTERPRETATION.md`, `FIGURE_CAPTIONS.md`, `REPRODUCIBILITY.md`, `ERRATUM_PHASE1.md`, this file.
- **Data:**
  - `CASE1_NUMERICAL_DATA.csv`, `CASE2_NUMERICAL_DATA.csv`, `CASE3_NUMERICAL_DATA.csv`;
  - `EVIDENCE_LEDGER.csv`, `MANIFEST_SHA256.json`;
  - `source_data/*.csv`, `results/*.json`, `results/mode_characters.csv`.
- **Code:** `run_all.sh`, `analysis/*.py`.
