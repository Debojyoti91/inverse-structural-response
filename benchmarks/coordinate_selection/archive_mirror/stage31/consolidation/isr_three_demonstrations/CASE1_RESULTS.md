# Case 1 — Full 21-mode ISR prediction and independent QM closure

1,2,4-Triazine, Hirshfeld condensed f⁻ at N2, prescribed changes Δ = +0.010 e and −0.010 e (Stage 23).

Written 2026-10-26.
- **Zero QM.** Everything below is reconstructed from archived arrays, raw QM output files and records.
- **Script:** `analysis/a1_case1.py`. **Machine-readable results:** `results/case1.json`. **Table:** `CASE1_NUMERICAL_DATA.csv`. **Figure:** `figures/Figure1_triazine_ISR_closure.{pdf,png}`.
- **Status words:** as in `EVIDENCE_LEDGER.csv`.

## 1. What was solved, and with which inputs (VERIFIED)

| Item | Value | Verification |
|---|---|---|
| Reference state | closed-shell RKS B3LYP-D3(BJ)/aug-cc-pVDZ minimum R0; 21 vibrational modes, all K > 0 (lowest 319.6 cm⁻¹) | `system.npz`, `system.json` |
| Coordinates | Q in mass-weighted normal-mode amplitudes (bohr amu^½). Cartesian x[Å] = r0[Å] + (N·Q)[bohr] × 0.52917721092 | NᵀMN = I to 1.8×10⁻¹⁵; NᵀHN = diag(K) to 5×10⁻¹⁵ relative |
| Masses | integer nominal masses (PySCF `atom_mass_list()` default, the project convention) | as above |
| Property gradient | J = Nᵀ·∇f⁻ (central differences at 0.003 Å, Multiwfn raw 8-decimal Hirshfeld charges) | J reproduced from the Cartesian gradient to 7×10⁻¹⁸ |
| Equation | first-order ISR over all 21 modes: Q = Δ·K⁻¹J / (JᵀK⁻¹J) | rebuilt Q equals stored Q to 2.8×10⁻¹⁷ |
| Active subspace | all 21 vibrational modes. The 6 out-of-plane modes receive exactly zero amplitude by symmetry (Case 2) | — |
| Compliance | κ_f = JᵀK⁻¹J = 0.103774 e² Eh⁻¹ | recomputed = record |
| Geometry actually computed by QM | equals r0 + N·Q to 4.9×10⁻¹³ Å (s = 0.5, s = 1.0 and the fresh-guess run, both signs) | parsed `[INPUT]` coordinates of the PySCF outputs |
| Pre-registration | criteria frozen 2026-10-20 13:23:46 (20/20 frozen files still match); setup written 13:57:44; challenges 14:03:35 (+) and 14:09:02 (−) | SHA-256 + record timestamps |

## 2. Prediction vs independent QM (all values VERIFIED from raw files)

| Quantity | Δ = +0.010 e | Δ = −0.010 e | Unit |
|---|---|---|---|
| Prescribed change | +0.010000 | −0.010000 | e |
| ISR-1 first-order change J·Q | +0.010000 (residual 0) | −0.010000 (residual 0) | e |
| f⁻(N2) at R0, raw Multiwfn q(N−1) − q(N) | 0.19322407 | 0.19322407 | e |
| f⁻(N2) at the predicted structure, raw | 0.20327892 | 0.18338083 | e |
| **Independent QM change** | **+0.01005485** | **−0.00984324** | e |
| Absolute error (QM − prescribed) | +5.485×10⁻⁵ | +1.5676×10⁻⁴ | e |
| **Relative error** | **0.549 %** | **1.568 %** | — |
| Error / certification band (0.0008 e) | 0.069 | 0.196 | — |
| Predicted harmonic deformation energy Δ²/2κ | 4.81817×10⁻⁴ Eh = 0.30234 | same | kcal mol⁻¹ |
| QM deformation energy E(endpoint) − E(R0), raw SCF energies | 4.81728×10⁻⁴ Eh = 0.30229 | 4.81562×10⁻⁴ Eh = 0.30218 | kcal mol⁻¹ |
| **Energy ratio QM / harmonic** | **0.99982** | **0.99947** | — |
| Vertical IP change (unconstrained cross-talk), QM | −18.85 | +5.26 | meV |
| Vertical IP change, first-order prediction J_IP·Q | −12.09 | +12.09 | meV |
| Displacement, Eckart frame \|N·Q\|: rms / max atom | 0.00928 / 0.01870 | same | Å |
| Displacement, Stage-23 metric (unweighted Kabsch alignment): rms / max atom | 0.00905 / 0.02069 | 0.00905 / 0.02069 | Å |
| Out-of-plane displacement, max | 4×10⁻¹² | same | Å |
| ∠N1–N2–C3 change (finite) | +2.046 | −2.029 | deg |

**Exact energy-ratio definition** (`stage23/scripts/s23_engine.py`, `validate_cs`). The ratio is

  [E_RKS(continued SCF at the predicted structure, s = 1.00) − E_RKS(R0)] / [Δ²/(2κ)]

It is the QM single-point energy of the unrelaxed predicted geometry, divided by the harmonic minimum strain energy for the target. Recomputed from the raw `.out` energies it is 0.999815 and 0.999470, agreeing with the records 0.9998154 and 0.9994698 to the 12-decimal printout.

**The reported 0.55 % and 1.57 % response errors and the 0.9998 / 0.9995 energy ratios are VERIFIED**, from the raw Multiwfn charges and raw SCF energies, not only from the JSON records.

## 3. Four different claims, kept separate

| Claim | Evidence | Status |
|---|---|---|
| **Algebraic first-order target attainment.** J·Q = Δ exactly | true by construction (residual 0). Says nothing about QM | VERIFIED (trivially) |
| **Independent QM closure.** At the predicted geometry, a fresh QM calculation gives the prescribed change within the band | +0.010055 / −0.009843 e; closure 6.9 % and 19.6 % of the band. Same SCF root (fresh-guess minus continued: ≤ 7×10⁻¹³ Eh); neutral internally and externally stable, cation internally stable; cation ⟨S²⟩ ≤ 0.7562; hole identity and continuity checks passed at s = 0.5 and 1.0 | VERIFIED |
| **Local structural stability** | R0 is a verified minimum (21 positive K, rigid-body frequencies ≤ 4.4 cm⁻¹). The predicted structure is **not** a stationary point. At the +0.010 e structure, Stage 25 measured a maximum QM atomic force of 1.31 nN, of which 0.65 nN is not along the ∠N1–N2–C3 actuator. The electronic change exists only while the geometry is held (Stage-25 release test: the clamped structure relaxes back to R0, rmsd 0.0019 Å). Gate 2 (structural locality) PASS; connectivity preserved; largest bond change 0.0067 Å | VERIFIED (record values for forces) |
| **Global constrained optimality** (lowest energy among all structures with Δf⁻ = Δ) | Not established. No constrained QM optimisation was run for the scalar f⁻ target. ISR-1 is the minimiser of the harmonic surrogate. The 0.9998 ratio shows the harmonic energy is accurate at this point, not that the point is optimal. Nearest evidence: on the coupled triazine target the conventional constrained optimiser (CCO) converged to 0.297 vs ISR 0.304 kcal mol⁻¹ (2 % lower). Frozen project interpretation: an ISR energy is an upper bound on the lowest constrained energy | INCONCLUSIVE |

## 4. Stage-23 denominator (corrected; the "16 full" headline is FAIL)

A recount of `stage23/run/CHALLENGES.csv` (24 challenges) gives:
- **14 full** (12 ISR-1 + 2 ISR-2), **4 partial** (trust-region-limited ISR-2) and **6 rejected**;
- in application C, the four triazine challenges (scalar ±, coupled ±) are all ISR-1 CERTIFIED, and the two imidazole coupled challenges were rejected (later recovered by Stage-24 reduced ISR-2).

The report headline "16/24 full" is an arithmetic error already recorded in `stage25/BENCHMARK_LEDGER.csv`. It must not be repeated.

## 5. Stage 28 as a separate supporting replication

The 1,2,4-triazine was **not** a randomly selected blind test:
- it was chosen purposively for application C in the Stage-23 feasibility audit;
- only the closure test was pre-registered.

Stage 28 is a different study, drawn prospectively with `numpy.random.default_rng(20261028)` and written before any Stage-28 QM. In it:
- domain C took one azine per stratum (1,2,3-triazine) plus a pooled extra (1,2,5-thiadiazole);
- the 1,2,4-triazine was **explicitly excluded** as "Stage-23 system and Phase-A parent".

| Molecule (Stage 28) | Target | QM change | Error | Relative | QM/harm. | Route |
|---|---|---|---|---|---|---|
| 1,2,3-triazine | +0.010 e | +0.009433 | −5.67×10⁻⁴ | 5.67 % | 1.0015 | ISR-1 |
| 1,2,3-triazine | −0.010 e | −0.010407 | −4.07×10⁻⁴ | 4.07 % | 0.9981 | ISR-1 |
| 1,2,5-thiadiazole (react atom S) | +0.010 e | +0.009963 | −3.7×10⁻⁵ | 0.37 % | 0.9990 | ISR-1 |
| 1,2,5-thiadiazole | −0.010 e | −0.010019 | −1.9×10⁻⁵ | 0.19 % | 1.0019 | ISR-1 |

All four are certified (VERIFIED from the `challenge.json` records). In the same Stage-28 domain, 3 of 12 molecules failed the predeclared state definition (SETUP_INVALID), and the predeclared scalar-transfer criterion T1 was **not met** in domain C (SOURCE-REPORTED, `STAGE28_REPORT.md`). The replication supports the claim conditional on a valid electronic-state setup, not unconditionally.

## 6. Conventional comparison (no superiority claimed)

- **Mathematical status.** ISR-1 is mathematically the first step of an exact-Hessian SQP / Newton–Lagrange iteration from a minimum. It is the standard constrained Hessian-weighted minimum-norm solution, not a new theorem.
- **Optimiser comparison.** Across the 9 matched coupled challenges (Stages 23, 25, 28), the conventional constrained optimiser certified 8/9 and ISR 7/9. CCO was cheaper in 6/7 where both certified, and ISR breaks even only after 2.6–7.8 targets per molecule (SOURCE-REPORTED).
- **Cost on this target.** For the triazine coupled target, ISR's first-target cost was 3.02 alloc core-h against CCO's 2.61 (break-even 2.6 targets; record values in `stage25/BASELINE_COMPARISON.csv`).
- **Metric-free step.** A minimum-Cartesian-norm step along ∇f⁻ (no Hessian weighting) needs 1.417× the harmonic strain for the same first-order change. That is a model-level comparison, never QM-tested (Case 2).

## 7. Limitations

1. The target is small: 5 % of f⁻, max atom 0.019–0.021 Å, 0.51 k_BT. This shows the method working where its model holds; Case 3 shows where it does not.
2. The f⁻ gradient was computed at one finite-difference scale (0.003 Å). The closure (0.55–1.6 %) bounds its effect on this target only (INCONCLUSIVE as a general numerical claim).
3. Certification used the same functional, basis and Hirshfeld route as the gradient: an independent calculation, not an independent method. There is no PBE0 check at these two endpoints; the Stage-28 replicates have one.
4. The IP cross-talk is 56 % larger than predicted for +Δ. Its odd part is predicted exactly; the even part is second order and not modelled (Case 2).
5. A change in f⁻ is not a demonstrated change in protonation or alkylation selectivity (Stage 27).
