# Counterfactual evidence matrix (Part A): completed comparisons in Stages 0–31

Written 2026-10-23. **Zero QM; nothing recomputed; nothing changed.** Every row is a completed calculation whose frozen outcome is quoted from the named report.

Status of evidence:
- **P** = prospective, under criteria frozen before the data.
- **D** = development or purposive cohort.
- **R** = retrospective analysis of stored data.

## A1. Conventional / nonlinear optimisation benchmarks (ISR vs an iterative QM optimiser on the same target)

| ID | Stage | Comparator | Systems / paths | What was compared | Frozen outcome | Ev. |
|---|---|---|---|---|---|---|
| A1.1 | 8 | Exact 3-mode constrained QM | azanyl −0.05 eV | branch-aware ISR-2 vs exact optimiser | closure 2.9×10⁻⁷ eV; energy within 5.5×10⁻⁹ Eh | D |
| A1.2 | 12 | Local full-vibrational constrained QM | methylaminyl ±0.05 | ISR-1 / reduced ISR-2 vs reference energy | reference 0.0027 / 0.0056 Eh vs linear 0.0064 / 0.0062 Eh; reduced-mode solutions close but miss the minimum | D |
| A1.3 | 13 | Nonlinear constrained QM fallback (SLSQP) | 2 paths without a quadratic root | linear ISR start vs R0 start; endpoint excess | linear ISR energy +24 % and +83 % above the fallback minimum. Linear start converged in 2/2 (6 and 10 iterations) vs R0 start 1/2 (10; and 75 without convergence) | P |
| A1.4 | 14 | Nonlinear fallback | 5 paths | routing and initialisation | 5/5 converged; linear ISR start usable in 3/5 (two linear endpoints 0.42/0.56 Å away, missing by +0.31/+1.47 eV); constrained minima far below the rejected endpoints (0.00151 vs 0.0266 Eh quadratic) | P |
| A1.5 | 15 | Nonlinear energy audit | 6 accepted ISR-2 endpoints | endpoint energy excess | 0.007 %, 4.9 %, 7.8 %, 58 %, 137 % (5 converged); 1 not converged | D |
| A1.6 | 17 | Nonlinear constrained QM | 16 paths, 8 radicals | ISR-2 certification vs nonlinear realisation; energy audit | ISR-2 accepted 5/16; nonlinear certified 10 (every one converged from the ISR-1 start); 1 unresolved; accepted-endpoint excess 0.03–30 % (same basin in all audits) | P |
| A1.7 | 19 | Trust-region controller (TRA) | B2, B4, B5 | step-limited ISR-type control vs TD3 actions | B2 one step to the boundary then STALLED; B4/B5 identical to C2 | D |
| A1.8 | 23 | CCO (SQP, model Hessian + BFGS, Broyden Jacobian seeded with ISR R0 gradients) | 3 coupled challenges | certification, strain, cost | ethyl CCO certified where ISR failed; imidazole converged (certification budget-stopped); acrylonitrile not converged in 12 | D |
| A1.9 | 25 | CCO | 6 coupled challenges | certification, strain, setup/marginal cost | **CCO 5/6 vs ISR 3/6 (4/6 with Stage-24)**; strain within 2–3 %; break-even 2.6–7.8 targets | D |
| A1.10 | 28 | CCO | 3 coupled (pooled with A1.9 → 9) | same | pooled **CCO 8/9 vs ISR 7/9**; CCO cheaper in 6/7 where both certified | P |
| A1.11 | 18B/18C | TD3 closed loop vs C2 controller | B2, B4, B5 | QM-certified policy actions | TD3 actions certified but stall 27–39 meV short; C2 ≤ 1.3 meV on B4/B5 in one step | D |

## A2. Linear (ISR-1) vs quadratic (ISR-2) comparisons with independent QM closures

| ID | Stage | Systems | Linear | Quadratic | Ev. |
|---|---|---|---|---|---|
| A2.1 | 3/5 | hydroxymethyl +0.05 | closure 8.9 meV | 0.71 meV | D |
| A2.2 | 6 | hydroxymethyl, 6 targets ±0.02…±0.10 | PASS only at ±0.02 (≤ 1.6 meV); 42 meV at −0.10 | PASS at all six (≤ 1.8 meV) | D |
| A2.3 | 7 | 5 radicals × ±0.05 | MAE 5.9 meV | MAE 1.69 meV; 90 % PASS; azanyl −0.05 fails (branch event) | D |
| A2.4 | 11 | 10 radicals × ±0.05 (5 prospective) | MAE 4.9, RMSE 6.9 meV; energy-prediction MAE 1.0×10⁻⁴ Eh | MAE 3.0, RMSE 10.2 meV (methylaminyl pole); energy MAE 9.1×10⁻⁴ Eh | P (5) / D (5) |
| A2.5 | 13 | 8 radicals, 16 paths | 7 PASS / 7 PARTIAL / 2 FAIL | 14/14 PASS (2 paths without a root) | P |
| A2.6 | 14 | 8 flexible radicals | context points only | 11 PASS / 1 PARTIAL / 3 FAIL of 15 candidates; 4 closure-passing rejected by the envelope | P |
| A2.7 | 17 | 8 radicals, 16 paths | ISR-1 closure 0.4–43 meV; validated local in 5/16 | 5 accepted; 10 routed to nonlinear | P |
| A2.8 | 22 | B2/B4/B5 joint ±50/±75 meV | 8 JOINT_ISR1 | 4 ISR-2-only (ISR-1 η error ∝ Δ², −2.3…−3.5 meV) | D |
| A2.9 | 23 | 24 challenges | 12 full | 2 full ISR-2; 4 partial (admissibility) | D |
| A2.10 | 24 | 4 rejected coupled | — | reduced ISR-2: imidazole 2/2; acrylonitrile refused (cos 0.97–0.99) | D |
| A2.11 | 28 | 36 valid-setup challenges | 26 single-shot | reduced ISR-2: 5 full + 1 at 99.5 %; 2 trust-region partial; 2 ill-conditioned | P |

## A3. Independent QM closure / certification of predicted structures (outside A2)

| ID | Stage | What was predicted | Independent check | Outcome | Ev. |
|---|---|---|---|---|---|
| A3.1 | 9 | branch-aware endpoint (azanyl) | single point | +2.9×10⁻⁷ eV | D |
| A3.2 | 15 | thiophen-3-yl ±0.05 with 12 spectator events | single point | both within 2×10⁻⁵ eV | P |
| A3.3 | 20 | η ±25 meV, 6 challenges | single point + stability + continuation | 6/6; closure equals the pre-QM ½QᵀW_ηQ | D |
| A3.4 | 21 | joint ω/η, 6 | same | 6/6; ω drift equals ½QᵀW_ωQ | D |
| A3.5 | 23 | domain-A ISR-1 misses | QM | predicted 9.6/11.9 meV vs measured 9.3–9.6/11.7–11.9 meV | D |
| A3.6 | 24 | subspace directional curvature | ±Q₁ endpoints | ≤ 1 % | D |
| A3.7 | 25 | actuator setting, energy, force | constrained QM optimisation | Δf⁻ +0.00987/−0.01000 e; Δgap +100.4/−99.5 meV; energies 0.995–1.026 of harmonic; forces 1–4 % | D |
| A3.8 | 25 | retention r·Δ at the ISR-1 clamp value | constrained QM | triazine 0.00789 vs 0.00796 e; acrylonitrile 71.4 vs 71.2 meV | D |
| A3.9 | 25 | clamp release | unconstrained relaxation | returns to R0 (RMSD 0.0019 / 0.0001 Å) | D |
| A3.10 | 28 | 6 certified endpoints | PBE0 single points | 5/6 inside the band | P |
| A3.11 | 31 | frozen Δθ of T01–T03, T05, T06 (additive increments, not ISR) | Tier-1 QM geometry | ≤ 0.031° | P |

## A4. Same-composition energy counterfactuals (clamped-actuator decompositions)

| ID | Stage | Molecule(s) | Counterfactual | Outcome | Ev. |
|---|---|---|---|---|---|
| A4.1 | 26 | P5 vs CF1 (P5 clamped at θ(M)) | f⁻(N2) and energy | strain part +0.0039 e (Pr1 0.0036, Pr2 0.0037); E(CF1) − E(P5) 0.050 kcal/mol = prediction | D |
| A4.2 | 27 | parent triazine ±2.561° ladder | δ(N2−N1) with clamped cations | −13.31 / +13.86 kJ/mol; PBE0 within 0.13; linear 0.96 | D |
| A4.3 | 28 | P5 vs M (CF1 cations) | A(N2−N1) | −5.30 vs A_pred −5.20 (AGREE); N −2.97 (22 % of target) | D molecule, pre-declared test |
| A4.4 | 30 P4 | L21 (C block) | A, C, R | A −9.33 vs −8.97; γ 0.540 (PBE0 0.529) → E1 (PASS) | D |
| A4.5 | 30 P4-A4 | L21 N1H⁺ syn-N4 start | conformer | converged to the original; E1 conformationally validated | D |
| A4.6 | 31 R2 | T01, T02, T03 | A, C, R | A −17.18 / −7.59 / −10.05 vs A_pred −16.65 / −7.24 / −9.79 (3/3 AGREE) | **P** |
| A4.7 | 31 R2 | T06 (chemistry control) | A, C, R | INDETERMINATE (CF-neutral L_E strain −0.069 < −0.05); values A −3.77 vs −3.89 not counted | P |
| A4.8 | 31 R2 | Q06 (chemistry control) | A, C, R | A −0.96 vs −0.92 (unresolved); C +46.0 | P |
| A4.9 | 31 Q06-SENS | Q06 anti-OMe | A, C, R | A stable (−0.98); ΔC −13.7 (rotamer) | P (separately labelled) |
| A4.10 | 31 R3 | T01, T02 | PBE0 decomposition | γ 0.732 / 0.534 | P |

## A5. Independent-method validation (method, code or experiment other than the production route)

| ID | Stage | Independent reference | Quantity | Outcome |
|---|---|---|---|---|
| A5.1 | 0 | native D3(BJ) vs separate D3 | energy/gradient closure | 9.7×10⁻¹³ Eh; 3.9×10⁻¹⁴ Eh/bohr |
| A5.2 | 16 | κ by two routes (Σb²/K vs gᵀH⁺g) | κ_ω | 2×10⁻¹⁵ relative |
| A5.3 | 18C | Multiwfn (Gaussian-protocol Hirshfeld) vs dataset | 13 descriptors | charges RMS 0.0002 e; all features ≤ 0.0051 σ |
| A5.4 | 23 | analytic vs FD ΔSCF IP gradient | J_IP | recorded as `ip_fd_vs_analytic_rel` in every setup |
| A5.5 | 27 | experiment (Hunter–Lias PA/GB) | relative PA/GB of three azines | within ±4 kJ/mol (−9.53 vs −8.5; −1.50 vs −1.4); absolute offset +10–11 |
| A5.6 | 27–31 | PBE0-D3(BJ)/aug-cc-pVDZ | Δδ, A, N | parent ≤ 0.13; A ≤ 0.17; N ≤ 0.92 kJ/mol |
| A5.7 | 31 | replica optimisations | u_num | 0.001–0.003 kJ/mol |
| A5.8 | 31 | Hessians and thermochemistry (250–400 K, qRRHO) | ΔΔG | T01 −22.00, T02 −12.32 (sign and magnitude kept) |

## A6. Acquisition / selection counterfactuals (replay on exhaustive data, zero QM)

| ID | Stage | Arms | Outcome |
|---|---|---|---|
| A6.1 | 30 P2 replay | A0 EXH, A1 RAND, A2 CHEM, A3 GEOM, A4 ISR, A5 CHEM+geometry | Chemistry-only fastest to the first target (median 1.42 core-h vs ISR 8.81); 0/19 E1, so no E1 comparison possible |
| A6.2 | 31 R1 replay | EXH, ISR, GEOM, CHEM (post hoc prior), RAND | Uncertified flags; descriptive |
| A6.3 | **this audit (M1)** | same arms, certified outcomes, measured Tier-3 costs, plus the conventional sensitivity ranking | see `MATCHED_METHOD_ANALYSIS.md` §3 |

## A7. What has never been computed (gaps relevant to the methodological question)

- A QM comparison of **ISR-selected vs heuristic actuator coordinates** in the same parent. Stage 31 used the triazine coordinate fixed since Stage 25. In the pyrimidine, only the ISR coordinate was laddered.
- A metric-free (gradient-direction) inverse step evaluated by QM. Only the harmonic-model comparison exists (this audit, M4).
- A **prospective design in which ISR and the angle heuristic disagree**.
- The T02 alternative-conformer decomposition (Part C).
- Any wavefunction-level (correlated) or solvent check.
