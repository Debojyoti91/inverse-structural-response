# Stage 32 mechanism reconstruction — acrolein and vinylacetylene

**Phase IV status: analysis only, no QM.** Everything below is recomputed from archived arrays (`stage28/phaseB/setup/<mol>/system.npz`, `r0_ref.npz`) and the completed Phase-III records and raw-log energies (`stage32_isr_comparative_benchmark/phase3/runs/*`). Script: `scripts/reconstruct_stage32.py`. Tables: `ACROLEIN_RESPONSE_DATA.csv`, `VINYLACETYLENE_RESPONSE_DATA.csv`, and `data/{MODE_COMPOSITION, INTERNAL_COORDINATE_CHANGES, ORBITAL_CHARACTER, MODEL_ONLY_CANDIDATES}.csv`. Labels: **VERIFIED** (recomputed here), **SOURCE-REPORTED** (taken from a record without recomputation), **INFERRED** (interpretation of verified numbers), **SPECULATIVE**.

## 1. Inputs and their integrity (VERIFIED)

| Item | Acrolein | Vinylacetylene | Check |
|---|---|---|---|
| Reference geometry | frozen R0 = Stage-28 `r0` (max diff 0.0 Å) | same | Phase-III audit |
| Reference vertical IP | 9.958322651585 eV | 9.329047972358 eV | fresh reference reproduces to ≤9.3×10⁻¹² eV |
| Nuclear Hessian | FD neutral Hessian (48 displaced gradients); diag(NᵀHN) = K to 3×10⁻¹⁶, off-diagonal ≤2×10⁻¹⁶ | same | 18 modes, 170–3251 / 213–3496 cm⁻¹ |
| Mode metric | N mass-orthonormal with nominal masses (NᵀMN = I to 1.0×10⁻¹⁵ / 1.6×10⁻¹⁵) | same | |
| IP gradient | analytic ΔSCF (neutral and cation analytic gradients at R0); J = Nᵀg to 3×10⁻¹⁷ | same | **The stored FD IP gradient `gcart_ip_fd` is all zeros.** No FD cross-check of the IP gradient exists for these molecules (INCONCLUSIVE gradient error). The 4-point fit in §4 bounds the effective linear error instead |
| Frozen predictions | retention, gradient score, clamp change and harmonic energy reproduced to ≤9×10⁻¹⁶ relative | same | `data/RECONSTRUCTION_CHECKS.json` |
| Second-order property data | **none archived** (no W_IP; Stage-28 stencil stores neutral data only) | none | curvature recoverable only from the Stage-32 endpoint/half-point QM (§4) |

Coordinate definitions: each actuator is the scalar distance c = |R_i − R_j|. Its Wilson row puts ±e_ij on atoms i and j, and b = Nᵀ∇c. The clamp holds c at c₀ + Δc* while all 17 other internal directions relax (geomeTRIC `$set distance`). The first-order model gives Δc* = d·C_b/v_b, q_b = d·K⁻¹b/v_b, C_b = bᵀK⁻¹b, v_b = JᵀK⁻¹b, retention r_b = v_b²/(C_b·χ) with χ = JᵀK⁻¹J, and harmonic energy E_b = d²C_b/(2v_b²) = E_min/r_b with E_min = d²/(2χ).

## 2. Acrolein: the two frozen selections

| Quantity | C1···C3 (ISR/compliance) | C2–C3 (gradient) | Ratio C2–C3 / C1···C3 |
|---|---:|---:|---:|
| Retention r | 0.2104 | 0.1667 | 0.79 |
| Normalized gradient score s | 0.2945 | 0.3562 | 1.21 |
| Unrelaxed IP slope ∂IP/∂c (eV Å⁻¹) | 0.725 | 0.798 | 1.10 |
| Relaxed IP slope (eV Å⁻¹) | 0.435 | 0.663 | 1.53 |
| Relaxed (compliance) force constant 1/C_b (Eh bohr⁻²) | 0.101 | 0.296 | 2.94 |
| Clamp change for ±25 meV | ±0.0575 Å | ±0.0377 Å | 0.66 |
| Predicted harmonic energy (kcal/mol) | 0.373 | 0.471 | 1.26 |
| Predicted mass-weighted amplitude ‖q‖ (bohr amu½) | 0.442 | 0.215 | 0.49 |
| K-cosine to full-response optimum q* | 0.459 | 0.408 | — |
| QM ΔIP, −/+ target (meV) | −24.904 / +25.527 | −29.182 / +20.721 | — |
| Linear model Jᵀq at realized geometry, −/+ (meV) | −24.238 / +25.930 | −24.777 / +25.207 | — |
| Electronic residual ΔIP − Jᵀq, −/+ (meV) | −0.666 / −0.403 | −4.404 / −4.486 | ~8 |
| QM deformation, −/+ (kcal/mol) | 0.386 / 0.362 | 0.507 / 0.438 | 1.25 |
| Frozen outcome | SUCCESS / SUCCESS | TARGET_MISS / TARGET_MISS | — |

**Energy–response trade-off (VERIFIED).** The gradient actuator couples more strongly to IP per unit length (relaxed slope 1.53× larger) but is 2.9× stiffer. Per unit of IP response it therefore costs 26% more strain. The ISR actuator moves the molecule about twice as far (mass-weighted amplitude 0.44 vs 0.22) at lower energy, because its displacement is carried by soft modes. Neither is close to the unconstrained optimum q* (K-cosines 0.46 and 0.41; full-response energy 0.079 kcal/mol).

**Delivery fidelity (VERIFIED).** Both clamp relaxations reproduce the predicted displacement almost exactly. The K-cosine between realized and predicted q is 0.9968 (C1···C3) and 0.99994 (C2–C3), and the amplitude ratios are 1.0007–1.0055. The first-order response Jᵀq of the delivered geometry is within 0.9 meV (C1···C3) and 0.2 meV (C2–C3) of the target. **The gradient actuator was delivered more accurately than the ISR actuator and still failed.**

**Mode composition (VERIFIED; `data/MODE_COMPOSITION.csv`, Fig. P4-3).**
- C1···C3 puts 54% of its predicted strain in the 324 cm⁻¹ mode and 30% in the 571 cm⁻¹ mode. These are low-frequency in-plane skeletal modes, dominated by bending of the C–C–C chain (assignment from the internal-coordinate changes below).
- C2–C3 puts 35% in the 1173 cm⁻¹ mode and 29% in the 922 cm⁻¹ mode, which are stretch-dominated.

**Internal coordinates (VERIFIED; +25 meV realized endpoint).**
- C1···C3: ∠C1C2C3 +3.28°, r(C2–C3) +0.0148 Å, r(C1=C2) +0.0065 Å, ∠C3C2H8 −1.85°, ∠C1C2H8 −1.43°, ∠C2C3O4 −0.68°.
- C2–C3: r(C2–C3) +0.0377 Å (the clamp), small angle changes (≤0.6°) and secondary distances (C1···C3 +0.027 Å).

## 3. Vinylacetylene: the two frozen selections

| Quantity | C1=C2 (ISR) | C2–C3 (gradient) |
|---|---:|---:|
| Retention / gradient score | 0.4731 / 4.568 | 0.3249 / 5.736 |
| Relaxed force constant (Eh bohr⁻²) / relaxed IP slope (eV Å⁻¹) | 0.586 / −2.607 | 0.375 / +1.730 |
| Clamp change for +25 meV | −0.0096 Å | +0.0145 Å |
| Predicted / QM energy (kcal/mol) | 0.0603 / 0.0592–0.0615 | 0.0879 / 0.0856–0.0902 |
| Electronic residual −/+ (meV) | +0.012 / +0.010 | −0.210 / −0.213 |
| Dominant strain modes | 1666 cm⁻¹ (75%, C=C stretch) | 896 cm⁻¹ (55%), 1106, 2204 cm⁻¹ |
| Outcome | SUCCESS ×2 | SUCCESS ×2 |

In vinylacetylene the selectors trade stiffness the other way from acrolein: the ISR bond is **stiffer** but couples much more strongly. All four actuators involve tiny displacements (≤0.10 Å maximum atomic displacement, clamp changes 0.010–0.065 Å). The two frozen choices have electronic second-order terms of 0.01 and 0.21 meV, far below the 2 meV tolerance, so no selection could fail on this target.

## 4. Electronic-state evidence (VERIFIED from stored orbitals; no SCF)

| | Acrolein | Vinylacetylene |
|---|---|---|
| Ionized orbital (HOMO) | **in-plane σ (oxygen lone-pair dominated), π character < 10⁻²⁷**; cation spin density at R0 is 0.845 on O4, with +0.14 on C2 and H5 and −0.13 on C3 | **π** (π fraction 0.94); spin 0.40 on C1 and 0.41 on C4 |
| HOMO−1 | π (0.965), 0.97 eV below the HOMO | σ, 0.84 eV below |
| Planarity at all endpoints | retained (plane normal ‖z to 10⁻¹⁴) | retained |
| O4 spin population at ±25 meV endpoints | C1···C3 0.854/0.836; C2–C3 0.865/0.824; C3=O4 0.909/0.773; C1···O4 0.847/0.840 | — |
| State validity (all 8 units) | S² 0.758–0.759; hole = HOMO; occupied overlap ≥0.972, hole overlap ≥0.998 | S² 0.764–0.765; hole = HOMO; overlaps ≥0.987/0.9997 |

INFERRED: every acrolein endpoint stays planar, so the a′ (σ, n_O) hole cannot mix with the a″ (π) HOMO−1 under any of the tested in-plane distortions. Its 0.9–1.06 eV gap never closes. The second-order IP response is therefore **not** caused by n/π state crossing or root switching. It is a smooth property of the n_O-hole state along each in-plane coordinate. Mixing with deeper a′ σ levels is allowed by symmetry and was not analysed.

The hole redistribution along an actuator (O4 spin span: C3=O4 0.136 > C2–C3 0.042 > C1···C3 0.018 > C1···O4 0.007) only partly tracks the curvature ranking (C3=O4 > C1···O4 > C2–C3 > C1···C3; Spearman 0.4, n = 4). Hole delocalization is **not** a consistent orbital-level explanation, and no orbital mechanism is claimed.

## 5. Answer: why C1···C3 succeeded and C2–C3 failed

**Demonstrated (VERIFIED):**
1. Both actuators were delivered as predicted, and their linear IP responses were on target (odd part 25.2 and 24.95 meV).
2. The C2–C3 miss is a sign-symmetric second-order electronic term of −4.45 meV. Four independent estimators agree within 0.07 meV (`NONLINEAR_RESPONSE_ANALYSIS.md`).
3. The corresponding term for C1···C3 is −0.53 meV, inside the 2 meV tolerance.
4. The difference factorizes as |b| = |ρ|·E (curvature per unit harmonic strain × strain). The gradient actuator has 1.25× more strain and **6.8× larger |ρ|** (0.218 vs 0.032). Strain explains only about 11% of the log-ratio of the two second-order terms; direction-specific curvature explains about 89%.
5. There is no electronic-state change, root switch or n/π crossing.

**Inferred:** the success of C1···C3 is mainly a property of the IP-curvature landscape (W_IP) along the bending-dominated direction, not of the strain minimization that ISR performs. First-order ISR contains no W_IP and predicted a second-order term of ≈0. Calling the acrolein outcome a demonstration of ISR insight would misattribute it: on these data the outcome is **largely incidental with respect to the information ISR uses**.

**Not established:** why |ρ| is small along the C1–C2–C3 bending direction and large along the C2–C3 and C=O stretches. Plausible but untested: stretch coordinates of the carbonyl/σ framework modulate the n_O-hole energy non-linearly. No orbital-energy-derivative or IP-Hessian evidence exists to test this.
