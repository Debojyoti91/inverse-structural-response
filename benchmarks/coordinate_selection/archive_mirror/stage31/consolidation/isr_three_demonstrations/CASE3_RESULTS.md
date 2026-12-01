# Case 3 — Nonlinear response and validity limits (methylaminyl CH₃NH•, Δω = ±0.05 eV)

Written 2026-10-26.
- **Zero QM.** Scripts: `analysis/a3_case3.py` and `analysis/a3_pole_rule_stage17.py`. Results: `results/case3.json`, `results/pole_rule_stage17.json`. Table: `CASE3_NUMERICAL_DATA.csv`. Figure: `figures/Figure3_methylaminyl_breakdown.{pdf,png}`. Detection analysis: `POLE_RULE_VALIDATION.md`.
- **Level of theory.** Neutral doublet UKS B3LYP-D3(BJ)/aug-cc-pVDZ. ω_pub = μ²/2η from the energy-ordered α HOMO/LUMO. 12 vibrational modes.
- **Masses.** Integer nominal masses (archived normal modes satisfy NᵀMN = I to 1.3×10⁻¹⁵).

## 1. First- and second-order predictions, reconstructed

| | −0.05 eV | +0.05 eV | Status |
|---|---|---|---|
| κ_ω = Σb_i²/K_i | 2.6904×10⁻⁴ Eh | same | VERIFIED |
| ISR-1 multiplier λ_lin = Δ/κ | −6.830 | +6.830 | VERIFIED |
| ISR-1 model Δω = b·q₁ | −0.050000 | +0.050000 | VERIFIED |
| ISR-1 geometry vs QM fingerprint geometry | 1.1×10⁻¹⁶ Å | 1.1×10⁻¹⁶ Å | VERIFIED |
| ISR-2 root λ (production rule) | −3.8395 | +2.1878 | VERIFIED |
| ISR-2 KKT residual ‖(K − λW)q − λb‖ | 4.2×10⁻¹⁸ | 3.7×10⁻¹⁸ | VERIFIED |
| ISR-2 model Δω = b·q + ½qᵀWq | −0.050000 (first order −0.02884, second order −0.02116) | +0.050000 (first order +0.01680, second order +0.03320) | VERIFIED |
| ISR-2 geometry vs QM fingerprint geometry | 0.0 Å | 0.0 Å | VERIFIED |

## 2. Independent QM errors (VERIFIED)

The closures were recomputed from the stored final-SCF α frontier energies in the evaluation fingerprints, not from SCF iteration logs. ω(R0) = 1.0799972 eV.

| | −0.05 eV | +0.05 eV |
|---|---|---|
| **ISR-1 closure** | **+0.355 meV** (PASS) | **+1.838 meV** (PASS, 0.16 meV inside the 2 meV band) |
| **ISR-2 closure** | **+11.411 meV** (FAIL) | **+44.231 meV** (FAIL) |
| ISR-1 QM / harmonic energy | 1.014 | 0.989 |
| ISR-2 QM / harmonic energy | 1.542 | 5.291 |
| ISR-2 harmonic energy | 0.005020 Eh (3.15 kcal mol⁻¹) | 0.003345 Eh (2.10 kcal mol⁻¹) |
| ISR-2 QM energy | 0.007740 Eh (4.86 kcal mol⁻¹) | 0.017696 Eh (11.10 kcal mol⁻¹) |

The reported 0.35 / 1.84 meV and 11.4 / 44.2 meV are VERIFIED.

## 3. Root enumeration (independently recomputed)

The quadratic surrogate's stationary condition was solved in spectral form:
- q(λ) = λ Σ_i v_i c_i / (1 − λΛ_i), with W v = Λ K v, vᵀKv = 1 and c = Vᵀb;
- F(λ) = b·q + ½qᵀWq − Δ.

Every interval between consecutive poles 1/Λ_i, and both outer intervals, was bracketed on a dense grid (40,001 points per interval) and refined by Brent's method. Each root was classified by the inertia of K − λW on the tangent space of the constraint.

| | −0.05 eV | +0.05 eV |
|---|---|---|
| Real roots, recomputed / Stage 12 | **6 / 6** | **6 / 6** |
| Largest λ mismatch vs Stage 12 | 6×10⁻¹³ | 2×10⁻¹² |
| Local minima of the surrogate | 2 (λ = −3.8395, −4.0014) | 2 (λ = +2.1878, +2.2185) |
| Saddles | λ = −6.582 (index 1), −176.8 (3), −444.5 (4), −559.2 (4) | λ = +5.724 (index 1), −281.1 (3), −346.0 (4), −632.4 (4) |
| Selected root = lowest harmonic energy | **yes** | **yes** |

- The selected ISR-2 root and its "pole partner" straddle the same antisymmetric pole with opposite torsion sign. Both are local minima of the surrogate (VERIFIED).
- Stage-12 global surrogate search: 329 SLSQP starts per sign, 328 and 293 converged, all to enumerated roots, none lower (SOURCE-REPORTED; the SLSQP runs were not repeated).

## 4. Response poles and mode symmetry (VERIFIED)

| Quantity | Value |
|---|---|
| Nearest poles 1/Λ | **+2.2031** (Λ = +0.4539) and **−3.9193** (Λ = −0.2551); with W(0.006): +2.2039, −3.9210 |
| Composition, K-metric weights | +2.203 pole: 257 cm⁻¹ torsion 0.657, 942 cm⁻¹ mode 0.253. −3.919 pole: 942 cm⁻¹ mode 0.534, torsion 0.341 |
| κ share of these tuning modes | 0.020 % (+2.203) and 0.063 % (−3.919) |
| Mirror parity of these tuning modes | −1.000 and −0.9999 (approximate Cs plane through C, N, H(N) and the in-plane methyl H; mirror-image match 0.014 Å) |
| Normal-mode parities | antisymmetric: modes 1 (257, C–N torsion), 2 (942), 7 (1453), 10 (2999); all others symmetric |
| Torsion mode 1 | 0.067 % of κ; W₁₁/K₁ = 0.211, against ≤ 0.045 for every other mode (4.7×); mean H–C–N–H rotation −35.8° per unit Q |
| Next symmetric poles | +15.90, −42.58 (far outside λ_lin) |

## 5. What excludes the alternative explanations

| Alternative | Evidence against it | Status |
|---|---|---|
| **Electronic-state event** (orbital reordering, SCF-root switch, spin change) | Stage-11 recheck of the actual ISR-2 paths: NO_EVENT for both signs; minimum HOMO/HOMO−1 gap 0.554 / 0.556 eV; minimum adjacent occupied-subspace overlap 0.99925 / 0.99931; no frontier identity switch; ⟨S²⟩ range ≤ 8×10⁻⁴; frontier_switch False at both endpoints | VERIFIED (records) |
| **W-tensor numerical error** | W at 0.003 and 0.006 Å differs by 1.7×10⁻³ (Frobenius relative); nearest poles move < 0.05 %. The QM endpoint predicted with W(0.006) fails by the same amount: +11.40 / +44.26 meV | VERIFIED (poles) / record (W006 closure) |
| **Incorrect root selection** | All 6 real roots per sign enumerated independently; the selected root is the lowest-energy surrogate stationary point. Its pole partner also fails QM closure (+11.26 / +44.53 meV, Stage 12) | VERIFIED (roots) / SOURCE-REPORTED (partner closures, SLSQP) |
| **Ill-defined reference state** | R0 fingerprint reproduces ω(R0) and the R0 geometry exactly; R0 has no imaginary frequency | VERIFIED |

## 6. How the methyl torsion produces the breakdown

1. **Almost no first-order coupling, large second-order coupling.** The C–N torsion barely changes ω linearly: it holds 0.07 % of κ, because ω is nearly even in the antisymmetric coordinates. But its curvature-to-stiffness ratio W₁₁/K₁ is the largest in the molecule. The torsion and the 942 cm⁻¹ mode therefore form the two antisymmetric tuning modes with the poles nearest λ = 0 (+2.20, −3.92).
2. **The linear solution lies beyond both poles.** The first-order multiplier needed for ±0.05 eV is ±6.83, beyond both antisymmetric poles and inside the symmetric ones (+15.9, −42.6). On the second-order branch the target is reached only right next to a pole: margins 0.0204 and 0.0070, condition numbers 3.9×10³ and 1.5×10⁴. There the surrogate's torsion amplitude diverges (Figure 3c).
3. **The surrogate's endpoints are far outside its range.** They are 2.15× and 2.60× larger than the linear displacement, with 21 % and 53 % of their harmonic energy in the torsion and a 30–40° mean methyl rotation. A rotation of that size, extrapolated along straight-line normal coordinates, also stretches C–H bonds: the +0.05 eV endpoint violates the 0.30 Å covalent bond-change rule (0.302 Å; `geometry_valid` False).
4. **Consequence.** QM gives 1.5× and 5.3× the harmonic energy, and closures of 11 and 44 meV. The quadratic model is exact at second order near R0, but its prediction is extrapolated to an amplitude where fourth-order terms dominate. Stage 12's path fit shows a quartic term of +0.018 eV (SOURCE-REPORTED).

## 7. The competing conformational response (VERIFIED)

The nonlinear constrained-QM benchmark is a full 12-dimensional minimisation of E subject to ω − ω₀ = target, in Z-matrix internals, from 4 starts, all of which converged to a consistent basin. The −0.05 eV endpoint was identified among the 75 stored path fingerprints by matching energy and ω, then re-measured.

| | −0.05 eV | +0.05 eV |
|---|---|---|
| Benchmark QM energy | 0.0027046 Eh (1.697 kcal mol⁻¹) | 0.0055725 Eh (3.497 kcal mol⁻¹) |
| Closure | +7.5×10⁻⁸ eV | −3.9×10⁻⁷ eV (record); +4.1×10⁻⁸ eV for the R0-start endpoint, same basin, 8.7×10⁻⁸ Eh apart |
| Methyl torsion, mean H–C–N–H rotation | **60.36°** (individual 67.6°, 59.3°, 54.2°) | 0.47° |
| RMS displacement / local-geometry check | 0.263 Å / outside the local envelope (conformational change) | 0.042 Å / valid |
| Energy relative to the ISR-1 QM energy | **0.425** (the reported "43 %" is 42.5 % rounded) | 0.898 |
| ISR-1 energy excess over the benchmark | +135 % | +11 % |
| Energy relative to the ISR-2 QM energy | 0.349 | 0.315 |

The reported ≈ 60° conformational response and the 43 % (precisely 42.5 %) relative energy are VERIFIED. The sign of the 60° rotation is not physically meaningful: a methyl rotation of +60° and −60° are mirror-equivalent conformers.

## 8. Four things that must not be conflated

| Statement | Supported? | Evidence |
|---|---|---|
| **A particular second-order Taylor prediction failed** | **Yes.** ISR-2 at ±0.05 eV for this radical fails QM closure by 11 / 44 meV, as the exact global minimum of its own surrogate | §2–§6 |
| **The general ISR framework failed** | **No.** First-order ISR closes both targets (0.35 / 1.84 meV). Second-order ISR succeeded in 14/14 Stage-13 prospective paths and 5 Stage-17 paths. The failure is specific to a surrogate solution near a response pole. The project's validated hierarchy routes such cases to nonlinear constrained QM, which certified 10/10 Stage-17 fallbacks (SOURCE-REPORTED) | Stage 13, 17 records |
| **A lower-energy conformational branch emerges** | **Yes, at −0.05 eV only.** The true constrained minimum is a 60° methyl rotation at 42.5 % of the ISR-1 energy, outside the local envelope. At +0.05 eV the minimum is local and symmetric, and ISR-1 is 11 % above it. The surrogate predicts a torsional global minimum for both signs, so it cannot tell the two cases apart | §7 |
| **Prospective failure diagnostics are reliable** | **Partially.** The frozen Stage-13 rule flags all 4 Stage-17 pole-attributed failures and 6 of 9 failures overall. It misses 2 non-local or curvature failures just inside its thresholds and 1 electronic-event failure (covered by the event layer). n is small | `POLE_RULE_VALIDATION.md` |

Further point: ISR-1 closes the target but is **not** the minimum-energy solution (+135 % at −0.05 eV). The harmonic deformation energy of an ISR structure is an upper bound on the lowest constrained energy, consistent with the frozen Stage-16 interpretation.

## 9. Limitations

- One radical carries the full diagnosis. Stage 17 supplies four further pole-type failures with nonlinear references.
- The benchmark is a local, multi-start constrained optimisation (4 starts), not a global conformational search.
- The mirror plane of R0 is approximate (match 0.014 Å), so parities of mixed modes are ±0.99 rather than ±1.
- The +0.05 eV ISR-1 pass is marginal (0.16 meV inside the band).
- Stage-12 SLSQP global-search counts, the path polynomial fit and the pole-partner QM closures are SOURCE-REPORTED.
