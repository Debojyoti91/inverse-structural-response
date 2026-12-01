# Figure captions, sources and verification summaries

All figures are drawn only from archived numerical data via the CSV files in `source_data/`, with no illustrative or synthetic points. Curves are closed-form functions of archived quantities (κ, r, the generalised spectrum).

Files are in `figures/` as vector PDF (TrueType fonts embedded) and 600-dpi PNG. Plotting scripts are in `analysis/fig*_case*.py`. Palette: three validated categorical hues (blue, orange, aqua) plus neutral greys. Outcome categories are encoded by marker shape and text, never by colour alone.

---

## Figure 1 — Direct electronic-target prediction and independent QM closure (1,2,4-triazine)

`Figure1_triazine_ISR_closure.pdf / .png`

**(a)** Nuclear displacement predicted by the full 21-mode first-order ISR solution, Q = Δ·K⁻¹J/(JᵀK⁻¹J), for Δf⁻(N2) = +0.010 e.
- Arrows: in-plane Cartesian displacements of each atom, magnified ×60. Largest atomic displacement 0.0187 Å (N2); out-of-plane component 4×10⁻¹² Å.
- The ring angle at the reactive nitrogen N2 opens by +2.04° (linearised sum of the 21 modal contributions).
- Geometry: B3LYP-D3(BJ)/aug-cc-pVDZ minimum R0, Stage 23.

**(b)** Independent QM closure: QM-realised minus prescribed Δf⁻, in 10⁻³ e, against the frozen certification band ±0.8×10⁻³ e (8 % of target, shaded).
- Filled markers: +0.010 e. Open markers: −0.010 e.
- Stage-23 1,2,4-triazine (circles): +0.055 and +0.157×10⁻³ e (0.55 % and 1.57 % of target).
- Stage-28 prospective seeded replicates: 1,2,3-triazine (squares) and 1,2,5-thiadiazole (diamonds, reactive atom S). These are a separate study; the 1,2,4-triazine was excluded from the Stage-28 draw.
- QM: Hirshfeld charges (Multiwfn, raw 8 decimals) of the neutral and vertical cation at the predicted geometry; f⁻ = q(N−1) − q(N).

**(c)** Deformation energy above R0 (kcal mol⁻¹).
- Hatched: harmonic prediction Δ²/2κ = 0.302.
- Solid: QM single-point energy at the unrelaxed predicted geometry.
- Ratio QM/harmonic 0.9998 (+) and 0.9995 (−), defined as [E(endpoint) − E(R0)] / [Δ²/2κ].
- These are positive deformation energies, not reaction energies.

**Sources:** `source_data/fig1_geometry.csv`, `fig1_targets.csv`, `fig1_replicates.csv`.

**Verification summary.**
- Predicted Q equals the stored Q to 2.8×10⁻¹⁷.
- The QM endpoint geometry equals r0 + N·Q to 4.9×10⁻¹³ Å.
- Δf⁻ and energies recomputed from raw Multiwfn logs and raw SCF energies.
- Stage-23 freeze manifest: 20/20 files match.
- Stage-28 values read from `challenge.json` records.

---

## Figure 2 — Physical mechanism of the triazine inverse response

`Figure2_triazine_mechanism.pdf / .png`

**(a)** Share of the compliance κ = Σ J_i²/K_i carried by each of the 21 normal modes, against harmonic frequency.
- Colours follow the PED class: blue in-plane ring deformation, orange ring-bond stretching, aqua in-plane C–H bend, grey other.
- ×: the six out-of-plane (mirror-antisymmetric) modes, whose share is exactly zero by symmetry (|J_i| ≤ 1.8×10⁻¹¹ against ≥ 2.5×10⁻³ for in-plane modes).
- Six in-plane modes carry 90.0 %.

**(b)** Compliance share by internal-coordinate category, from the Pulay–Fogarasi potential-energy distribution on 21 natural internal coordinates: ring deformation 45.2 %, ring stretch 42.3 %, C–H in-plane bend 12.1 %, C–H stretch 0.4 %, out-of-plane 0.

**(c)** Contribution of each mode to the opening of ∠N1–N2–C3 at Δf⁻ = +0.010 e (degrees). Mode labels give frequencies in cm⁻¹. The sum over all 21 modes is +2.038°.

**(d)** Displacement fields (×60) for the same first-order change +0.010 e.
- Top: Hessian-weighted ISR-1, harmonic energy 0.302 kcal mol⁻¹.
- Bottom: minimum-Cartesian-norm step along the property gradient, without Hessian weighting, 0.428 kcal mol⁻¹ (1.417×). This step is harmonic model only and was never computed by QM.

**(e)** Energy price of an electronic change along different nuclear routes.
- Blue: the full-response parabola Δ²/2κ.
- Orange: the angle-clamped parabola Δ²/(2rκ), r = 0.796 (only ∠N1–N2–C3 held, everything else relaxed).
- Dashed grey: the unweighted step (model only).
- Filled circles: QM single points at the ISR-1 geometries.
- Filled squares: QM constrained optima with the angle clamped at ±2.561° (geomeTRIC constraint, all other coordinates optimised on the QM surface): 0.375 / 0.385 kcal mol⁻¹, 0.987 / 1.013 of the pre-QM prediction.
- Open square: QM constrained optimum with the angle clamped at its ISR-1 value (+2.04°). It realises 78.9 % of the target (harmonic retention 79.6 %).
- Open triangle: angle opened by 2.56° with nothing relaxed (harmonic model only, never computed by QM).

**(f)** Vertical-IP cross-talk at the two ISR-1 endpoints (meV).
- The odd part of the QM response, (IP₊ − IP₋)/2 = −12.06 meV, equals the first-order prediction J_IP·Q = −12.09 meV.
- The even part, −6.80 meV, is second-order IP curvature, which ISR-1 does not model.

**Sources:** `source_data/fig2_modes.csv`, `fig2_compliance_by_category.csv`, `fig2_displacement.csv`, `fig2_price_curves.csv`, `fig2_energy_ladder.csv`, `fig2_crosstalk.csv`.

**Verification summary.**
- κ, Q, the modal shares and energies, mode parities (±1 to 2×10⁻¹⁵), the Wilson-row angle projection, the retention r (0.7955813063 vs screen 0.7955813062), the actuator energy and the constraint force are all recomputed.
- The three Stage-25 QM clamp results are recomputed from raw outputs (parsed geometry, raw Multiwfn charges, raw SCF energies).
- The certification-ratio denominator is rebuilt (0.99456 / 1.00425 vs record 0.99457 / 1.00424).
- PED limitation: diagonal-F capture 0.87–1.75.

---

## Figure 3 — Methylaminyl nonlinear breakdown and the limits of failure detection

`Figure3_methylaminyl_breakdown.pdf / .png`

**(a)** Absolute QM closure error (meV, log scale) at Δω = −0.05 and +0.05 eV.
- First-order ISR: 0.35 and 1.84 meV.
- Second-order ISR: 11.4 and 44.2 meV.
- Dashed line: the 2 meV PASS band.
- QM: UKS B3LYP-D3(BJ)/aug-cc-pVDZ. ω from the stored final-SCF α frontier energies.

**(b)** Model Δω along the second-order solution branch q(λ) = λ(K − λW)⁻¹b (orange), against the Lagrange multiplier λ; first-order model b·q (dashed blue).
- Dotted lines: the two response poles nearest λ = 0 (+2.20, −3.92). Both belong to mirror-antisymmetric tuning modes (parity −1) carrying only 0.02 % and 0.06 % of κ.
- Horizontal lines: the targets ±0.05 eV.
- Filled circles: selected ISR-2 roots, at pole margins 0.0204 (−) and 0.0070 (+). Open circles: other real roots within the window.
- Squares: ISR-1 (λ_lin = ±6.83, beyond both antisymmetric poles).

**(c)** Amplitude of the 257 cm⁻¹ C–N torsion along the same branch, diverging at the poles.
- Selected ISR-2 roots marked.
- The torsion has 0.07 % of the first-order compliance but the largest curvature-to-stiffness ratio, W₁₁/K₁ = 0.21 (4.7× any other mode).

**(d)** Energy above R0 (kcal mol⁻¹), for each sign:
- ISR-1: harmonic and QM;
- ISR-2: harmonic and QM, the QM value 1.5× and 5.3× the harmonic;
- the nonlinear constrained-QM minimum (1.70 and 3.50).

**(e)** Absolute mean H–C–N–H methyl rotation of the ISR-1, ISR-2 and constrained-QM-minimum structures.
- At −0.05 eV the true constrained minimum is a 60.4° rotation, a conformational change outside the local envelope, at 42.5 % of the ISR-1 QM energy.
- At +0.05 eV it is local (0.5°).
- The ±60° sign is not meaningful (mirror-equivalent conformers).

**(f)** The frozen Stage-13 pole/locality rule applied unchanged to the 15 classifiable Stage-17 paths. Pole margin (log) against the condition number of K − λW (log).
- Dashed lines: the frozen thresholds (margin 0.10, condition 1000). The third criterion, ‖q₂‖/‖q₁‖ > 1.5, flags cyanomethyl −0.05 alone.
- Colour: guard label (orange UNSAFE, blue SAFE).
- Shape: Stage-13 outcome (open circle PASS, square PARTIAL, × FAIL).
- Stars: methylaminyl (Stage 11, calibration).
- Labelled cases:
  - FN1 1-hydroxyethyl +0.05 (PARTIAL; cond 848);
  - FN2 methyloxidanyl −0.05 (FAIL by electronic event);
  - FN3 cyano(methyl)aminyl −0.05 (PARTIAL; ratio 1.16);
  - FP1 methoxycarbonyl −0.05 (PASS; cond 1270).
- Counts: TP 6, FN 3, FP 1, TN 5.

**Sources:** `source_data/fig3_surrogate_branch.csv`, `fig3_poles.csv`, `fig3_roots.csv`, `fig3_endpoints.csv`, `fig3_geometries.csv`, `fig3_methylaminyl_guard.csv`, `fig3_pole_rule.csv`.

**Verification summary.**
- Closures recomputed from stored frontier energies.
- Roots independently enumerated: 6/6 per sign, λ to 2×10⁻¹², selected root lowest.
- Poles recomputed and stable to W(0.006) within 0.05 %; parities recomputed.
- Benchmark torsion re-measured from the stored fingerprint geometry (60.36°).
- Stage-17 metrics recomputed to 2.8×10⁻¹² before the predeclared rule was applied (`POLE_RULE_PREDECLARATION.md`, SHA-256 `aebc5f5d…003a`).
