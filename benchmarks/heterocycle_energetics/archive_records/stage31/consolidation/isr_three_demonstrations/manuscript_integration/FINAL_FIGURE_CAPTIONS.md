# Final figure captions

All quantitative panels are drawn from archived numerical records through the CSV files listed under each caption. No point is illustrative, except in Fig. 1, which is a schematic. Energies: E_h, kcal mol⁻¹ or kJ mol⁻¹ as stated.

**Level of theory.**
- Figs. 2 and 3: closed-shell RKS B3LYP-D3(BJ)/aug-cc-pVDZ, with vertical UKS cations for f⁻.
- Fig. 4: UKS B3LYP-D3(BJ)/aug-cc-pVDZ.
- Fig. 5: B3LYP-D3(BJ)/aug-cc-pVDZ single points on B3LYP-D3(BJ)/def2-SVP geometries, with PBE0-D3(BJ)/aug-cc-pVDZ cross-checks.

---

**Fig. 1 | Inverse structural response as a constrained electronic-to-nuclear map.**

**a**, Schematic of Eq. (3) in a two-coordinate displacement space (unitless).
- Ellipses: contours of the harmonic energy ½qᵀHq, with a soft and a stiff coordinate.
- Line: displacements satisfying the first-order target gᵀq = ΔP.
- Blue: the Hessian-weighted solution q* = H⁻¹gΔP/χ_P, the minimum-energy point on the constraint.
- Orange: the unweighted step along g, which meets the same target at higher strain.

**b**, Workflow.
- The reference minimum supplies H, g and, where needed, the property Hessian K_P.
- First-order ISR (Eqs. 4–10) gives the displacement, the minimum energy and the mode-resolved compliance.
- Second-order ISR (Eqs. 12, 13) introduces poles at λ = 1/Λᵢ.
- Pre-QM diagnostics (pole margin, conditioning, displacement inflation, locality and electronic-event screens) decide whether the local solution is sent to an independent QM evaluation or to nonlinear constrained QM.

**c**, The three claims that must be distinguished:
1. algebraic attainment, true by construction;
2. independent QM closure;
3. physical realizability, which requires nonlinear QM and conformer searches.

Schematic only; no data.

---

**Fig. 2 | A full 21-mode inverse prediction reaches independently computed electronic targets.**

1,2,4-Triazine, Hirshfeld condensed Fukui function f⁻ at N2 (R₀ value 0.19322 e). Targets ΔP = ±0.010 e, certification band ±8 % of target, frozen before the displaced-geometry calculations.

**a**, Predicted displacement q* for ΔP = +0.010 e (arrows ×60).
- All 21 vibrational modes are used.
- Largest atomic displacement 0.0187 Å (N2); out-of-plane component < 10⁻¹¹ Å.
- The ring angle at N2 opens by +2.04° (linear sum of modal contributions).

**b**, QM-realised minus prescribed Δf⁻ (10⁻³ e) at the predicted geometries. Shaded: the frozen band.
- Circles: 1,2,4-triazine, +0.055 and +0.157 (0.55 % and 1.57 % of target). Filled: +0.010 e; open: −0.010 e.
- Squares and diamonds: prospective replicates from a later seeded cohort that excluded the 1,2,4-triazine (1,2,3-triazine; 1,2,5-thiadiazole, reactive atom S).

**c**, Deformation energy above R₀.
- Hatched: harmonic prediction ΔE_min = ΔP²/2χ_P = 0.302 kcal mol⁻¹.
- Solid: QM single-point energy at the unrelaxed predicted geometry.
- Ratios QM/harmonic 0.99982 (+) and 0.99947 (−).

Charges were taken from raw Multiwfn output (eight decimals) and energies from converged SCF outputs. The QM geometries equal R₀ + q* to 5 × 10⁻¹³ Å.

Source data: `source_data/Fig2/` (`fig1_geometry.csv`, `fig1_targets.csv`, `fig1_replicates.csv`; byte-identical copies of the Phase-2 files).

---

**Fig. 3 | Symmetry and stiffness channel the triazine response into a counter-rotation of adjacent ring angles.**

Same solution as Fig. 2 (ΔP = +0.010 e).

**a**, Share of the compliance χ_P = Σ(eᵢᵀg)²/kᵢ carried by each normal mode, against harmonic frequency.
- Colours give the dominant potential-energy-distribution (PED) class: blue, in-plane ring deformation; orange, ring-bond stretching; aqua, in-plane C–H bend.
- ×, the six mirror-antisymmetric (out-of-plane) modes, whose couplings vanish by symmetry (≤ 2 × 10⁻¹¹ against ≥ 2.5 × 10⁻³ for in-plane modes).
- Six in-plane modes carry 90.0 %.

**b**, Compliance by internal-coordinate class (PED-weighted): ring deformation 45.2 %, ring stretch 42.3 %, in-plane C–H bend 12.1 %, C–H stretch 0.4 %, out-of-plane 0. PED assignments use the diagonal internal force constants (capture 0.87–1.75 of each mode's force constant) and are approximate.

**c**, Contribution of each mode to the opening of ∠N1–N2–C3 (degrees). The 21 contributions sum to +2.038°.

**d**, Displacement fields (×60) for the same first-order change.
- Top: Hessian-weighted ISR, 0.302 kcal mol⁻¹.
- Bottom: minimum-norm step along ∇f⁻, 0.428 kcal mol⁻¹ (1.417×); harmonic model, not evaluated by QM.

**e**, Energetic price of the same change along different nuclear routes.
- Blue curve: full response, ΔP²/2χ_P.
- Orange curve: only ∠N1–N2–C3 clamped, all other coordinates relaxed, ΔP²/(2rχ_P) with r = 0.796.
- Dashed: unweighted step (model only).
- Filled circles: QM single points at the ISR geometries.
- Filled squares: QM constrained optima with the angle clamped at ±2.561° (0.375 and 0.385 kcal mol⁻¹, against a predicted 0.380 kcal mol⁻¹, i.e. 0.987 and 1.013 of the prediction).
- Open square: QM constrained optimum with the angle clamped at its value in the full solution (+2.04°). It realises 78.9 % of the target at 0.238 kcal mol⁻¹, against r = 79.6 % and 0.2405 kcal mol⁻¹ predicted.
- Triangle: the angle opened by 2.56° with nothing relaxed (harmonic model only; never computed by QM).

**f**, Vertical-IP cross-talk at the two endpoints (meV). The odd part of the QM response, −12.06, equals the first-order prediction, −12.09. The even part, −6.80, is second-order curvature not modelled by first-order ISR.

The clamped calculations hold one internal coordinate fixed and optimise all others on the QM surface. They are distinct from an angle-only displacement.

Source data: `source_data/Fig3/` (`fig2_modes.csv`, `fig2_compliance_by_category.csv`, `fig2_displacement.csv`, `fig2_price_curves.csv`, `fig2_energy_ladder.csv`, `fig2_crosstalk.csv`).

---

**Fig. 4 | A torsional response pole and a conformational branch bound local inverse prediction.**

Methylaminyl radical CH₃NH•, global electrophilicity ω = μ²/2η (energy-ordered α frontier orbitals), targets ±0.05 eV, band 2 meV.

**a**, Absolute QM closure error (log scale).
- First order: 0.35 and 1.84 meV.
- Second order: 11.4 and 44.2 meV.
- Values recomputed from the stored final-SCF orbital energies.

**b**, Model Δω along the second-order solution branch q(λ) (Eq. 13; orange) and the first-order model (dashed blue), against the Lagrange multiplier λ.
- Dotted lines: the two poles nearest λ = 0 (+2.20, −3.92). Both belong to mirror-antisymmetric tuning modes (parity −1) carrying 0.02 % and 0.06 % of χ_P.
- Filled circles: selected second-order roots (pole margins 0.0204 and 0.0070). Open circles: other real roots in the window. All six real roots per sign were enumerated independently.
- Squares: first-order solutions (λ = ±6.83, beyond both poles).

**c**, Amplitude of the 257 cm⁻¹ C–N torsion along the same branch. The torsion carries 0.07 % of χ_P, but its curvature-to-stiffness ratio is 4.7 times that of any other mode.

**d**, Energies above R₀: first and second order (harmonic and QM), and the lowest-energy solution found by four-start constrained QM minimisation in all 12 internal coordinates. Second-order QM/harmonic ratios are 1.5 and 5.3.

**e**, Methyl-group rotation (mean H–C–N–H dihedral change) of each structure. At −0.05 eV the constrained-QM solution is a 60.4° rotation, a conformational change outside the local envelope, at 42.5 % of the first-order energy. At +0.05 eV it is local (0.5°). The sign of a ±60° rotation is immaterial.

**f**, The pole/locality rule frozen after the methylaminyl diagnosis, applied unchanged to 15 classifiable second-order paths from an independent radical cohort.
- Axes: pole margin against the condition number of H − λK_P. Dashed lines: frozen thresholds (margin 0.10, condition number 1000). The third criterion, displacement ratio > 1.5, alone flags one path (cyanomethyl −0.05 eV).
- Colour: label (orange, unsafe; blue, safe).
- Shape: outcome (open circle, pass; square, partial; ×, fail).
- Stars: methylaminyl.
- Counts: 6 true positives, 3 false negatives, 1 false positive, 5 true negatives (one further path had no quadratic root).
  - False negatives: FN1, 1-hydroxyethyl +0.05 (partial); FN2, methyloxidanyl −0.05 (electronic event); FN3, cyano(methyl)aminyl −0.05 (partial).
  - False positive: FP1, methoxycarbonyl −0.05.

Source data: `source_data/Fig4/` (`fig3_*.csv`); decision criteria locked in `POLE_RULE_PREDECLARATION.md` before application.

---

**Fig. 5 | Prospective heterocycles: transferable geometric energetics and chemical limits.**

ISR selected the clamped coordinate (∠N1–N2–C3) and its scale. The candidate geometries were predicted by empirical additivity, not by inverse solutions, and the geometric energy term is the parent-calibrated sensitivity A_pred = s_B·Δc (Eq. 15).

**a**, Predicted against counterfactual geometric term A, from same-composition clamped cations (kJ mol⁻¹). Shaded: frozen agreement band max(1, 0.25|A_pred|).
- Filled circles: prospective, determinate (T01, T02, T03; errors 3.2, 4.8, 2.7 %).
- Open squares: development molecules (P5, L21).
- Open circles: T06 (decomposition indeterminate) and Q06 (|A| < 1 kJ mol⁻¹, unresolved).

**b**, Exact decomposition N = A + C + R of the N2-over-N1 protonation selectivity (signed reaction-energy terms; black tick, N) at B3LYP and PBE0. Dashed line: frozen target τ = −6.66 kJ mol⁻¹. The geometric share γ = A/N and the frozen verdicts are shown. Hatched: T06, indeterminate.

**c**, Tier-2 outcomes for all 13 prospective candidates, net selectivity in units of the family target |τ| against the fraction ρ of the actuator setting reached.
- Circles: 1,2,4-triazines (τ = −6.66 kJ mol⁻¹). Squares: pyrimidines (τ = −3.22 kJ mol⁻¹; Q07 is a matched reference, not counted). Filled markers: E1 candidates.
- Shaded: target region (N/|τ| ≤ −1).
- Q06 (+13.5) is plotted at the axis limit; its value is dominated by a rotamer artefact confined to the chemistry term.

**d**, T02 net selectivity for every N2H⁺/N1H⁺ rotamer pairing and the electronic Boltzmann average. The N2H⁺ rotamers lie 0.58 kJ mol⁻¹ apart (electronic populations 56:44). The geometric share was determined for the kept pair (blue) only.

**e**, Free-energy selectivity ΔΔG(T) for the two certified molecules (250–400 K) and their electronic values (dotted).

Source data: `source_data/Fig5/` (`fig5_*.csv`), extracted read-only from the Stage-28, -30 and -31 records; input hashes in `fig5_inputs_sha256.json`.

---

**Extended Data Fig. 1 | Candidate-selection replay with certified outcomes (T01–T06; descriptive, n = 6).**

Cumulative certified E1 molecules against cumulative allocated core-hours, including the cost of family-level guidance, for four orderings: library order (EXH), chemistry-only prior (CHEM, a post hoc prior), angle heuristic (GEOM) and ISR guidance. Second certified E1 molecule: EXH 38.2, CHEM 48.1, ISR 52.6, GEOM 68.8 core-h; the scalar-sensitivity ordering (not shown) took 72.2. ISR-guided selection showed no efficiency advantage.

Source data: `source_data/ExtendedData1/fig5_selection_replay.csv`.
