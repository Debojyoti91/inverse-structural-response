# Methods and Supplementary Information: additions required to reproduce the three demonstrations

The current Methods describe the framework abstractly. They also state that "detailed basis sets, SCF settings, thresholds and reproducibility hashes require direct transcription from the frozen calculation records". This document supplies that transcription for every result in the revised Results.
- **Part A** is manuscript-ready Methods text.
- **Part B** is the Supplementary Information plan.
- **Part C** lists items the author must still supply.

All settings below are taken from frozen criteria files or code. Sources are named in the comments.

---

## Part A. Methods (manuscript-ready)

### Electronic-structure levels

All calculations used PySCF 2.14.0 (Python 3.11.17), with dispersion from the PySCF D3(BJ) interface, and geomeTRIC 1.1.1 for (constrained) optimisations.
- **Closed-shell inverse-response calculations (Figs. 2, 3).** RKS B3LYP-D3(BJ)/aug-cc-pVDZ for neutral species and UKS for vertical cations. Integration grid level 5, SCF convergence 10⁻¹⁰ E_h (energy) and 10⁻⁷ (gradient), at most 200 cycles. <!-- stage23/STAGE23_CRITERIA.md §3 -->
- **Radical calculations (Fig. 4).** Neutral doublets, UKS B3LYP-D3(BJ)/aug-cc-pVDZ. <!-- stage15/ISR_CDFT_THEORY_FREEZE.md; stage11 report -->
- **Heterocycle application (Fig. 5).**
  - Geometries, Hessians and thermochemistry at B3LYP-D3(BJ)/def2-SVP (L_geo).
  - Electronic energies at B3LYP-D3(BJ)/aug-cc-pVDZ (L_E) and PBE0-D3(BJ)/aug-cc-pVDZ (L_M) on L_geo geometries. <!-- stage31/RELEASE3_REPORT.md "Levels" -->

### Observables

- **Electrophilicity (radicals).** ω = μ²/2η with μ = (ε_H + ε_L)/2 and η = ε_L − ε_H. Here ε_H and ε_L are the energy-ordered α HOMO and LUMO of the converged UKS solution. Tracked orbitals serve only as labels for event detection. <!-- frozen convention, stage15 -->
- **Condensed Fukui function for electrophilic attack.** f⁻_k = q_k(N−1) − q_k(N).
  - The q are Hirshfeld charges from Multiwfn 2026.7.15: standard Hirshfeld with the built-in free-atom densities, 75 × 434 integration grid.
  - Charges were read from the eight-decimal "Hirshfeld charge of atom" output, not from the four-decimal CDFT summary.
  - The vertical cation used the neutral geometry. The reactive atom k was fixed as the heavy atom with the largest f⁻ at R₀ before any displaced calculation. <!-- STAGE23_CRITERIA §3; stage18/18C/OPTION1_REPORT.md -->
- **Vertical ionization potential.** IP = E_UKS(N−1) − E_RKS(N) at the same geometry.

### Derivatives

- **Reference minima.** Verified minima (no imaginary frequency; rigid-body frequencies ≤ 4.4 cm⁻¹ for 1,2,4-triazine).
- **Hessian and property gradients.** Central differences of analytic energy gradients and of property values at ±0.003 Å per Cartesian coordinate. A ±0.006 Å scale served as a convergence check for the radical Hessians, gradients and property Hessians. The Hessian was symmetrised and projected onto the vibrational subspace.
- **Normal modes.** Integer nominal masses (the PySCF default), with columns of N satisfying NᵀMN = 1. Mode-space quantities are kᵢ, gᵢ = eᵢᵀg and (K_P)ᵢⱼ.
- **Property Hessian K_P (radicals).** Built in the full vibrational space by the two-scale central stencil, including every mixed pair. The 0.003 Å tensor is predictive; the 0.006 Å tensor is diagnostic. <!-- stage11 STAGE11_PROSPECTIVE_VALIDATION §Full local response -->

### Inverse solutions

- **First order.** Eqs. (4)–(10) were solved in mode space. Cartesian displacements were x = R₀ + N·q.
- **Second order.** The production root of Eq. (12) is the real stationary point on the principal branch with the lowest harmonic energy.
- **Root enumeration.** For the root analysis, all real roots of F(λ) = gᵀq(λ) + ½q(λ)ᵀK_Pq(λ) − ΔP were found from Eq. (13):
  - each interval between consecutive poles 1/Λᵢ, and both outer intervals, was bracketed on 40,001 points;
  - roots were refined by Brent's method;
  - each was classified by the inertia of H − λK_P on the tangent space of the constraint. <!-- isr_three_demonstrations/analysis/a3_case3.py -->
- **Single-coordinate retention.** Eq. (14), with u_c = Nᵀ∂c/∂x evaluated by central differences (10⁻⁶ bohr).

### Independent closure and certification

**Closure.** For each predicted structure:
- the neutral and vertical-cation SCF were run at s = 0.5 and s = 1.0 along the displacement, with continuation guesses;
- a fresh-guess SCF at s = 1.0 tested the root;
- continuity was checked: HOMO and LUMO identity overlap ≥ 0.90 with assignment margin ≥ 0.10; occupied-subspace overlap ≥ 0.95; same cation hole (overlap ≥ 0.90); cation ⟨S²⟩ ≤ 0.80;
- neutral internal and external stability and cation internal stability were analysed;
- a structural-locality gate was applied.

**Bands.** Closure was certified within 8 % of the target change (f⁻: 0.0008 e) or, for radicals, 2 meV. The energy ratio [E(q*) − E(R₀)] / ΔE_min had to lie in [0.5, 2]. The criteria were hash-frozen before the calculations they judge. <!-- STAGE23_CRITERIA §3–5; freeze/FREEZE_SHA256.json 2026-10-20 13:23:46 -->

### Clamped-coordinate (actuator) calculations

- **Clamp.** A single valence angle was fixed with a geomeTRIC `$set angle` constraint, at the value given by Eq. (14) or at its value in the full solution. All other coordinates were optimised on the QM surface, starting from R₀.
- **Certification.** The constrained optimum was certified with the closure protocol above.
- **Constraint force.** The projection of the QM gradient onto the Wilson-B row of the clamped coordinate.
- **Release.** Release tests re-optimised without the constraint from the clamped optimum.
- **Two energy ratios** are reported:
  - QM over the pre-QM harmonic prediction ΔE_min/r;
  - QM over ½qᵀHq of the realised structure, where q is the Eckart mode projection of the QM-optimised geometry. <!-- stage25/s25_qm.py demo() -->

### Nonlinear constrained QM (radicals)

- **Formulation.** Full-dimensional minimisation of the QM energy subject to ω − ω₀ = ΔP, by SLSQP in Hessian-scaled Z-matrix internal coordinates covering all 12 internal degrees of freedom. A fresh SCF was run at every point.
- **Starts.** Four per target: R₀, the first-order solution, the second-order solution, and the surrogate's pole-partner root.
- **Convergence and confirmation.** Convergence 10⁻⁵ eV on the constraint. The lowest solution was confirmed by an independent fingerprinted single point. <!-- stage12 STAGE12_METHYLAMINYL_POLE_DIAGNOSIS §5 -->

### Pole/locality diagnostic

- **The rule.** A second-order root (λ, q₂) is labelled unsafe if minᵢ|1 − λΛᵢ| < 0.10, cond(H − λK_P) > 1000, or ‖q₂‖/‖q₁‖ > 1.50. The rule was frozen on 2026-10-09.
- **The validation.** It was applied without modification to the 16 second-order paths of a later radical cohort. Before application, the rule, the inputs and the outcome definitions were written to a read-only record (SHA-256 aebc5f5d…003a).
- **Outcome classes.** Pass: |closure| ≤ 2 meV with valid geometry, converged SCF and no path event. Partial: 2–10 meV. Fail: otherwise.
- **Metrics.** Recomputed from the archived H, g and K_P agree with the stored values to 3 × 10⁻¹².

### Mode characters

- **PED.** Potential-energy distributions follow Pulay and Fogarasi, using 21 natural internal coordinates of the planar six-membered ring: 6 ring stretches, 3 ring deformations, 3 C–H stretches, 3 C–H in-plane bends, 3 C–H wags and 3 ring torsions.
- **Construction.** A = ∂S/∂q was obtained by central differences, F = A⁻ᵀ diag(k) A⁻¹, and PED_jk = F_jj A_jk² / Σ_j F_jj A_jk².
- **Accuracy.** The diagonal of F captures 0.87–1.75 of each mode's force constant, so assignments are approximate.
- **Parity.** Mirror parity is the mass-weighted overlap of each mode with its reflection through the best-fit molecular plane.

### Heterocycle decomposition and certification

- **Actuator and slope.** ∠N1–N2–C3 was chosen as the actuator with the largest retention (Eq. 14) on the parent 1,2,4-triazine; Δc* = 2.561° for Δf⁻ = 0.010 e. The selectivity slope s_B = −5.3034 kJ mol⁻¹ deg⁻¹ is the central difference of the clamped-cation selectivity at ±Δc*, and τ = −6.66 kJ mol⁻¹.
- **Candidate geometry predictions.** Predicted Δc for new compounds were sums of development-set increments. A_pred = s_B·Δc (Eq. 15). Predictions were frozen on 2026-10-22 at 10:34:11; the first QM began at 11:46:07.
- **Counterfactual A.** From cations with the actuator clamped at the parent value in the same composition. N = A + C + R (Eq. 16) is exact.
- **Certification clauses (V1–V7, frozen).**
  - V1: ρ = Δc/Δc* ≥ 0.5.
  - V2: |A − A_pred| ≤ max(1, 0.25|A_pred|), with A resolved.
  - V3: N meets τ and is resolved.
  - V4: γ = A/N ≥ 0.5, with the same sign.
  - V5: PBE0 agreement within max(1, 0.25|value|) for N and A.
  - V6: ΔΔG(298) has the same sign as N with magnitude ≥ ½|N|; the sign holds over 250–400 K and under quasi-RRHO.
  - V7: verified minima (no imaginary mode above 30i cm⁻¹), replica reproducibility ≤ 0.05 kJ mol⁻¹, and lowest declared conformers.
- **Thresholds.** These thresholds are operational conventions.

### Statistics

Proportions carry Wilson 95 % intervals where given. Cohort results are reported as counts. No population inference is drawn: cohorts were purposive or small seeded samples.

### Notation

The archived data files use K (mode curvatures, kᵢ), J or b (property gradient, g), κ (compliance, χ_P) and W (property Hessian, K_P).

### Reproducibility

- **No new QM.** All results in this paper were obtained by post-processing archived calculations; no new QM was run for this manuscript.
- **Regeneration.** `stage31/consolidation/isr_three_demonstrations/run_all.sh` regenerates every number and figure. Re-running it reproduces all tabular outputs byte for byte.
- **Inputs.** All 217 archived inputs are hash-verified in `MANIFEST_SHA256.json`.

---

## Part B. Supplementary Information plan

| SI section | Content | Source in archive |
|---|---|---|
| **S1 Theory** | derivation of Eqs. (3)–(14); the coupling penalty 1/(1 − cos²θ_H); proof that E_i/ΔE_min = gᵢ²/(kᵢχ_P); second-order stationarity and the spectral form; retention as K⁻¹-metric cos² | `stage15/ISR_CDFT_THEORY_FREEZE.md`; `stage25/s25_actuator.py` docstring |
| **S2 Numerical validation** | two-scale FD for H, g, K_P; κ by two routes (2 × 10⁻¹⁵); Multiwfn reproduction (RMS 0.0002 e); translation invariance; replicas | `SCIENTIFIC_AUDIT.md` §A5; Phase-2 `results/case1.json` conventions |
| **S3 Triazine closure (Case 1)** | full 21-mode q*; per-atom displacements; raw charges at R₀ and both endpoints; SCF energies; root, stability and continuity checks; freeze manifest (20/20) | `CASE1_RESULTS.md`; `CASE1_NUMERICAL_DATA.csv`; `results/case1.json` |
| **S4 Mode analysis (Case 2)** | 21-mode table (kᵢ, gᵢ, compliance, Qᵢ, energy share, parity, PED); internal-coordinate set; diag-F capture per mode; retention screen; actuator QM details; IP odd/even decomposition | `MODE_CHARACTER_ANALYSIS.md`; `results/mode_characters.csv`; `CASE2_NUMERICAL_DATA.csv` |
| **S5 Methylaminyl (Case 3)** | full spectrum Λᵢ with parity, κ shares and torsion weights; all real roots with inertia; event metrics; two-scale K_P; nonlinear benchmark per start; geometries | `CASE3_RESULTS.md`; `CASE3_NUMERICAL_DATA.csv`; `results/case3.json` |
| **S6 Diagnostic validation** | verbatim frozen rule; read-only predeclaration; per-path table; secondary readings; Stage-13 §6 labels | `POLE_RULE_PREDECLARATION.md`; `POLE_RULE_VALIDATION.md`; `results/pole_rule_stage17.json` |
| **S7 Broader closure cohorts** | Stage-11, -13 and -17 radical cohorts and the Stage-28 three-domain cohort, every challenge including SETUP_INVALID and failures; corrected Stage-23 denominator 14/4/6 | stage11/13/17 reports; `stage28/report/STAGE28_RESULTS.json`; `stage23/run/CHALLENGES.csv` |
| **S8 Conventional baselines** | CCO definition and the 9-target comparison (8/9 vs 7/9; cost; break-even); metric-free strain ratios (25 cases) | `stage25/BASELINE_COMPARISON.csv`; `MATCHED_METHOD_RESULTS.json` |
| **S9 Heterocycle application** | frozen libraries; predictions and timestamps; Tier-1/2/3 tables for all 13 candidates; V1–V7 per candidate; thermochemistry; conformer analyses (T02, Q06-SENS); T06 indeterminacy; replay | `stage31/RELEASE1-3_REPORT.md`, `RELEASE2/3_RESULTS.json`, `Q06_SENS_REPORT.md` |
| **S10 Unexecuted decisive experiment** | the prepared actuator-selection test (D1): ISR-ranked vs heuristic coordinates on two parents; 6.8 core-h central, 17.3 upper bound; protocol frozen, not run | `stage31/consolidation/d1/` |
| **S11 Errata and provenance** | Stage-23 headline erratum; Phase-1 erratum; cohort provenance (487 / 417 / 414 / 418); A4 population exclusion | `stage25/BENCHMARK_LEDGER.csv`; `ERRATUM_PHASE1.md`; `stage16/COHORT_PROVENANCE.md`; `stage31/EXCLUSIONS.json` |
| **S12 Reproducibility** | environment, scripts, manifest of 217 input hashes, figure source data | `REPRODUCIBILITY.md`; `MANIFEST_SHA256.json`; `source_data/` |

## Part C. Items the author must still supply

1. **Repository and DOI.** A public repository and permanent DOI for the archive and scripts, for the Data and Code availability statements.
2. **Bibliography.** Bibliographic verification of every reference (`NOVELTY_AND_PRIOR_ART.md` §5). Standard method references are not yet in the bibliography: B3LYP, D3(BJ), aug-cc-pVDZ, def2-SVP, PBE0, PySCF, geomeTRIC, Multiwfn, Hirshfeld, the Fukui function, electrophilicity and PED.
3. **Cohort ruling.** A ruling on the descriptor-cohort denominator (418 vs the reproducible 417/414) if any population number is retained (`SUBMISSION_READINESS.md`).
4. **Statements.** Author details, acknowledgements, contributions and competing interests.
