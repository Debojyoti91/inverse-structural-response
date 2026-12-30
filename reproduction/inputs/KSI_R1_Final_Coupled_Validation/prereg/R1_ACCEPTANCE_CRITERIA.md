# R1 acceptance criteria (fixed 2026-12-26, before any R1 result)

"Retained" means taken unchanged from an earlier frozen protocol. "New" criteria are justified here, before results.

## 1. Stationarity and electronic state (gate for everything after J2)

| item | criterion | origin |
|---|---|---|
| J1 stage-1 convergence | max \|g_i\| ≤ 5e-5, RMS ≤ 1.5e-5 Eh/bohr, ≤ 250 iterations | new: hand-off to the Newton polish only |
| x_R1 stationarity | max \|g_i\| ≤ 1e-5, RMS ≤ 3e-6 Eh/bohr | new: at H eigenvalues ≥ ~1e-3 Eh/bohr², this bounds the residual displacement to ≲ 0.01 bohr; bias is diagnosed in §4 |
| frozen atoms | displacement exactly 0 | by construction; verified |
| every SCF | returned orbital gradient ≤ 1e-8, aufbau | retained (L3) |
| state check at x_R1 | minao-guess CPU L3 SCF energy within 1e-7 Eh of the polished-hybrid energy | retained (G0 state rule) |
| CPU vs hybrid at x_R1 | \|ΔE\| ≤ 1e-7 Eh | new: same state, same functional |

**Reported, not gated:**
- energy lowering from x_R;
- the last |ΔE|;
- pocket RMSD and maximum displacement;
- H-bond changes, using heavy-atom donor–acceptor distance ≤ 3.5 Å and D–H···A angle ≥ 120°.

**Basin-change flag:** any pocket H-bond formed or broken, or any heavy atom moving more than 0.5 Å. A flagged basin change is reported as such. It does not stop the campaign: x_R1 is still a coupled-surface minimum of this model.

## 2. Mechanical stability and Hessian quality

| item | criterion | origin |
|---|---|---|
| eigenvalues | all 168 eigenvalues of H_sym > 0, and λ_min ≥ 10 × ‖(H − Hᵀ)/2‖₂ | new: positive definiteness beyond the numerical asymmetry |
| asymmetry | ‖H − Hᵀ‖_F/‖H‖_F ≤ 1e-3 | new: G3 E4 measured 1.3e-6 off-diagonal asymmetry relative to the diagonal scale |
| HVP linearity | consecutive h (0.0025 / 0.005 / 0.01) agree to ≤ 1e-4 relative | new: more than 100× the G3 measured level |
| dense vs direct HVP | ≤ 1e-3 relative (u and w) | new |
| HVP symmetry | \|u·Hw − w·Hu\| / √(uHu·wHw) ≤ 1e-4 | new: G3 E4 measured 1e-7 |

**If stability fails:** the verdict is MECHANICAL_STABILITY_NOT_ESTABLISHED. No χ is reported as a susceptibility; the eigen-spectrum is reported. Nothing is regularised.

## 3. Field gradient at x_R1

**Internal gates (G1, retained):**
- value vs SCF ≤ 1e-8;
- adjoint gate;
- direct CPKS ≤ 1e-5 (site 53);
- rigid invariance ≤ 1e-3‖g‖.

**FD validation, per direction (Stage C criteria, retained):**
- **resolved:** |D(0.5) − D(1)|/|D(0.5)| ≤ 2 %; otherwise the (0.25, 0.5) pair must satisfy the same test. Richardson extrapolation is applied from the resolved pair;
- **informative:** |D| ≥ 20 δD, with δD = √2·δF/(2h) and δF = 1.6126e-4 MV/cm (retained Stage E noise);
- **sign:** the same as the analytic value;
- **error:** |analytic − D_FD| ≤ 5 % |D_FD|.

**Verdict:** R1_GRADIENT_VALIDATED only if all six directions pass. Otherwise R1_GRADIENT_NOT_VALIDATED, with each failure preserved.
- If P5 (non-ligand, probe fixed) or P6 is uninformative, it is reported as uninformative rather than as a failure, provided it is not a sign or error failure. The verdict then reads "validated on the informative directions" and lists them.
- Rationale: this exact distinction was needed for H2_CAP. The rule is stated now, before results.

## 4. χ convergence and stationarity bias

| item | criterion |
|---|---|
| Rayleigh χ along d (J5c, h = 0.005) | \|1/(dᵀHd)/χ − 1\| ≤ 1e-3 (the authorised 0.1 %) |
| step consistency | consecutive h ≤ 1e-3 |
| identities | \|g·d − 1\| ≤ 1e-10; \|χ·dᵀHd − 1\| ≤ 1e-10 |
| tolerance sensitivity | PCG χ converged to ≤ 1e-3 by tol 1e-6; H vs Hᵀ χ spread ≤ 1e-3 (reported) |
| stationarity bias | \|g_E·q*(0.5)\| ≤ 2 % of ΔE_harm(0.5) |

**If the bias gate fails:** energy cells are judged on the even part only, which cancels the linear term exactly. Odd parts are reported against the residual-gradient prediction.

## 5. Six validation points (ΔF = ±0.5, ±1, ±2; no rescaling)

**Field cells (retained; Stage E windows, |ΔF| ≤ 2):**
- R = [F(V) − F(x_R1)]/ΔF_target must satisfy 0.95 ≤ R ≤ 1.05.
- Each sign is judged separately.

**Energy cells (new):**
- e(|ΔF|) = [E(+) + E(−)]/2 − E(x_R1);
- ratio ρ_E = e/(ΔF²/2χ), which must satisfy 0.90 ≤ ρ_E ≤ 1.10.
- **Justification:** E ∝ ΔF², so the retained ±5 % field window maps to ≈ ±10 % in energy. The even part removes the linear residual-gradient term and all odd anharmonicity.

**Per point, reported:**
- target and actual ΔF; absolute and relative field error;
- harmonic E at the target ΔF and at the achieved ΔF;
- actual E and the ratio E/E_harm;
- ± asymmetry (odd part);
- cubic estimate;
- uncertainty: SCF ≤ 1e-10 Eh; field δF;
- per-cell verdict.

**Supported linear-response range:** the largest |ΔF| ∈ {0.5, 1, 2} for which every field cell (both signs) and every energy cell with |ΔF′| ≤ |ΔF| passes.

| verdict | condition |
|---|---|
| SUPPORTED_TO_2 | all cells to ±2 pass |
| BOUNDED_TO_1 | cells to ±1 pass |
| BOUNDED_TO_0.5 | cells to ±0.5 pass |
| UNSUPPORTED | otherwise |

These are fixed-geometry harmonic tests, not optimised structures.

## 6. Overall R1 claim categories

| category | condition |
|---|---|
| R1_SUPPORTED | §1–§4 pass, gradient validated, and linear-response range ≥ 1 |
| R1_QUALIFIED | χ computed and stable, but one secondary item fails (named) |
| R1_NOT_ESTABLISHED | stationarity, stability or gradient validation fails |

Comparison with G2 (descriptive, ±25 % band): CONSISTENT or CHANGED. Neither result changes any frozen G2 verdict.
