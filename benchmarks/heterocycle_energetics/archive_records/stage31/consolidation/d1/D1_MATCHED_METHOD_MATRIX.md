# D1 — matched-method comparison matrix

All methods below use the **same inputs**:
- the parent R0 and its energy Hessian K (ISR level);
- the property gradient J of f⁻ at the target nitrogen;
- the Wilson-B rows of the coordinates;
- the existing top-coordinate cation ladder (protonation models only).

Same target (Δf⁻ = ±0.010 e), same reference structures, same QM levels for validation. The cost accounting is identical, because every prediction below is zero-QM and all share the 50 validation units.

## 1. Information access

| Method | K | J | B rows | Top-coordinate cation ladder | Candidate / D1 outcome data |
|---|---|---|---|---|---|
| ISR actuator map (Stage 25) | yes | yes | yes | — | no |
| Conventional Hessian-weighted Taylor / relaxed-coordinate compliance | yes | yes | yes | — | no |
| Ring-angle heuristic ("open the angle at the target N") | no | no | angle only | — | no |
| H_DESC protonation model | via the actuator map | yes | yes | yes (calibration) | no (uses the attained Δf⁻ of D1 descriptor units, which are measured, not fitted) |
| H_LPA protonation model | yes | yes | yes, plus the two site angles | yes (calibration) | no |

## 2. Algebraic identity: ISR actuator prediction vs conventional compliance prediction

For one clamped coordinate c with mode-space gradient g, the harmonic relaxed structure is the minimiser of ½QᵀKQ subject to gᵀQ = Δc:

  Q(Δc) = K⁻¹g Δc/(gᵀK⁻¹g),  E(Δc) = ½Δc²/(gᵀK⁻¹g),  ΔP(Δc) = (JᵀK⁻¹g/(gᵀK⁻¹g)) Δc.

- **Conventional compliance theory:**
  - (gᵀK⁻¹g)⁻¹ is the relaxed (compliance) force constant of c;
  - JᵀK⁻¹g/(gᵀK⁻¹g) is the relaxed property response to c;
  - inverting ΔP = Δ gives Δc* = Δ(gᵀK⁻¹g)/(JᵀK⁻¹g).
- **ISR actuator analysis** (`s25_actuator.analyse`): it writes exactly these expressions; the retention is r = (JᵀK⁻¹g)²/(κ gᵀK⁻¹g), κ = JᵀK⁻¹J, and E = ΔE_ISR-1/r.
- **Numerical confirmation (test T5):** an independent Cartesian route (Hessian pseudo-inverse with the six rigid-body eigenvalues dropped; Cartesian B rows and property gradient) reproduces Δc*, E and r. Agreement is 1×10⁻⁶ to 1×10⁻⁴ relative for all eight coordinates, the residual being FD rigid-body contamination of the stored Hessian.

**Consequence.** ISR and conventional response give identical predictions for target attainment, required displacement and harmonic strain. **No claim of superiority or of a novel mathematical prediction is permitted.**

The only ISR-specific act is ranking coordinates by r, which a conventional analyst could also compute. Whether that ranking carries functional value is an empirical question, and D1 tests it (E2).

## 3. Prediction matrix (numbers in `D1_PREDICTION_LEDGER.md`)

| Quantity | ISR | Conventional compliance | Ring-angle heuristic | H_DESC | H_LPA |
|---|---|---|---|---|---|
| Which coordinate to use | max r (triazine ∠N1–N2–C3; pyrimidine d(N1···C4)) | none prescribed; can compute r for any coordinate (same ranking if asked) | angle at the target N (triazine ∠N1–N2–C3; pyrimidine ∠C2–N3–C4) | — | — |
| Δc*_k for the matched target | Δ·gK⁻¹g/(gK⁻¹J) | **identical** | none (no magnitude) | — | — |
| Target attainment at Δc*_k | +0.010 e | **identical** | none | — | — |
| Structural displacement (RMS, largest atom) | from Q_k | **identical** | none | — | — |
| Harmonic strain E_k | ΔE_ISR-1/r_k | **identical** | none | — | — |
| Δδ⁺_k (protonation response) | none (ISR does not model basicity) | none | sign only (opening the target-N angle favours target protonation) | Δδ⁺_top × a_k/a_top | Δδ⁺_top × Λ_k/Λ_top |
| Functional efficiency ranking η | top first, if H_DESC holds | — | — | top first in both parents | top first in both parents |

## 4. What each possible D1 outcome would mean

| Outcome | ISR-specific? | Standard response theory? | New physics? |
|---|---|---|---|
| H_MAP supported | no | **yes** (application) | no |
| H_MAP not supported | — | harmonic compliance fails for these clamps (anharmonic or state effects): a limitation of both | no |
| H_SEL supported | no (predicted by both mechanisms under standard theory) | yes | no |
| H_SEL fail | falsifies retention-based selection | — | yes: a coordinate dependence of the functional response that neither model captures |
| DESCRIPTOR_MEDIATION_FAVOURED | supports the premise behind ISR's descriptor proxy | — | **yes (physical):** at matched f⁻ change, the protonation response is coordinate-independent |
| LOCAL_ANGLE_FAVOURED | the descriptor proxy is not the mechanism; selection reduces to distortion chemistry | — | **yes (physical):** the protonation response follows the site-angle changes |
| COMBINED / BOTH | partial | — | yes, if determinate |
| NEITHER / INCONCLUSIVE | — | — | reported as such |
