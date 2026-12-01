# Stage 30 — Mathematical formulation of the inverse composition problem

Notation follows Stages 27–28. Energies are in kJ/mol; angles in degrees. Levels:
- L_geo = B3LYP-D3(BJ)/def2-SVP geometries;
- L_E = B3LYP-D3(BJ)/aug-cc-pVDZ single points;
- L_M = PBE0-D3(BJ)/aug-cc-pVDZ.

## 1. Species and functional quantities (kept distinct)

For a candidate graph X (1,2,4-triazine core with fixed atom map, `CANDIDATE_SPACE.md §1`) and ring site i ∈ {N1, N2, N4}, XH⁺_i is the cation protonated at i.

| Symbol | Definition | Level | Comparable with experiment? |
|---|---|---|---|
| δ_rel(X; i−j) | E(XH⁺_i) − E(XH⁺_j), all species fully relaxed; < 0 means i more basic | L_E // L_geo, electronic | no |
| δ_s(X; θ; i−j) | the same, with ∠N1–N2–C3 constrained to θ in both cations (electronic only) | L_E // L_geo | no |
| δH₂₉₈, δG₂₉₈ | relaxed thermochemical site differences (RRHO; qRRHO sensitivity) = −ΔPA₂₉₈, −ΔGB₂₉₈ | L_E + L_geo Hessians | ΔPA/ΔGB, only like-for-like |
| PA₂₉₈, GB₂₉₈ | absolute proton affinity / gas basicity per site (reported only; offset ≈ +10–11 kJ/mol vs NIST in Stage 27) | same | absolute values only with the offset stated |
| Selectivity | site of electrophilic attack (alkylation) in solution: kinetic, other electrophile | not computed | parent alkylates at N1 (Šlachtová 2023). **Never inferred from δ.** |
| Ratio | K(N2H⁺)/K(N1H⁺) = exp(−δG₂₉₈/RT); a 10× change is 5.71 kJ/mol | from δG₂₉₈ | gas-phase equilibrium only |

## 2. Targets (two objectives, never merged)

- **T_N2 (original direction; the Stage-30 objective).**
  - Reference value Δδ⁺(N2−N1) = −13.31 kJ/mol: constrained parent at θ₀ + 2.561°, Stage 27, electronic.
  - Success threshold τ = 0.5 × (−13.31) = **−6.66 kJ/mol**. This is the Stage-28 continuity threshold.
- **T_N1 (site switch; separate, not optimised in Stage 30).**
  - Make N1 the preferred protonation site of the relaxed molecule: δ_rel(X; N2−N1) > 0, i.e. N_par ≥ +11.07 kJ/mol electronic relative to the parent.
  - It points opposite to T_N2. It would require closing the angle (Stage-27 θ₋ reversed the constrained order).
  - If any candidate crosses it, that is reported descriptively and never counted as T_N2 progress.

## 3. ISR design specification (frozen from Stages 25–28)

| Quantity | Value | Source |
|---|---|---|
| Actuator | q = ∠N1–N2–C3 of the relaxed neutral | Stage 25 actuator screen (r = 0.796) |
| θ₀ (parent, L_geo) | 118.415° | Stage 27 |
| Prescribed change | Δθ* = +2.561° | Stage 25 |
| Response coefficient | s_B = −5.3034 kJ/mol/deg (PBE0 −5.34) | Stage 27 |
| Actuator stiffness (neutral) | k_act = 2 × 1.59 / 2.561² = 0.485 kJ/mol/deg² | Stage-27 clamp penalty = Stage-25 harmonic |
| Cation-angle mechanism | θ*(N1H⁺) = 115.1°, θ*(N2H⁺) = 124.8°; k(N1H⁺) = 0.64, k(N2H⁺) = 0.55 kJ/mol/deg² | Stage 27 (post hoc) |

From the mechanism, s_B ≈ k₂(θ₀ − θ₂*) − k₁(θ₀ − θ₁*) = 0.55(−6.385) − 0.64(3.315) = −5.63. That is within 6 % of the measured −5.30.

**Design specification S.** Find X such that its relaxed neutral has Δθ(X) = θ(X) − θ₀ large, at small strain (½k_act Δθ² as a lower bound on what the scaffold must store), and with a small or cooperative remainder (§5).

## 4. From composition to geometry

- The map X ↦ θ(X) is evaluated by QM (Tier 1). Retention is **ρ_par(X) = Δθ(X)/2.561**, and against a matched reference **ρ_ref(X) = (θ(X) − θ(Ref))/2.561**.
- **Physical levers (classical; their transfer to the triazine is what G0 tests):**
  - **Ipso-angle (Bent's rule / Domenicano substituent deformation).** A σ-donor at C3 narrows the ipso angle N2–C3–N4. Because the ring's angle sum is fixed, the ortho angle at N2 (the actuator) opens; a σ-acceptor does the opposite.
  - **Annulation at C5–C6.** Small-ring fusion compresses the exocyclic angles and redistributes the ring angles (Stage 26: +0.93° at N2 for the 5-ring); ring size modulates this.
- **Optional interpretive linear response (not used for selection in the pilot).**
  - Treating the modification as a generalised force f_X on the parent ring gives Δθ ≈ (∇θ)ᵀ H⁻¹ f_X, a compliance picture (Brandhorst & Grunenberg 2008).
  - It would need one gradient per candidate and its own validation, so it is deferred.

## 5. Exact decomposition of the net effect (same-composition counterfactuals)

Let tz be the parent. With clamps at θ₀ in both the neutral and the cations:

- **Geometric term:** A_par(X) = δ_s(X; θ_X) − δ_s(CF_X; θ₀). Here CF_X is X's own composition with only ∠N1–N2–C3 clamped at θ₀, everything else relaxed.
- **Fixed-angle chemistry:** C_par(X) = δ_s(CF_X; θ₀) − δ_s(tz; θ₀).
- **Cation relaxation:** R_par(X) = [δ_rel(X) − δ_s(X; θ_X)] − [δ_rel(tz) − δ_s(tz; θ₀)].

Then **N_par(X) = δ_rel(X) − δ_rel(tz) = A_par + C_par + R_par exactly.** Stage-27 parent values (N2−N1): δ_rel(tz) = −11.07 and δ_s(tz; θ₀) = −3.44, so the parent's own relaxation bracket is −7.63.

- **Matched-reference variant (Stage-28 continuity):** the same formulas with tz → Ref (e.g. M) and θ₀ → θ(Ref). For P5 vs M: A = −5.30, N = −2.97, rest = +2.33.
- **Prediction:** A_pred(X) = s_B·Δθ(X). This is hypothesis H_A ("the geometric response coefficient transfers across compositions"). Validated once: P5 vs M, −5.30 vs −5.20.
- **Remainder and cancellation:** rest(X) = C + R = N − A. Cancellation fraction κ(X) = −rest/A (P5: 0.44). Geometric share γ(X) = A/N (P5: 1.78, i.e. A exceeds the net effect because rest opposes it).

**Development values relative to the parent** (approximate: A_par uses A_pred because no θ₀-clamp exists for them):

| X | Δθ_par (°) | A_pred,par | N_par (measured) | rest_par ≈ N − A_pred |
|---|---|---|---|---|
| M | −0.358 | +1.90 | +1.40 | −0.50 |
| P5 | +0.621 | −3.29 | −1.57 | +1.72 |
| T6 | −0.356 | +1.89 | +2.81 | +0.92 |

## 6. Design condition

N_par = s_B Δθ + rest ≤ τ  ⇔  **Δθ ≥ (6.66 + rest)/5.30**:

| rest (kJ/mol) | Required Δθ (°) | Required ρ_par |
|---|---|---|
| −2 (cooperative chemistry) | 0.88 | 0.34 |
| 0 | 1.26 | 0.49 |
| +1.7 (P5-like) | 1.58 | 0.62 |
| +2.33 (P5 vs M) | 1.70 | 0.66 |

**Geometry-mediated success (E1)** additionally requires γ = A/N ≥ 0.5 with A and N both negative. Since N = A + rest, dividing by the negative N gives **rest ≥ A**, i.e. rest ≥ −|A|: cooperative chemistry may help, but not by more than the geometry. So the design must either raise Δθ beyond P5's 0.62° (vs parent) by a factor of about 2–3, or find a lever whose remainder is ≤ 0.

## 7. Uncertainty representation for the opposing term

- **Prior** rest(X) ~ N(μ_k, σ_k²) by modification class k (frozen before any Stage-30 QM):

| Class | μ_k (kJ/mol) | σ_k | Basis |
|---|---|---|---|
| C5–C6 saturated annulation / dialkyl | +0.7 | 2.0 | development rest_par −0.50 … +1.72 (n = 3) |
| C5–C6 aromatic or heteroatom annulation | 0 | 6.0 | none; wide |
| C3 substituent | 0 | 6.0 | none; ordinary substituent effects on azine site basicities can reach ~10 kJ/mol |
| C5/C6 electronic control | 0 | 8.0 | none; EWG adjacent to N1 is expected to be large and negative (N2-favouring) |

- **Update** (ISR arm only, during replay): a Bayesian linear model with class offsets plus an optional σ-constant slope (Hansch–Leo–Taft σ_m/σ_p for C3 groups), conjugate normal-inverse-gamma, refitted after each Tier-2 result.
- Its only role is ordering candidates. It never enters a success classification, which always uses QM.
- **Tier-1 information:** θ(X) gives A_pred with a model error taken as σ_A = max(1.0, 0.25|A_pred|), the Stage-28 AGREE band.

## 8. Acquisition formulation

Predictive N(X) ~ N(A_pred + μ_rest, σ_A² + σ_rest²). Success probability for E1:

> p₁(X) = P(N ≤ τ) × 1[ρ_par ≥ 0.5] × P(A/N ≥ 0.5 | N ≤ τ), the last factor evaluated under the same Gaussian.

- **ISR-informed:** Tier 1 for all candidates; then Tier 2 in order of p₁(X)/c₂(X), with c₂ the projected Tier-2 cost; update after each.
- **Chemistry-only:** predictive N from class and σ-constant features only (no θ, no s_B); order by P(N ≤ τ)/(c₁ + c₂). The chemistry-only arm pays Tier 1 for every candidate it evaluates, because Tier 2 needs the relaxed neutral.
- The other arms are defined in `BENCHMARK_AND_BASELINES.md §1`.

## 9. What would falsify the approach

- **H_A fails:** A_par measured by clamps deviates from A_pred beyond the AGREE band in ≥ 2 of the certified candidates. Then ISR does not provide a transferable geometric coefficient.
- **The space cannot reach the actuator:** no Tier-1 candidate has ρ_par ≥ 0.5 (Gate G0 / P2).
- **Cancellation is systematic:** every candidate with ρ_par ≥ 0.5 has rest ≥ |A| − 6.66, so no geometry-mediated success is possible. Report the measured relation between rest and Δθ by class.
