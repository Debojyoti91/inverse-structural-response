# Stage 30 — Gate G0 report: actuator-reach test (8 probes, neutral geometries only)

2026-10-21.
- Rules: `G0_CRITERIA.md`, hash-frozen with all P0 outputs and the G0 code at 14:16:15 (`freeze/FREEZE_SHA256.json`, 146 files) before any QM.
- QM ran 14:16:24–14:51:19 (13 units, 2 lanes × 4 threads, AC power, `caffeinate`, which exited with the driver).
- Results: `run/G0_RESULTS.json`; per-unit records `run/units/<uid>/result.json` and `opt.xyz`; ledger `run/ledger.jsonl`. No-QM tests: 31/31 (`run/NOQM_TESTS.json`).
- Every number is B3LYP-D3(BJ)/def2-SVP geometry (L_geo); conformer choice and gaps use B3LYP-D3(BJ)/aug-cc-pVDZ (L_E).
- **Only neutral molecules were computed.** No protonation energy was calculated.

## Verdict (exact predeclared rule)

| Clause | Result |
|---|---|
| Pipeline regression (parent from a new RDKit start) | **PASS.** θ 118.41644° vs Stage 27 118.41496° (Δ +0.0015°, tolerance 0.02°); E_Lgeo Δ = 3.9 × 10⁻⁸ Eh (tolerance 10⁻⁵) |
| **G0-a reach** (≥ 1 valid probe with ρ_par ≥ 0.5, θ ≥ 119.69567°) | **PASS.** L03 3-SiMe₃ (ρ 0.559) and L12 cyclobuta-fused (ρ 0.797) |
| **G0-b mechanism** (frozen sign correct for ≥ 4 of 6) | **PASS: 6 of 6** |
| Realizability of the reaching probes (frozen classes) | both **(iv)**: no record of the compound found |
| **G0 verdict** | **PASS_PHYSICS_ONLY_REACH** |

## 1. Results per probe

Relaxed neutral; ρ = Δθ/2.56143.

| Probe | Modification | θ N1–N2–C3 (°) | Δθ vs parent | ρ_par | Matched reference | Δθ vs reference | ρ_ref | Frozen sign → observed | Realizability |
|---|---|---|---|---|---|---|---|---|---|
| L12 | C5–C6 cyclobuta-fusion | **120.455** | **+2.040** | **0.797** | M | +2.399 | 0.937 | + → + ✓ | (iv) |
| L03 | 3-SiMe₃ | **119.846** | **+1.431** | **0.559** | parent | +1.431 | 0.559 | + → + ✓ | (iv) |
| L02 | 3-tert-butyl | 119.649 | +1.234 | 0.482 | parent | +1.234 | 0.482 | + → + ✓ | (iii) |
| L04 | 3-phenyl | 119.524 | +1.109 | 0.433 | parent | +1.109 | 0.433 | + → + ✓ | (iii) |
| L14 | benzo-fusion (1,2,4-benzotriazine) | 118.881 | +0.467 | 0.182 | M | +0.825 | 0.322 | none (+ observed) | (i) |
| L09 | 3-NH₂ | 118.352 | −0.063 | −0.025 | parent | −0.063 | −0.025 | none (≈ 0) | (iii) |
| L13 | C5–C6 cyclohepta-fusion | 117.987 | −0.428 | −0.167 | M | −0.070 | −0.027 | ≤ 0 → − ✓ | (iii) |
| L05 | 3-F | 117.546 | −0.869 | −0.339 | parent | −0.869 | −0.339 | − → − ✓ | (iii) |

Development references, not re-run: P5 Δθ_par +0.621 (ρ 0.243); M −0.358; T6 −0.356.

**Notes on the table:**
- **3-tert-butyl misses the reach threshold by 0.046°** (ρ 0.482 < 0.5). It is not counted as reaching, and nothing is rounded.
- **The most precedented probe gives the least reach.** 1,2,4-Benzotriazine, the only class (i) probe, reaches ρ_par 0.18.

## 2. Mechanism: the C3 ipso-angle lever holds in the triazine

Parent ring angles (L_geo): C6N1N2 118.54, **N1N2C3 118.42**, **N2C3N4 126.54** (ipso at C3), C3N4C5 114.87, N4C5C6 120.34, C5C6N1 121.30.

| Probe | Δ ipso N2–C3–N4 | Δ actuator N1–N2–C3 | Ratio |
|---|---|---|---|
| tBu | −2.28 | +1.23 | −0.54 |
| SiMe₃ | −2.41 | +1.43 | −0.59 |
| Ph | −2.35 | +1.11 | −0.47 |
| F | +1.50 | −0.87 | −0.58 |
| NH₂ | −0.98 | −0.06 | — (deformation goes to C6N1N2, +1.04) |

- σ-Donor and σ-acceptor groups at C3 deform the actuator in the direction the classical ipso-angle rule predicts. About half the ipso change is transmitted to the N2 angle.
- The σ-donor C3 lever (+1.1 to +1.4°) gives about twice P5's opening (+0.62° vs parent). It acts on the atom adjacent to N2.
- Annulation: the cyclobuta ring compresses C6–N1–N2 to 113.7° and C3–N4–C5 to 109.85° and opens the actuator strongly. Cyclohepta behaves like 5,6-dimethyl (Δθ vs M −0.07°).

## 3. Deformation potential relative to the functional threshold (**PREDICTION, not a measured protonation effect**)

- A_pred = s_B·Δθ_par with s_B = −5.3034 kJ/mol/deg (Stage 27), plus the frozen class prior on the remainder (μ ± σ).
- The threshold is τ = −6.66 kJ/mol. The required Δθ at the prior mean is 1.26° (C3, aromatic annulation) or 1.39° (saturated annulation).

| Probe | A_pred (kJ/mol) | N_pred = A_pred + μ (± σ) | P(N ≤ τ) under the prior |
|---|---|---|---|
| L12 | −10.82 | −10.12 (−12.12 … −8.12) | 0.96 |
| L03 | −7.59 | −7.59 (−13.6 … −1.6) | 0.56 |
| L02 | −6.55 | −6.55 (−12.6 … −0.6) | 0.49 |
| L04 | −5.88 | −5.88 (−11.9 … +0.1) | 0.45 |
| L14 | −2.47 | −2.47 (−8.5 … +3.5) | 0.24 |
| L09 | +0.33 | +0.33 | 0.12 |
| L13 | +2.27 | +2.97 | 0.00 |
| L05 | +4.61 | +4.61 | 0.03 |

**Caveats on these predictions:**
- They assume H_A (transfer of s_B), validated so far only on P5 within 2 %.
- The remainder priors are wide for C3 groups (σ 6 kJ/mol), and the saturated-annulation prior (+0.7 ± 2.0) comes from three dialkyl or larger-ring species. A strained cyclobuta ring may carry a different remainder.
- None of this is evidence of functional control.

## 4. Convergence, validity, conformers and failures

- **All 13 units DONE, 0 failed, 0 NOT_RUN_BUDGET.** L_geo converged in 8–19 steps, with no retries.
- **All 8 probes are VALID:**
  - L_geo internal and RKS→UKS stable;
  - L_E converged, with gaps 3.79–4.52 eV;
  - the bond graph equals the RDKit graph;
  - triazine ring planarity ≤ 0.0006 Å.
- **Tautomers (L09):** the amino form is lower than the N2-H imino form by 65.4 kJ/mol and than the N4-H imino form by 112.0 kJ/mol (threshold 10). The tautomer assignment holds.
- **Conformers:**
  - L04: the planar and +40°-twisted starts both converged to the planar minimum (N2–C3–C1′–C2′ 180.0°); θ 119.524/119.525°, identical L_E energy.
  - L13: both ring starts converged to the same conformer (θ 117.987°, identical energy). Only one cyclohepta conformer was found, so the sampling is limited.
  - No probe is CONFORMER_SENSITIVE. The L_geo and L_E orderings agree.
- **Limitation:** no Hessians (Tier 3), so every geometry is a gradient-converged stationary point, **not a verified minimum**. This matters most for L12, the strained cyclobuta system, and for the planar-phenyl assignment of L04.
- **Mechanism verdict:** no negative or opposite-sign result occurred among the predicted probes. L05 and L13 behaved as predicted in the closing direction, and L09 and L14 (no prediction) are reported as observed.

## 5. Cost

| | Value |
|---|---|
| **Allocated** | **4.434 core-h** (CPU 4.158) of the 6.0 ceiling |
| Pre-run central projection | 4.86, so measured was 0.91× |
| Regression | 0.046 |
| L05, L09 (+ 2 tautomers), L12, L14 | 0.066, 0.111 + 0.099 + 0.094, 0.149, 0.290 |
| L02, L03 | 0.685, 0.578 |
| L04 (2 starts) | 0.539 + 0.613 |
| L13 (2 starts) | 0.593 + 0.572 |
| Wall time | 35 min |

## 6. Integrity

- Read-only `stage30/tools/integrity_readonly.py verify`: **PASS**. All 288,114 baseline files outside `stage30/` (Stages 0–29 and top level) are unchanged.
- No earlier-stage verifier was executed.
- Existing Python environments are unmodified; RDKit lives only in `/Users/ddas/opt/stage30_rdkit`.

## 7. Does G0 justify proceeding to the core chemical-library screen?

**Yes, with a qualification that should shape the next decision.**

- **What G0 establishes.** Chemically meaningful modifications sustain the intended actuator opening after unconstrained relaxation, in the predicted directions (6/6). Two mechanisms do it:
  - C3 σ-donor substitution (+1.1 to +1.4°), an ipso-angle effect transmitted at about half strength;
  - small-ring annulation (cyclobuta +2.0°).

  Both reach or exceed half the ISR prescription. The original Stage-26/28 limitation, P5 retaining only 0.62° relative to the parent, is therefore not a limit of the chemical space.
- **What G0 does not establish.**
  - Any functional (protonation) effect, or the size of the opposing remainder, which defeated P5.
  - Reach by a documented molecule. Both probes with ρ ≥ 0.5 are class (iv). The best precedented-registry probe, 3-tBu (iii), sits just below the threshold at ρ 0.482. 3-Ph (iii) gives 0.433.
- **Consequence for E1.** Under the frozen E1 definition (ρ_par ≥ 0.5), the only single-lever core candidates that can qualify are L03, L12 and, possibly, the not-yet-computed L15/L16. The realizable route to ρ ≥ 0.5 is most plausibly the C3 + annulation combination: for example 3-tBu-P5 (L21; P5 ring system class (ii)), if the levers add (≈ +1.23 + 0.62 = +1.85°, ρ ≈ 0.72). In the frozen plan that is the conditional P4 extension, reached only after G2.
- **Recommendation for your decision.** Proceeding to P2 as frozen (19 core candidates, N1H⁺/N2H⁺ only, about 17 core-h central, ceiling 25) is justified by the G0 PASS. It is the step that measures the opposing remainder for every lever class, including the ordinary-substitution controls.
  - If the objective is a *realizable* geometry-mediated success, you may wish to add the combination pair L21/L23 (3-tBu-P5 and its 5,6-dimethyl matched reference) to P2 by a pre-registered amendment, rather than waiting for G2. That would add about 11.8 core-h central for Tier 1 + 2 (L21 6.45, L23 5.34, from `COST_PROJECTION.json`).
  - I have not started either.
