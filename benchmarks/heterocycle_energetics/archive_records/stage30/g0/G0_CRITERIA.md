# Stage 30 — Gate G0 criteria (frozen before any Stage-30 QM)

Written 2026-10-21 under your release of P0 and G0 (≤ 6.0 allocated core-h).
- Hash-frozen together with the P0 outputs and the G0 code in `stage30/g0/freeze/FREEZE_SHA256.json`, before the first QM unit.
- Gate thresholds and probe identities are copied unchanged from `PILOT_PLAN_AND_COST.md §3` and `CANDIDATE_LIBRARY_L1.csv`.
- Points that those documents left open are marked **[OP]**: they are fixed here, before any data.

## 1. Probes (no substitution after any result)

| id | modification | SMILES (core map 1–6 = N1 N2 C3 N4 C5 C6) | starts | frozen sign of Δθ_par |
|---|---|---|---|---|
| L02 | 3-tert-butyl | `[n:1]1[n:2][c:3](C(C)(C)C)[n:4][cH:5][cH:6]1` | 1 | + |
| L03 | 3-(trimethylsilyl) | `[n:1]1[n:2][c:3]([Si](C)(C)C)[n:4][cH:5][cH:6]1` | 1 | + |
| L04 | 3-phenyl | `[n:1]1[n:2][c:3](-c2ccccc2)[n:4][cH:5][cH:6]1` | 2 (planar; +40° twist) | + |
| L05 | 3-fluoro | `[n:1]1[n:2][c:3](F)[n:4][cH:5][cH:6]1` | 1 | − |
| L09 | 3-amino (+ 2 imino tautomer checks) | `[n:1]1[n:2][c:3](N)[n:4][cH:5][cH:6]1` | 1 | none |
| L12 | cyclobuta-fused | `[n:1]1[n:2][cH:3][n:4][c:5]2CC[c:6]12` | 1 | + |
| L13 | cyclohepta-fused | `[n:1]1[n:2][cH:3][n:4][c:5]2CCCCC[c:6]12` | 2 (two ring conformers) | ≤ 0 |
| L14 | benzo-fused (1,2,4-benzotriazine) | `[n:1]1[n:2][cH:3][n:4][c:5]2cccc[c:6]12` | 1 | none |

Start geometries: `stage30/p0/library/<id>/neutral_start*.xyz` (RDKit 2024.09.6 ETKDGv3 + MMFF94, seed 2026103001; `p0/library/BUILD_REPORT.json`).

## 2. Protocol (identical to the Stage-27/28 L_geo and L_E)

- **L_geo optimisation:** RKS B3LYP-D3(BJ)/def2-SVP, grid level 4, conv_tol 1e-10, geomeTRIC with the project criteria (E 1e-7, grms 1.5e-4, gmax 2.5e-4, drms 6e-4, dmax 9e-4), at most 100 steps, assert convergence. Then the L_geo internal and RKS→UKS stability check of the final solution.
- **L_E:** B3LYP-D3(BJ)/aug-cc-pVDZ single point, grid 5, at the optimised geometry of every start. It is used for conformer selection [OP: the Stage-30 rule "lowest L_E kept"; L_geo energies are also reported] and for the gap check.
- The functions are copied verbatim from `stage27/s27.py` (`mol_rks`, `optimise`, `single_point`, `stability_lgeo`) and `stage27/s27_build.py` (`angle`, `write_xyz`). Textual identity is tested before QM.
- θ = ∠(atom 0, atom 1, atom 2) = N1–N2–C3 at vertex N2, in degrees.
- Neutral species only. No cation, Hessian, PBE0 or clamp in G0.
- Each optimised geometry is a gradient-converged stationary point. **It is not a verified minimum**, because Hessians belong to Tier 3. This limitation is reported.

## 3. References and derived quantities

| Quantity | Definition |
|---|---|
| θ₀ (parent) | 118.41495533° (`stage27/run/sp/tz/result.json`, L_geo) |
| θ_M (5,6-dimethyl) | 118.05659942° (`stage28/phaseA/run/sp/M/result.json`, L_geo) |
| Δθ_par, ρ_par | θ − θ₀; ρ_par = Δθ_par / 2.56143 (Stage-25 prescribed change) |
| Matched chemical reference [OP] | C3 probes (L02, L03, L04, L05, L09): the parent (3-H); Δθ_ref = Δθ_par. Annulation probes (L12, L13, L14): M, as in Stage 28; Δθ_ref = θ − θ_M, ρ_ref = Δθ_ref / 2.56143. Both views are reported for every probe. |
| Deformation potential (**PREDICTION, not a protonation result**) | A_pred = −5.3034 × Δθ_par kJ/mol. With the frozen class priors on the remainder (C3: μ 0, σ 6; aromatic/heteroatom annulation: μ 0, σ 6; saturated annulation: μ +0.7, σ 2.0): N_pred = A_pred + μ ± σ, and P(N ≤ −6.66) under the Gaussian prior. Also the required Δθ for the threshold at μ: (6.66 + μ)/5.30. |

## 4. Validity per probe (an invalid probe cannot satisfy G0-a and counts as incorrect in G0-b) [OP]

V-G0 requires all of the following:
- L_geo converged within 100 steps;
- L_geo internal and RKS→UKS stable;
- L_E converged with HOMO–LUMO gap ≥ 1.0 eV;
- the bond graph of the optimised geometry (geomeTRIC topology) equals the RDKit graph of the start;
- the triazine ring is planar: the max deviation of the six ring atoms from their best plane is ≤ 0.10 Å;
- for L09: the amino form's L_E//L_geo energy is lower than both imino tautomers by ≥ 10 kJ/mol, otherwise INVALID_TAUTOMER. The imino forms are run under the same protocol.

A technical failure (SCF or optimiser non-convergence) is reported as FAILED_TECHNICAL. It is never retried with altered settings.

## 5. Gate rules (copied from the frozen pilot plan)

**G0-a, reach:**
- PASS if at least one valid probe has ρ_par ≥ 0.5, i.e. θ ≥ 118.41495533 + 1.280715 = **119.69567°**.

**G0-b, mechanism:**
- The frozen sign predictions must hold for **≥ 4 of the 6 predicted probes** (L02 +, L03 +, L04 +, L05 −, L12 +, L13 ≤ 0).
- [OP] A "+" or "−" prediction is correct only if |Δθ_par| ≥ 0.1° with the predicted sign. "≤ 0" is correct iff Δθ_par < +0.1°.
- Invalid, failed and NOT_RUN probes count as incorrect.
- L09 and L14 have no prediction.

**Verdict:**
- **PASS** if G0-a and G0-b both pass. **PARTIAL** if exactly one passes. **FAIL** if neither does.
- If every valid probe reaching ρ_par ≥ 0.5 has realizability class (iv) (frozen in `p0/CLASSIFICATION.json`), PASS is labelled **PASS_PHYSICS_ONLY_REACH**.

**Diagnostics** (reported, never gating): ρ_ref; θ of every conformer start; CONFORMER_SENSITIVE if the starts' θ differ by > 0.2°; L_geo vs L_E conformer ordering.

## 6. Pipeline regression (before any probe)

- The parent D0 is optimised from its RDKit start with the G0 code.
- PASS if |θ − 118.41495533°| ≤ 0.02° **and** |E_Lgeo − (−280.12468143 Eh)| ≤ 1e-5 Eh.
- On failure, G0 stops before any probe (pipeline defect).

## 7. Budget and execution

- **Ceiling:** 6.0 allocated core-h (wall × threads, summed over units).
- **Launch rule:** a unit starts only if spent + reserved (running units' projections) + its own projection ≤ 5.5.
- **Projection:** `COST_PROJECTION.json` Tier-1 model plus 0.10 × (opt) per L_E SP. After each completed unit it is rescaled by the median measured/model ratio.
- **Concurrency:** 2 concurrent units × 4 threads. One QM process per unit; checkpointed record per start.
- **Order (cheapest first, so that the gate can be evaluated if the budget binds):** D0 regression → L05 → L09 (+ 2 tautomers) → L12 → L14 → L02 → L03 → L04 (2 starts) → L13 (2 starts).
- Units not launched for budget are NOT_RUN_BUDGET and stay in the gate denominators.
- No retry with changed settings, no candidate substitution, no cation or Tier-2 calculation.
- Stop after the G0 report.
