# KSI–ISR target verification — final summary

Generated 2026-11-27 21:18:55 CST. Primary evaluations 8/8 complete. Every structure is **NOT CERTIFIED** as a minimum-energy solution: it is a provisional ISR displacement from the analytical Hessian (eig0–2 Hessian-vector validation **FAIL**, unchanged), evaluated as an unoptimized DFT single point. Original record hashes unchanged: **True**.

**Result.** 6 of 8 predictions meet the original field (|ΔF−target| ≤ max(1 MV/cm, 10%)) and harmonic-energy (≤20%) criteria: all four unrestricted ISR targets and both probe-frozen targets. Both bond-preserving predictions fail both criteria. All 8 retain the original electronic-consistency **FAIL** (occupied-overlap gate < 0.8); see the overlap analysis below for what that gate measures.

| structure | χ | ΔF actual (err) | E pred → actual kcal/mol (err) | max/rms disp Å | Asp103/Tyr16/Tyr57/probe share | overlap gate | orbital stability | classification |
|---|---|---|---|---|---|---|---|---|
| tv_unrestricted_-5 | 13240 | -4.817 (-3.7%) | 0.592 → 0.596 (+0.7%) | 0.089/0.035 | 0.53/0.22/0.09/0.14 | 0.778 FAIL | PASS | criteria met |
| tv_unrestricted_+5 | 13240 | +5.116 (+2.3%) | 0.593 → 0.608 (+2.7%) | 0.089/0.035 | 0.53/0.22/0.09/0.14 | 0.778 FAIL | PASS | criteria met |
| tv_unrestricted_-10 | 13240 | -9.150 (-8.5%) | 2.370 → 2.450 (+3.4%) | 0.179/0.071 | 0.53/0.22/0.09/0.14 | 0.433 FAIL | RUNNING (deferred queue) | criteria met |
| tv_unrestricted_+10 | 13240 | +10.335 (+3.3%) | 2.370 → 2.545 (+7.4%) | 0.179/0.071 | 0.53/0.22/0.09/0.14 | 0.432 FAIL | DEFERRED_UNVERIFIED (queued) | criteria met |
| tv_probe_frozen_-5 | 6974 | -4.784 (-4.3%) | 1.126 → 1.161 (+3.2%) | 0.143/0.052 | 0.40/0.43/0.15/0.00 | 0.568 FAIL | DEFERRED_UNVERIFIED (queued) | criteria met |
| tv_probe_frozen_+5 | 6974 | +5.069 (+1.4%) | 1.124 → 1.114 (-0.9%) | 0.143/0.052 | 0.40/0.43/0.15/0.00 | 0.569 FAIL | DEFERRED_UNVERIFIED (queued) | criteria met |
| tv_bond_preserving_-5 | 4930 | -3.237 (-35.3%) | 1.590 → 2.278 (+43.3%) | 0.251/0.097 | 0.56/0.22/0.08/0.14 | 0.228 FAIL | DEFERRED_UNVERIFIED (queued) | **criteria failed** |
| tv_bond_preserving_+5 | 4930 | +6.369 (+27.4%) | 1.591 → 2.170 (+36.3%) | 0.251/0.097 | 0.56/0.22/0.08/0.14 | 0.227 FAIL | DEFERRED_UNVERIFIED (queued) | **criteria failed** |

**Field attainment and energetics (unrestricted).** Errors grow smoothly with amplitude: field −3.7/+2.3% at ±5 and −8.5/+3.3% at ±10 MV/cm; energy +0.7/+2.7% at ±5 and +3.4/+7.4% at ±10. The even (second-order) field part grows 3.97× from 5 to 10 MV/cm (quadratic expects 4) and the odd (cubic) energy part 7.92× (cubic expects 8). That is smooth polynomial anharmonicity on one surface, with no discontinuity.

**Selective environmental control.** With every probe atom frozen, environment-only displacements (Tyr16 43%, Asp103 40%, Tyr57 15%) reach ±5 MV/cm within 1.4–4.3% at 1.11–1.16 kcal/mol, about 1.9× the unrestricted cost. That matches the predicted compliance ratio of 1.90.

**Bond-preserving failures.** Holding C=O and the four O–H bond lengths fixed to first order lowers χ to 4930. It also requires 0.25 Å maximum displacements. Field attainment is −35%/+27% (asymmetric, with an even part of +1.57 MV/cm). Energies are 36–43% above the harmonic prediction. The linear/harmonic regime is exceeded, so these are failed forward predictions.

## Occupied-orbital overlap metric

- **Implementation** (`qm.py:107`, copied in `tv.py` `electronic_consistency`): s = singular values of C_ref,occᵀ S_x C_disp,occ. Here S_x = ⟨χ_μ(R_ref)|χ_ν(R_disp)⟩ is the **cross-geometry AO overlap** between the reference basis and the displaced basis.
- **Invariance and normalization:** both occupied sets are L²-orthonormal, so the s values are cosines of the principal angles between the two occupied subspaces, in [0,1]. They are invariant to any rotation within either occupied space.
- **Aggregation:** the gate uses only the **minimum** over 117 angles (complex), with a threshold of 0.8. The threshold is unchanged.
- **Read-only diagnostic** (`overlap_diagnostics.py`, saved orbitals only, no SCF). It reproduces the stored gate value exactly for all 8 structures.
  - The worst principal vector is always an **O 1s core orbital** (⟨ε⟩ ≈ −17 Eh) on the most-displaced oxygen: Asp103 O41, or Tyr16 O6 when the probe is frozen.
  - A **null model** carries the reference orbitals rigidly onto the displaced basis with **zero electronic change**. It gives the same minimum to within ≤0.0023 in every case.
  - The **basis-transported** overlap (both states at R_disp) is ≥0.994 everywhere. Its weakest direction is valence (⟨ε⟩ ≈ −0.49 Eh, O41 lone pair).

| structure | max heavy-atom disp Å | gate value | null model (no electronic change) | transported | probe gate / transported |
|---|---|---|---|---|---|
| reference | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 / 1.0000 |
| tv_unrestricted_-5 | 0.089 | 0.7780 | 0.7781 | 0.9993 | 0.8936 / 0.9996 |
| tv_unrestricted_+5 | 0.089 | 0.7779 | 0.7781 | 0.9993 | 0.8936 / 0.9996 |
| tv_unrestricted_-10 | 0.179 | 0.4326 | 0.4333 | 0.9973 | 0.6701 / 0.9985 |
| tv_unrestricted_+10 | 0.179 | 0.4324 | 0.4332 | 0.9973 | 0.6700 / 0.9986 |
| tv_probe_frozen_-5 | 0.143 | 0.5684 | 0.5686 | 0.9996 | 1.0000 / 1.0000 |
| tv_probe_frozen_+5 | 0.143 | 0.5685 | 0.5685 | 0.9996 | 1.0000 / 1.0000 |
| tv_bond_preserving_-5 | 0.251 | 0.2283 | 0.2298 | 0.9940 | 0.5124 / 0.9975 |
| tv_bond_preserving_+5 | 0.251 | 0.2272 | 0.2295 | 0.9940 | 0.5124 / 0.9975 |

**Interpretation.** The systematic decrease is fully accounted for by translating compact core AOs. The gate value tracks the largest oxygen displacement, is identical for ± pairs, and equals the zero-change null model. At these displacements the gate therefore **cannot distinguish** a change of electronic state from nuclear motion.
Other existing diagnostics are consistent with an unchanged closed-shell ground state: gaps of 2.37–2.60 eV, aufbau order, integer occupations, transported overlap ≥0.994, smooth polynomial field and energy scaling, and full orbital stability **PASS** at ±5 MV/cm unrestricted despite a gate value of 0.778.
This is a diagnostic interpretation only. The original gate result stays **FAIL** for all 8 structures and is not relabelled. Overlap-based evidence cannot exclude a nearby state of the same character; only the deferred stability results speak to local stability.

## Deferred orbital stability (separate stage, original settings)

Queue status: **RUNNING**; current: tv_unrestricted_-10 (deferred stability). Completed: tv_unrestricted_-5 PASS, tv_unrestricted_+5 PASS. All other structures: DEFERRED_UNVERIFIED. Rerun `finalize.py` to refresh this section.

## Validation limitations (unchanged)

- eig0: curvature error 5.693%, HVP error 58.123% → **FAIL**
- eig1: curvature error 6.096%, HVP error 18.222% → **FAIL**
- eig2: curvature error 2.395%, HVP error 17.997% → **FAIL**
- isr: curvature error 0.385%, HVP error 0.134% → **PASS**
- Projected 4-D numerical Hessian (UNVERIFIED, same 16 gradients): χ change −0.33 to −0.39%. ISR-direction numerical compliance 13181.14 vs 13240.28 analytical (-0.447%).
- No geometry optimization, Hessian reconstruction, additional targets or alternative methods were performed. Successful forward predictions are not certified minimum-energy predictions.

Files: `tables/tv_final_summary.csv`, `tables/tv_overlap_diagnostics.csv`, `results/final_summary.json`, `results/overlap_diagnostics.json`, `structures/tv_*.xyz`; stage report `TARGET_VERIFICATION_REPORT.md`.
