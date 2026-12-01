# Heterocycle energetics and L21 provenance

Reproduced by `python benchmarks/heterocycle_energetics/l21_dependency_audit.py`, which runs no QM and
fits nothing. It reads the verbatim Stage-25/27/30/31 records in
`benchmarks/heterocycle_energetics/archive_records/` and writes `l21_audit/L21_DEPENDENCY_AUDIT.json`.
`tests/regression/test_heterocycle.py` asserts every statement below.

Archive IDs map to manuscript compound numbers by canonical SMILES (`provenance/COMPOUND_NUMBER_KEY.csv`,
23/23 matched): T01–T06 = 1–6, Q01–Q06 = 7–12, Q07 = 13, D0 = 14, M = 15, **P5 = 16**,
T6 = 17, L02 = 18, L06 = 19, L12 = 20, **L21 = 21**, L23 = 22, Q00 = 23.

## 1. Parent sensitivity calibration (independent of L21)

| Quantity | Frozen | Recomputed | Source |
|---|---|---|---|
| s_B | −5.3034 kJ mol⁻¹ deg⁻¹ | −5.30337 (central difference of the Stage-27 clamped-cation N2-over-N1 selectivity at θ₀ ± 2.56143°) | `stage27/run/STAGE27_RESULTS.json` |
| Relaxed target angle Δc* | 2.56143° | 2.5614299° (Stage-25 relaxed N1–N2–C3 clamp reaching the full +0.010 e Fukui target) | `benchmarks/collective_modes`, `tests/regression/test_triazine.py` |
| τ (parent target) | −6.66 kJ mol⁻¹ | −6.654 = ½ Δδ(+2.561°). The frozen −6.66 is the rounding documented in `STAGE31_PROTOCOL.md` §3 | Stage 27 |

None of these uses L21.

## 2. Development-set empirical angle increments (parent frame, θ₀ = 118.41496°)

| Increment | Value | Evidence |
|---|---|---|
| P5 (16) Δθ_par | +0.62151° | recorded in `P4_AMENDMENT_1.md`. **Reproduced from the archived Stage-28 optimized P5 geometry** (`audit/verified_reference_geometries/D2_P5_original_order.xyz`, byte-identical to `stage28/phaseA/run/sp/P5/opt.xyz`) |
| L21 (21) Δθ_par | +1.69077° | `P4_RESULTS.json`; reproduced from `T1_L21_s2/opt.xyz` (kept syn-N2 rotamer) |
| **L21 − P5** | **+1.0693°** | difference of the two |
| L21 energetic excess (common mode) | **−3.596 kJ mol⁻¹** | observed N_par(L21) − additive N(L02 + P5) = −17.279 − (−13.682), `P4_RESULTS.json` additivity |

## 3. Frozen prospective forecasts that depend on L21

Frozen 2026-10-22T10:34:11 in `stage31/library/group1/PREDICTIONS.json`. The file is byte-identical
to the hash in the Stage-31 freeze manifest written 10:46:02. The first Stage-31 QM unit started at
11:46:07.

| Compound | L21 dependence | Frozen | Reconstruction |
|---|---|---|---|
| T01 (1) | Δθ = (L21 − P5) + L12 | 3.1095° → A_pred = −16.4909 | 1.0693 + 2.0404 = 3.1097° (using L02 instead would give 3.2748°) |
| T01 (1) | alternative N with L21 common mode | −18.47 − 3.596 = −22.066; γ_alt 0.747 | identical |
| T02 (2) | **upper angle bound = observed L21 Δθ** | 1.6908° → A_pred −8.967 | 1.69077°. The label says L01/L02; see `provenance/T02_SOURCE_LABEL_ERRATUM.md` |
| T03 (3) | Δθ = (L21 − P5) + L16 | 1.8405° → A_pred −9.7609 | 1.0693 + 0.7705 = 1.8398° |
| T03 (3) | alternative N with L21 common mode | −22.566; **γ_alt = 0.433** | QM γ = **0.430** (`fig5_decomposition.csv`) |
| T04–T06 | none | — | T05 = L01 + L13; T06 = L06 + P5 |

The frozen angle sums agree with sums of the full-precision archived components to ≤ 7×10⁻⁴°.
The archive does not record the exact rounding applied to each component when the sums were
written. The frozen values are authoritative and are not replaced.

## 4. Kinds of number — keep them apart

| Category | Examples | Use |
|---|---|---|
| Parent sensitivity calibration | s_B, Δc*, τ | independent of L21 |
| Development-set empirical increments | P5, L21 − P5, L12, L16, L01, L02 | inputs to frozen forecasts; development data, not validation |
| Frozen prospective forecasts | A_pred = −16.49, [−8.97, −7.26], −9.76 kJ mol⁻¹ | pre-QM predictions |
| Conditional estimates at observed geometry | A_cond = s_B × observed Δθ: −16.65, −7.24, −9.79 | post hoc transfer test of s_B; **not** forecasts |
| QM-observed decompositions | A = −17.18, −7.59, −10.05; N = A + C + R exactly | counterfactual QM |
| Prospective validation counts | certified geometry-dominated: 1 and 2 (kept conformer pair) of four E1 candidates; 3 not certified (γ 0.430); 4 not eligible; controls 5 (target not met), 6 (indeterminate); pyrimidines 0/6 reach target | development compounds (16, 21) are **not** counted |

Frozen-forecast errors versus QM: T01 4.0 %, T03 2.9 %; the T02 interval contains −7.59. Conditional
errors: 3.1 %, 4.6 %, 2.6 %.

## 5. Unresolved: historical matched-reference geometry linkage for L21

SI Sections S9 and S16 state that the exact historical matched-reference linkage of the L21
development decomposition remains unresolved. This release verifies that:

- the L21 and P5 angle increments are reproduced from specific archived optimized geometries;
- the L21 decomposition uses the parent frame (θ₀ from the Stage-27 triazine reference) with
  same-composition clamped cations (`P4_OPTION3_REPORT.md`);
- the canonical SMILES of L21 and L23 match compounds 21 and 22.

It does **not** identify, from the archived records, the single historical reference geometry
against which the development decomposition was matched. **The issue remains UNRESOLVED.** L23
(22), the Amendment-1 matched chemical reference, has an optimized syn-N2 conformer but no Hessian
certification of all species as minima. No L21 input was refitted or replaced.
