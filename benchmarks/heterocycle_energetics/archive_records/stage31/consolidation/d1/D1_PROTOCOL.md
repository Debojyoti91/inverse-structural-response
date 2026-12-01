# D1 — Independent quantum-response coordinate counterfactual: frozen protocol

Written 2026-10-23, before any D1 QM. Frozen by `freeze/FREEZE_SHA256_D1.json`, together with the code, the numerical prediction ledger (`run/PREDICTIONS_D1.json`), the unit list (`run/SPECS_D1.json`) and the test record. **No QM runs until you write `run/APPROVAL_D1.json`** (template: `APPROVAL_D1.template.json`) and the preflight passes.

**Preserved unchanged:** every Stage 0–31 record, calculation, verdict and threshold. D1 writes only under `stage31/consolidation/d1/`. Its results never enter any Stage-31 count, H_A tally or certification.

Companion documents:
- `D1_MATCHED_METHOD_MATRIX.md`: what each method predicts from which information, and the algebraic identities;
- `D1_PREDICTION_LEDGER.md`: every pre-registered number;
- `D1_COST_ESTIMATE.json`.

---

## 1. Question

At the **same prescribed electronic-property change** (Δf⁻ = +0.010 e at the target nitrogen; Stage-23 application C), do coordinates of different ISR retention produce the protonation-selectivity response that ISR's coordinate selection implies? Two sub-questions follow:
- **Selection:** is ISR's coordinate the most effective one?
- **Mechanism:** is the response mediated by the descriptor (f⁻), or by local protonation-site angle effects (the Stage-27 cation-angle mechanism)? Both may hold at once.

## 2. Parents and frozen ISR inputs (recovered; nothing recomputed by QM)

| | 1,2,4-triazine | pyrimidine |
|---|---|---|
| ISR setup (R0, K, J at RKS B3LYP-D3(BJ)/aug-cc-pVDZ) | `stage23/setup/triazine124` | `stage31/reference/pyrimidine/isr_setup/pyrimidine` |
| Target / other site | N2 / N1 | N3 / N1 |
| ISR target | Δf⁻(N2) = +0.010 e | Δf⁻(N3) = +0.010 e |
| ΔE_ISR-1 (κ) | 0.3023 kcal/mol (κ 0.1038) | 0.1817 kcal/mol (κ 0.1727) |
| Frozen retention screen | `stage25/run/ACTUATOR_SCREEN.json` | `stage31/reference/pyrimidine/ACTUATOR.json` |
| L_geo parent neutral (ladder c₀) | `stage27/run/sp/tz` | `stage31/run/pilot/units/REF_neutral` |
| Existing top-coordinate cation ladder (calibration only) | Stage 27: Δδ⁺ −13.308 / Δδ⁻ +13.861 (L_E) | Stage 31 REF: Δδ⁺ −6.436 / Δδ⁻ +6.156 (L_E) |
| Existing top-coordinate descriptor demonstration | Stage 25: Δf⁻ +0.00987 e, 0.375 kcal/mol | none (new in D1) |
| Mechanism evidence | Stage 27 post hoc: cation preferred angles (N1H⁺ 115.1°, N2H⁺ 124.8°) reproduce s_B harmonically (−5.63 vs −5.30) | none |

## 3. Coordinates (selection fixed before any D1 data)

The coordinates were listed in `counterfactual/NATURE_EVIDENCE_ASSESSMENT.md` §5 before this protocol, and are not changed.

| Parent | Role | Coordinate | Retention r |
|---|---|---|---|
| triazine | ISR top = ring-angle heuristic | ∠N1–N2–C3 | 0.796 |
| triazine | alternative nitrogen (angle at N1) | ∠N2–N1–C6 | 0.519 |
| triazine | mid-ranked | d(N2···C5) | 0.393 |
| triazine | low-ranked | d(N1···N4) | 0.195 |
| pyrimidine | ISR top | d(N1···C4) | 0.585 |
| pyrimidine | ring-angle heuristic (angle at the target N3) | ∠C2–N3–C4 | 0.452 |
| pyrimidine | alternative nitrogen (angle at N1) | ∠C2–N1–C6 | 0.494 |
| pyrimidine | low-ranked | d(C2···C6) | 0.216 |

The zero-QM power scan over every coordinate with r ≥ 0.15 (`run/power_scan_*.json`) is a diagnostic only. It shows that no single coordinate of either parent separates the two mechanisms much better than the pre-selected set. The extremes are Λ ratio 1.416 (triazine, d(N1···C3)) and 0.837 (pyrimidine, d(C2···C4)). The selection is not changed in response.

## 4. What is predicted, by which method (full detail in the matched-method matrix)

Per coordinate k, every prediction is computed with zero QM from the frozen K, J and Wilson-B rows (`code/d1_predict.py`, using `s25_actuator` unchanged):

| Quantity | Formula | Method |
|---|---|---|
| Required coordinate change Δc*_k | Δ·(g_kK⁻¹g_k)/(g_kK⁻¹J) | ISR actuator map ≡ conventional relaxed-coordinate compliance |
| Target attainment | J·Q_k = +0.010 e exactly (harmonic) | same |
| Structural displacement | Q_k = K⁻¹g_k Δc*_k/(g_kK⁻¹g_k) → aligned RMS and largest-atom displacement | same |
| Harmonic strain | E_k = ½Q_kKQ_k = ΔE_ISR-1/r_k | same |
| IP cross-talk (secondary) | J_IP·Q_k | same |
| Site-angle changes Δθ_target, Δθ_other, and Λ_k = Δθ_target − Δθ_other | Wilson-B rows of the two ring angles at the protonation sites, applied to Q_k | same |
| Protonation response, **H_DESC** (descriptor mediation: the premise that makes retention-ranked selection functionally optimal) | Δδ⁺_k = Δδ⁺_top × a_k/a_top (a = attained Δf⁻ / 0.010; pre-data a = 1) | calibrated on the existing top-coordinate ladder |
| Protonation response, **H_LPA** (local protonation-angle mechanism) | Δδ⁺_k = Δδ⁺_top × Λ_k/Λ_top | calibrated on the same ladder |

**Algebraic identity (verified numerically, test T5).** The ISR actuator prediction and the conventional Hessian-weighted compliance prediction use the same K, J and B. They are the same expressions: an independent Cartesian pseudo-inverse route agrees to ≤ 1×10⁻⁴ relative for all eight coordinates. **Therefore D1 can show no superiority, and no novel mathematical prediction, of ISR over conventional response theory.** What D1 tests is (i) whether that standard response theory holds for the coordinate set (H_MAP), and (ii) two physical hypotheses about the downstream property (H_SEL, H_DESC vs H_LPA).

## 5. QM units (50 new; existing units reused, never recomputed)

**Descriptor arm** (14 units, `DA_*`; Stage-25 actuator-demonstration protocol):
- Constrained optimisation of the parent neutral at RKS B3LYP-D3(BJ)/aug-cc-pVDZ (geomeTRIC `$set`, project criteria, ≤ 80 steps), with coordinate k clamped at c₀,ISR ± Δc*_k.
- Then the Stage-23 property point: neutral RKS with gradient, vertical UKS cation, Multiwfn Hirshfeld f⁻ (8-decimal charges), IP and gap. Plus the constraint-force split, Eckart displacement and harmonic strain of the realised structure.
- Coverage: all four pyrimidine coordinates and the three new triazine coordinates, each at + and −. The triazine top was measured in Stage 25 and is a comparator only.
- The Stage-25 full certification (`G.validate`) is not part of D1.

**Functional arm** (36 units, `FA_*`; Stage-27/31 ladder protocol):
- Parent cations, target site and other site, at L_geo (RKS B3LYP-D3(BJ)/def2-SVP, geomeTRIC Stage-27 criteria), with coordinate k clamped at c₀,Lgeo + {−Δc*_k, 0, +Δc*_k}.
- L_geo internal and external stability, then L_E (B3LYP-D3(BJ)/aug-cc-pVDZ) and L_M (PBE0-D3(BJ)/aug-cc-pVDZ) single points.
- Run by the frozen `isr31` unit runner (FrozenBackend, `ISR31_MAXMEM_MB=48000`).
- Coverage: the three new coordinates per parent × 2 sites × 3 points. The top-coordinate ladders exist.
- δ_s = E(target cation) − E(other cation); Δδ± = δ_s(±) − δ_s(0).

**Order** (fixed; matters only if a stop occurs):
1. triazine ALT_N and LOW ladders (the discriminating coordinates);
2. pyrimidine heuristic ladder (the selection test);
3. pyrimidine descriptor arm;
4. triazine descriptor arm;
5. remaining ladders (triazine MID, pyrimidine ALT_N, LOW).

**Execution:** 2 lanes × 4 threads; AC power and lid open preferred; battery/lid-aware launch gate (`isr31.ops2`, Releases 2–3 policy); `caffeinate -i -m -s`.

## 6. Pre-registered endpoints and decision rules (implemented in `code/d1_analyse.py`; exercised on synthetic outcomes by the tests)

Tolerances reuse frozen project conventions. None was chosen to make a hypothesis pass.

### E1 — H_MAP: standard inverse/compliance response holds for every coordinate
Per descriptor unit, a pass requires all three clauses:
- **target attainment:** |Δf⁻ − (±0.010)| ≤ 0.0008 e (Stage-23 band);
- **strain:** QM strain / harmonic E_k ∈ [0.8, 1.25];
- **displacement:** |RMS_obs/RMS_pred − 1| ≤ 0.25.

The IP cross-talk (within max(8 meV, 25 %)) is secondary. A unit that fails a state check (clamp held, hole from HOMO, ⟨S²⟩_cation ≤ 0.80) or fails technically counts as not passing.

| Verdict | Units passing (of 14) |
|---|---|
| H_MAP_SUPPORTED | ≥ 12 |
| H_MAP_PARTIAL | 8–11 |
| H_MAP_NOT_SUPPORTED | ≤ 7 |

Reading: a successful **application of standard response theory**, not an ISR-specific finding.

### E2 — H_SEL: retention-based selection picks the most functionally effective coordinate
- Statistic per parent: η_k = |Δδ⁺_k (L_E)| / E_k,QM, with E_k,QM the QM strain of the + descriptor unit (triazine top: Stage 25, 0.375 kcal/mol).

| Verdict | Rule |
|---|---|
| H_SEL_SUPPORTED | η_top > every other η |
| H_SEL_SUPPORTED_WITH_TIE | no other η exceeds η_top by more than 8 % |
| H_SEL_FAIL | any η_k > 1.08 η_top |
| H_SEL_INDETERMINATE | missing data |

- Pre-registered expectation: **both H_DESC and H_LPA predict H_SEL_SUPPORTED in both parents**.
  - triazine: η 35.0 vs ≤ 28.5 kJ mol⁻¹ per kcal mol⁻¹;
  - pyrimidine: 20.7 vs ≤ 18.7, a thinner margin.
- A FAIL would falsify retention-based selection under both mechanisms.
- A PASS confirms a prediction of standard response theory. It is not evidence for anything beyond it.

### E3 — Mechanism: descriptor mediation (H_DESC) vs local protonation-angle (H_LPA)
- Statistic per new coordinate: R_k = Δδ⁺_k/Δδ⁺_top (L_E).
  - Prediction under H_DESC: a_k/a_top (measured descriptor attainment ratio; 1.0 if the descriptor unit is indeterminate).
  - Prediction under H_LPA: Λ_k/Λ_top (frozen).
- **Agreement:** |R_k − prediction| ≤ 0.08 × |prediction|. The 8 % is the Stage-23 certification band, at least 3× the expected method and numerical uncertainty of R.
- **Method check:** |R_k(L_E) − R_k(L_M)| ≤ 0.04, else the coordinate is INDETERMINATE.
- **Per-coordinate class:** DESC, LPA, BOTH (both within tolerance; both supported simultaneously) or NEITHER. Position t_k = (R_k − DESC_k)/(LPA_k − DESC_k) when the two predictions differ by ≥ 0.10.
- **Discriminating coordinates (frozen pre-data, a = 1):** those whose two 8 % bands do not overlap. These are **triazine ∠N2–N1–C6 (DESC 1.00 vs LPA 1.247) and d(N1···N4) (1.00 vs 1.363)**. **No pyrimidine coordinate is discriminating** (LPA ratios 1.120, 1.071, 0.921).
- **Overall verdict**, over the determinate discriminating coordinates:

| Verdict | Rule |
|---|---|
| INCONCLUSIVE | fewer than 2 determinate |
| DESCRIPTOR_MEDIATION_FAVOURED | all DESC |
| LOCAL_ANGLE_FAVOURED | all LPA |
| COMBINED | every t in [0.25, 0.75], or both DESC and LPA classes present |
| NEITHER_MODEL | all NEITHER with t < −0.25 or > 1.25 |
| MIXED_INCONCLUSIVE | otherwise |

- **Both supported simultaneously** is reported (`both_supported_simultaneously`) when every determinate non-discriminating coordinate is BOTH and the discriminating verdict is COMBINED or INCONCLUSIVE.

### E4 — secondary (reported, no verdict)
- absolute Δδ⁺ against both models with the Stage-30 AGREE band (25 %). **Pre-registered: no coordinate is separable at 25 %**;
- linearity Δδ⁺/(−Δδ⁻) ∈ [0.5, 2];
- B3LYP vs PBE0 spread;
- the minus-branch ratios.

### Pre-registered power statement
- Under these rules D1 can discriminate the two mechanisms only through **two triazine coordinates**. In the pyrimidine, where ISR's coordinate differs from the heuristic, the descriptor and local-angle predictions agree within 12 % for every coordinate.
- The most likely informative outcomes are therefore H_MAP, H_SEL (both parents) and a two-coordinate mechanism reading in the triazine.
- A pyrimidine mechanism verdict is not possible by design. This is stated now, so it cannot be reinterpreted later.

## 7. Numerical quality checks

- **Functional unit is valid if:** DONE; clamp held (≤ 0.01° or ≤ 10⁻⁴ Å); `isr31.units.state_ok` (L_geo internal + external stability, L_E converged with gap ≥ 1 eV, graph preserved, ring planarity ≤ 0.10 Å, proton on the declared N); L_M present.
- **Ladder use:** a coordinate's ladder is used only if all six of its units are valid.
- **Descriptor unit is valid if:** DONE (geomeTRIC converged within 80 steps, `assert_convergence`); clamp held; hole from the HOMO; ⟨S²⟩_cation ≤ 0.80.
- **Clamp values** are recomputed at run time through the Stage-25 coordinate routine and must equal the frozen ladder values to 10⁻⁶ (test T9).
- **No fitting:** the response models, tolerances and coordinate list are frozen. D1 outcomes cannot change them, and every failed or negative case is reported in the denominators.

## 8. Stop conditions

- **Budget:** strict reservation with upper bounds (a unit launches only if spent + upper bounds of running units + its own upper bound ≤ stop). Units that do not fit are recorded NOT_RUN_BUDGET, never dropped.
- **Technical failures:** recorded FAILED_TECHNICAL and never retried. Once ≥ 4 units of one arm have failed and that arm's failure fraction among its completed units is ≥ 25 %, the driver launches no further unit of that arm. The remaining units are recorded NOT_APPLICABLE, with the reason in `run/STOP_RULE_D1.json`, and are reported.
- **Interruption:** completed units are kept; partial units go to `run/_incomplete` and restart from their start geometry.
- **Live processes:** no other QM job may run concurrently; the preflight checks this.

## 9. Reporting (after a separately authorised run)

- `d1_run.py evaluate` writes `run/D1_RESULTS.json`. It is deterministic, and re-derivable from the unit records.
- A separate report will set every endpoint against this protocol and the prediction ledger. It will distinguish:
  - (a) successful applications of standard response theory (H_MAP, and H_SEL if it passes);
  - (b) genuinely new physical findings, e.g. which mechanism governs site-selective protonation under matched descriptor change, or a coordinate dependence not captured by f⁻;
  - (c) inconclusive or negative results.
- Nothing from D1 enters Stage-31 counts.

## 10. What D1 cannot establish

- superiority of ISR over conventional response (identity);
- any statement about new molecules or design yield;
- solvent or level-of-theory robustness beyond PBE0 single points;
- a pyrimidine mechanism verdict (non-discriminating by design).
