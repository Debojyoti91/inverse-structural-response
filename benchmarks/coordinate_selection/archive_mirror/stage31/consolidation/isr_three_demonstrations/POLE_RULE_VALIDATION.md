# Frozen Stage-13 pole/locality rule applied to the archived Stage-17 paths

Written 2026-10-26.
- **Zero QM.** Rule, inputs and outcome definitions were fixed in `POLE_RULE_PREDECLARATION.md`:
  - written 15:37, set read-only before any Stage-17 guard label was computed;
  - SHA-256 `aebc5f5df0040eae46befa0b74f3a569a1237c4840443c30e813f94ebb3d003a`, which `analysis/a3_pole_rule_stage17.py` checks before it runs.
- **Results:** `results/pole_rule_stage17.json`, `source_data/fig3_pole_rule.csv`. Figure 3f.

## 1. The rule (unchanged)

Source: `stage13/STAGE13_PREDECLARED_PROTOCOL.md` §1. Frozen 2026-10-09, before Stage 13 and therefore before every Stage-17 calculation (2026-10-17 onward).

UNSAFE ⇔ any of:
- pole margin minᵢ|1 − λΛᵢ| < 0.10;
- cond(K − λW) > 1000;
- ‖q₂‖/‖q₁‖ > 1.50.

Otherwise SAFE. A path with no quadratic root is NO_QUADRATIC_ROOT, routed to fallback, and kept outside the 2×2 table.

No threshold or definition was changed, added or tuned.

## 2. Inputs and checks

- **Inputs.** For each of the 16 Stage-17 paths, the full-space ISR-2 candidate in `stage17/run/radicals/<radical>/candidates.json`. Its `pole_metrics` were produced by `scripts/stage12_common.safety_metrics`, the function the frozen rule names.
- **Independent recomputation.** Every metric was recomputed from the archived K and b (Stage-16 Tier-1 source directories) and W(0.003), with the stored q and λ. Largest relative difference from the record: **2.8×10⁻¹²**, and no label changed.
- **Outcome.** The Stage-13 §5 endpoint definition applied to `endpoints/full_*.json`:
  - PASS: |closure| ≤ 2 meV, valid geometry, converged SCF and no path event;
  - PARTIAL: 2–10 meV;
  - FAIL: otherwise.

## 3. Path-by-path result

| Radical | Target (eV) | Margin | cond(K−λW) | ‖q₂‖/‖q₁‖ | Criteria fired | Guard | Closure (meV) | Outcome | Cell |
|---|---|---|---|---|---|---|---|---|---|
| pyrazin-2-yl | −0.05 | 0.953 | 79 | 1.000 | — | SAFE | −0.006 | PASS | TN |
| pyrazin-2-yl | +0.05 | 0.896 | 78 | 0.999 | — | SAFE | +0.004 | PASS | TN |
| methoxycarbonyl | −0.05 | 0.979 | 1270 | 1.011 | cond | UNSAFE | +0.018 | PASS | **FP** |
| methoxycarbonyl | +0.05 | — | — | — | — | NO_QUADRATIC_ROOT | — | — | not classifiable |
| cyanomethyl | −0.05 | 1.053 | 53 | **1.575** | ratio | UNSAFE | −3.416 | PARTIAL | TP |
| cyanomethyl | +0.05 | **3.4×10⁻⁴** | **1.8×10⁵** | 1.379 | margin, cond | UNSAFE | +3.428 | PARTIAL | TP |
| 1-hydroxyethyl | −0.05 | 0.936 | 235 | 0.755 | — | SAFE | +0.288 | PASS | TN |
| 1-hydroxyethyl | +0.05 | 0.246 | 848 | 1.091 | — | SAFE | +2.616 | PARTIAL | **FN** |
| ethyl | −0.05 | 0.459 | 254 | 0.796 | — | SAFE | −1.413 | PASS | TN |
| ethyl | +0.05 | **4.0×10⁻⁵** | **2.6×10⁷** | **3.144** | margin, cond, ratio | UNSAFE | +77.08 | FAIL | TP |
| methanesulfinylmethyl | −0.05 | 0.833 | 137 | 0.559 | — | SAFE | +0.677 | PASS | TN |
| methanesulfinylmethyl | +0.05 | 0.217 | **1870** | 0.904 | cond | UNSAFE | +10.17 | FAIL | TP |
| methyloxidanyl | −0.05 | 0.822 | 11 | 1.069 | — | SAFE | −1.774 | FAIL (electronic event on path) | **FN** |
| methyloxidanyl | +0.05 | **5.4×10⁻⁸** | **3.5×10⁸** | 1.315 | margin, cond | UNSAFE | −15.87 | FAIL | TP |
| cyano(methyl)aminyl | −0.05 | 0.933 | 150 | 1.157 | — | SAFE | −3.364 | PARTIAL | **FN** |
| cyano(methyl)aminyl | +0.05 | **5.6×10⁻³** | **8.6×10⁵** | **1.897** | margin, cond, ratio | UNSAFE | +14.43 | FAIL | TP |

## 4. Counts

| | Failure (PARTIAL or FAIL) | PASS |
|---|---|---|
| UNSAFE | **TP = 6** | **FP = 1** |
| SAFE | **FN = 3** | **TN = 5** |

- Classifiable paths: 15. Not classifiable: 1 (methoxycarbonyl +0.05, no quadratic root; routed to fallback by the rule). Inconclusive: 0.
- **Sensitivity 6/9 (0.67). Specificity 5/6 (0.83).** With n = 15 these are descriptive, not population rates.
- **Secondary S1** (outcome = Stage-17 certification of the full ISR-2 endpoint, which also applies the later Stage-14 structural envelope): TP 6, FN 4, FP 1, TN 4. The extra FN is ethyl −0.05: closure −1.41 meV PASS, but outside the structural envelope, which the Stage-13 rule was never designed to judge.
- **Secondary S2** (the four paths the Stage-17 report attributes to a response pole: cyanomethyl, ethyl, methyloxidanyl and cyano(methyl)aminyl, all at +0.05): **4/4 flagged UNSAFE**, each by the margin criterion and the condition number, and two also by the ratio. `poles_between_zero_and_lambda` is 0 for all four. No selected root lies beyond a pole.
- **Secondary S3** (`poles_between_zero_and_lambda`, descriptive only): 0 for every one of the 15 paths, so it carries no information here. No threshold is proposed.

## 5. The false safes, with the frozen Stage-13 §6 sub-label

This sub-label was not in my predeclaration; it is reported because it is part of the frozen Stage-13 definitions.

| Path | Why it failed | Metrics vs thresholds | Stage-13 §6 label |
|---|---|---|---|
| 1-hydroxyethyl +0.05 | closure 2.6 meV (PARTIAL); outside the structural envelope (rms, max atom) | cond 848 (< 1000), margin 0.246, ratio 1.09 | UNCOVERED, POLE_TYPE (cond > 590, outside the passing calibration range) |
| cyano(methyl)aminyl −0.05 | closure −3.4 meV (PARTIAL); outside envelope (max atom) | ratio 1.157 (< 1.50), margin 0.933 | UNCOVERED, POLE_TYPE (ratio > 1.14) |
| methyloxidanyl −0.05 | electronic event (HOMO identity switch, Gate 1); closure −1.8 meV | margin 0.822, cond 11 | EVENT_LAYER_COVERED (the event layer, not the pole rule, is responsible) |

## 6. Investigation of the "2/4 detection" statement from Phase 1

The Phase-1 claim was that the margin criterion would catch only 2 of the 4 pole-attributed failures. It is **contradicted by the source data (FAIL)**:
- The archived margins of methyloxidanyl +0.05 and ethyl +0.05 are 5.43×10⁻⁸ and 4.03×10⁻⁵.
- My Phase-1 printout truncated the strings to six characters, so the exponents were lost and the values read as 5.43 and 4.03.
- With the full values, the margin criterion alone catches all four, and the full rule catches all four.

Details: `ERRATUM_PHASE1.md`.

## 7. Assessment

**The frozen rule detects failures partially. It is reliable for pole-type failures and blind to the others.**
- It caught every failure produced by a near-singular K − λW, including the extreme cases (margins 10⁻⁸–10⁻³, condition numbers 10⁵–10⁸).
- It missed:
  - two failures driven by non-locality or curvature at metrics just inside its thresholds (cond 848 vs 1000; ratio 1.16 vs 1.50);
  - one electronic-event failure, which by design belongs to the event layer.
- It also raised one conservative flag on a passing path (cond 1270).
- It does not replace the structural-envelope gate or the electronic-event layer. Stage 17's three-gate tree caught every one of these paths (0 escaped failures, SOURCE-REPORTED).
- **No threshold should be retuned on these 15 paths.** Doing so would remove the out-of-sample character of this test.
