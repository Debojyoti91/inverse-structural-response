# Nature-level evidence assessment and final conclusions (Part D)

Written 2026-10-23. **Zero QM. No threshold, result or formulation was changed.** Sources: `COUNTERFACTUAL_EVIDENCE_MATRIX.md` (row IDs A1–A6), `MATCHED_METHOD_ANALYSIS.md` (E1–E7, M1–M4), `../SCIENTIFIC_AUDIT.md`.

## 1. The question

Does any scientific conclusion from the full ISR inverse-response formulation extend beyond the first-order parent-slope transfer demonstrated in Stage 31? And is any of it more than agreement with a conventional Taylor (harmonic plus local-sensitivity) approximation?

**Short answer.**
- **Yes, beyond parent-slope transfer.** The radical and closed-shell layers contain prospectively validated results that go further: second-order closure, pre-QM failure accounting, certified routing, and the inverse actuator setting.
- **No, not beyond Taylor/compliance theory.** ISR is, by construction, the exact solution of a constrained problem built from a harmonic energy and a first- or second-order Taylor property model. Every predictive success in Stages 0–31 is a success of that model inside its validated domain, made usable by the certification framework.
- **The ISR-specific choice tested in Stage 31 is neutral at best.** That choice is which coordinate to use, ranked by retention. It equals the chemist's heuristic in the triazine, and is no better than the heuristic in the pyrimidine on saved data. It has never been tested directly.

## 2. Evidence separated by kind

| Kind | Content | Status |
|---|---|---|
| **Established theory (textbook; not claimable as new)** | Hessian-metric minimum-norm inverse (= the first exact-Hessian SQP step, E1); second-order KKT (E2); ΔE = Δ²/2κ, cross-talk, coupling penalty (E3); relaxed-coordinate compliance (E4); distortion-type counterfactual decomposition (E7); first-order local sensitivity (E5) | established |
| **Numerical validation** | two-scale FD; D3 route; κ by two routes (2×10⁻¹⁵); spectator rule; Multiwfn reproduction (RMS 0.0002 e); analytic vs FD IP gradients; replicas (≤ 0.003 kJ/mol); PBE0 cross-checks | strong (A5) |
| **Independent predictive success** (prospective QM outcomes predicted before computation) | (i) Radical ISR-2 closures, prospective cohorts: Stage 13 14/14; Stage 17 5/16 certified with every other path classified and routed. (ii) Closed-shell transfer: 31/36 given a valid setup (Stage 28). (iii) Pre-QM failure sizes (9.6 vs 9.3–9.6 meV; ½QᵀWQ = drift). (iv) Actuator setting, energy and force within 1–4 %, and r·Δ within 1 % (2 molecules). (v) Slope transfer 3/3 prospective, 2–5 %. (vi) Additive geometry ≤ 0.031° (not ISR). (vii) Two certified E1 designs, controls 0/5 | demonstrated, scope-limited |
| **Conventional-method equivalence** (the same number would come from a standard method with the same inputs) | A_pred ≡ local sensitivity (E5); A_pred ranking ≡ angle heuristic in the triazine (E6, verified order); ISR-1 ≡ first SQP step, and its QM strain equals converged CCO within 2–3 %; ISR-2 ≡ second-order surrogate; actuator predictions ≡ inverted compliance | explicit (§2 of the matched analysis) |
| **Practical improvements (workflow, not physics)** | one-shot solutions with zero marginal QM (break-even 2.6–7.8 targets); pre-QM feasibility/failure accounting; certified routing with 0 escaped failures (Stages 13–17); 10–120 % lower harmonic strain than a metric-free gradient step (M4, model level); ISR-1 as a nonlinear-QM initialiser (2/2, 3/5, 10/10) | supported |
| **Negative or not superior** | CCO more robust (8/9 vs 7/9) and cheaper in 6/7; chemistry-only acquisition as good or better (second certified E1 at 48.1 vs 52.6 core-h; library order 38.2); energy optimality not assured (excess up to 137 %); population κ statistics NOT SUFFICIENT; second family (pyrimidine) no success | demonstrated |
| **Unresolved** | (U1) whether retention-ranked actuator selection predicts functional leverage better than a chemical heuristic or the cation-geometry mechanism; (U2) T02 ensemble γ; (U3) cross-family E1; (U4) level-of-theory and solvent robustness; (U5) any experimental observable | open |

## 3. What extends beyond first-order parent-slope transfer

| Conclusion | Beyond slope transfer? | Beyond conventional Taylor? |
|---|---|---|
| Second-order ISR improves closure over ISR-1 within a classified domain (A2.3–A2.5) | yes | no (second-order Taylor) |
| A three-mechanism failure taxonomy with routing; nothing escaped in the prospective cohorts | yes | **operationally yes:** a raw Taylor solution would have accepted pole and non-local endpoints that fail. A methodological contribution, not a physical law |
| Pre-QM prediction of the cost, cross-talk, coupling penalty and failure size of a requested change | yes | no mathematically; yes in practice (conventional optimisers do not provide it before running) |
| Inverse actuator map: setting, energy, force and retention, QM-confirmed | yes | no (compliance theory, inverted) |
| Certified geometry-mediated designs (T01, T02 kept pair) | yes (design outcome) | the *outcome* is new chemistry. The *prediction* behind it is first-order sensitivity plus empirical additivity |
| Second-order parent Taylor for the composition layer | tested (M2) | it worsens agreement; no gain |

## 4. Is the current evidence at the level of a flagship Nature journal?

**No, not on the methodological claim as it stands.**
1. A referee can show from the manuscript itself that the predictive core is harmonic/Taylor/compliance theory (E1–E5).
2. The comparisons the project ran do not favour ISR on robustness, cost or acquisition yield (A1.10, M1).
3. The one place ISR makes a choice a conventional approach would not make (actuator selection) has not been shown to matter (M3).
4. There is no experimental observable, and the composition result is one family.

What the evidence does support at a high level:
- a rigorously pre-registered, certified inverse-response framework, with honest failure accounting across descriptor classes;
- a clean physical finding: a parent actuator slope transfers to new compositions within 2–5 %, and second-order parent curvature does not explain the residual;
- the first prospectively certified, geometry-mediated site-selectivity designs in this family.

This fits a high-quality methods or physical-chemistry venue. A flagship claim would need the distinction in U1 resolved in ISR's favour, plus at least one of U3/U5.

## 5. Minimal decisive additional QM experiments (proposed only; none launched)

Existing evidence **cannot** resolve U1, the methodological distinction that matters, because the triazine coordinate equals the heuristic and the pyrimidine was laddered along one coordinate only. One small experiment resolves it. The others are listed for robustness or follow-up and are explicitly not decisive for the methodological question.

### D1 (decisive for U1): actuator-selection test on the two parents, competing pre-registered hypotheses

**Design.** On the parents only (no new molecules), build clamp ladders along several coordinates of different retention. Each coordinate is clamped at its own ISR full-target setting Δc*_k = Δc_k^(ISR-1)/r_k (computed today from the stored screens), so every coordinate is asked for the same descriptor change (Δf⁻ = +0.010 e at the target N). Measure:
- (a) the neutral strain and Δf⁻ at the clamped neutral (inverse-map check);
- (b) the functional response Δδ(target − other) with clamped cations at c₀ − Δc*_k, c₀, c₀ + Δc*_k.

| Parent | Coordinate | r | Δc*_k (computed) | Harmonic strain (kcal/mol) | Role |
|---|---|---|---|---|---|
| pyrimidine | d(N1···C4) | 0.585 | +0.0432 Å | 0.311 | ISR top (cation ladder exists; clamped neutrals + f⁻ needed) |
| pyrimidine | ∠C2–N3–C4 | 0.452 | +2.769° | 0.402 | heuristic: angle at the target N |
| pyrimidine | ∠C2–N1–C6 | 0.494 | −2.649° | 0.368 | angle at the other N (mechanism discriminator) |
| pyrimidine | d(C2···C6) | 0.216 | −0.0553 Å | 0.843 | low-retention control |
| triazine | ∠N1–N2–C3 | 0.796 | +2.561° | 0.380 | ISR top = heuristic (exists: Stages 25, 27) |
| triazine | ∠N2–N1–C6 | 0.519 | −3.270° | 0.583 | angle at the other N |
| triazine | d(N2···C5) | 0.393 | −0.0647 Å | 0.770 | mid-retention |
| triazine | d(N1···N4) | 0.195 | +0.0980 Å | 1.550 | low-retention control |

**Pre-registered hypotheses** (to be frozen before QM):
- **H_map** (inverse-map check; compliance theory): at Δc*_k, QM Δf⁻ is within the 8 % band of +0.010 e, and the QM neutral strain / harmonic prediction lies in [0.8, 1.25] for every coordinate.
- **H_ISR** (retention selection is functionally informative): the functional leverage |Δδ⁺_k| at matched descriptor change ranks with r_k (Spearman ≥ 0.8 within each parent), and the ISR top coordinate gives the largest |Δδ⁺|.
- **H_MECH** (competing; Stage-27 cation-geometry mechanism): |Δδ⁺_k| is largest for coordinates that are ring angles at a protonation site (target or other N), independent of r_k. In pyrimidine this means ∠C2–N3–C4 or ∠C2–N1–C6 ≥ d(N1···C4).

**Interpretation.**
- H_ISR holds and H_MECH fails: the full inverse formulation adds predictive information beyond heuristics. This is the methodological distinction a flagship claim needs.
- H_MECH holds: actuator selection reduces to conventional distortion chemistry. ISR's role in design is then compliance bookkeeping plus certification, and the manuscript must say so.
- Neither holds: the descriptor proxy and the functional response are decoupled.

**Cost** (measured analogues: pyrimidine REF ladder units 0.06–0.10 core-h; the triazine parent is the same size):
- per new coordinate: 2 clamped neutrals with f⁻ (N and N−1 aug SPs + Multiwfn) + 6 clamped cations with L_E/L_M, ≈ 0.8 core-h;
- 6 new coordinates + f⁻ for the pyrimidine top ≈ **5 core-h central, 7 high; suggested ceiling 8**;
- wall about 1 h. No Hessians: this is an electronic ladder, as in Stage 27 Stage B.

### D2 (robustness of a reported result, requested in Part C)

T02-ENS: about 14.5 central / 17.9 high core-h (ceiling 20). Decides U2 only. It cannot change the frozen T02 verdict and does not bear on U1.

### D3 (conditional on D1 supporting H_ISR; this is where a design advantage would be shown)

A small prospective paired library in a family where the ISR coordinate and the heuristic disagree (the pyrimidine is the existing case). Pairs of candidates are designed to move the ISR coordinate or the heuristic coordinate separately, under the frozen Stage-31 machinery and criteria.
- Rough size: 8–10 molecules, Tier 1–2 0.9–3.6 core-h each, plus Tier 3a for eligible ones (~1.2–2.4).
- Cost ≈ 25–40 core-h.
- It is not minimal and should be decided only after D1.
- A yield-superiority claim would further need the protocol's 60–120-candidate test (hundreds of core-h) and is not proposed here.

### D4 (independent-method robustness, recommended before any submission; not decisive for U1)

Single points at two further functional families (e.g. range-separated hybrid and meta-GGA hybrid, def2-TZVP) on the stored geometries entering A and N: 6 cations per candidate (T01, T02, T03) + the 6-point parent ladder.
- About 24 geometries × 2 functionals ≈ 5–10 core-h.
- A canonical correlated-wavefunction check at ~400 basis functions is not feasible on this machine.

**Minimal decisive set for the key methodological distinction: D1 alone (≈ 5 core-h).** D2 and D4 are robustness experiments. D3 is conditional.

## 6. Final scientific conclusions for review

1. **Equivalence is explicit.**
   - The Stage-31 geometric energy prediction A_pred = s_B·Δc is mathematically identical to a conventional first-order local sensitivity along the same coordinate.
   - Within the triazine family its candidate ranking is identical to the ring-angle heuristic.
   - ISR-1 is the first exact-Hessian SQP step; ISR-2 is the exact second-order surrogate solution.
   - No performance advantage of ISR over conventional Taylor response is claimed or supported.
2. **What is genuinely the ISR methodology's** is a certified, pre-registered inverse workflow:
   - one-shot minimum-strain solutions with closed-form pre-QM cost and failure accounting;
   - a classified routing tree with no escaped failures in the prospective radical cohorts;
   - an inverse actuator map confirmed by QM within 1–4 %.

   These are practical and methodological improvements over ad hoc sensitivity analysis. They are not new physics, and not superior to a converged conventional optimiser in robustness or cost.
3. **Physical findings that stand on their own:**
   - parent-to-composition slope transfer within 2–5 %, not explained by parent curvature (M2);
   - the post hoc cation-angle mechanism of the basicity response;
   - two prospectively certified geometry-mediated designs, with controls behaving.
4. **Separated from ISR:** the candidate geometry predictions (empirical additivity) and the functional mechanism (cation angle preferences, not f⁻).
5. **Unproven:**
   - functional value of retention-based actuator selection (decided by D1, ≈ 5 core-h);
   - T02 ensemble γ (T02-ENS, ≈ 15 core-h; protocol prepared);
   - cross-family success;
   - level/solvent robustness;
   - any experiment.
6. **Venue realism.** On current evidence the work is a strong methods/physical-chemistry paper. A flagship Nature-journal claim would require D1 to favour H_ISR, followed by a prospective success that depends on the ISR-specific choice (D3) or an experimental observable. If D1 favours H_MECH, the honest flagship story is not available, and the paper should be positioned as a certified framework plus a physical transfer law.
