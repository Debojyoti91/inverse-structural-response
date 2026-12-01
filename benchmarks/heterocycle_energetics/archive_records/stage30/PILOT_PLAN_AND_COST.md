# Stage 30 — Smallest executable pilot, gates and measured-rate costs

**Nothing in this file has been run.** Costs come from `tools/cost_projection.py` → `COST_PROJECTION.json`.
- Per-step L_geo times are fitted to the 20 measured Stage-28 Phase-A units (4 threads):
  - neutral: 21.5 s/step at 166 bf, exponent 3.72, median 12 steps;
  - cation: 21.6 s/step, exponent 3.06, 15 steps.
- Hessian = 0.90 × optimisation; B3LYP + PBE0 aug single points = 0.20 × optimisation.
- Direct-SCF factor 1.41 above 326 bf (Stage-16 measurement).
- Check against measurement: the model reproduces the M, P5 and T6 neutral units within 20 %, and the P5 family total (6.1 vs 6.2 measured).
- Uncertainty factors: low 0.7×, high 1.8×. Stage-26 packages ran 2.2× an unmeasured estimate; Stage-28 Phase A ran 0.93× a measured-rate projection.

## 1. Phases

| Phase | Content | QM | Central (alloc core-h) | Proposed ceiling |
|---|---|---|---|---|
| **P0** | Freeze the six documents, the library CSV, arm rules and seeds (hash). Literature classification (i)–(iv) for every candidate. Build start geometries; mapping test (zero QM). | none | 0 | — |
| **P1 = Gate G0** | Tier 1 (relaxed neutral, all declared conformer starts) for the 8 actuator-reach probes: L02 tBu, L03 SiMe₃, L04 Ph, L05 F, L09 NH₂ (+ 2 imino tautomers), L12 cyclobuta, L13 cyclohepta, L14 benzo | yes | **4.2** (+0.1 tautomers) | **6.0** |
| **P2** | Tier 1 for the 11 remaining core singles; **Tier 2 (N1H⁺, N2H⁺ + B3LYP/aug SPs) for all 19 core singles** (exhaustive); replay of arms A1–A5 (zero QM) | yes | 2.0 + 15.1 = **17.2** | **25.0** |
| **P3** | Tier 3 certification (N4H⁺, Hessians, PBE0, θ₀-counterfactual set, self-clamps, replica) for **≤ 3** candidates selected by the predeclared rule (§3) | yes | 8.8 (median candidates); 31.2 if the three most expensive | **20.0** |
| P4 (conditional) | Combination test L21–L24 + L15 (Tier 1 + 2), only if G2 passes and the component levers each gave Δθ ≥ +0.5° | yes | 30.7 (+ Tier 3) | separate approval |
| Final test | Library L2, 80–120 candidates (`BENCHMARK_AND_BASELINES.md §5`) | yes | ≈ 120–250 (order of magnitude) | separate approval |

**Pilot P1–P3:** about 30 core-h central (52.6 in the high case for Tier 3), each phase released separately.

**Execution:**
- 2 lanes × 4 threads; one QM species per process; checkpoint per unit; resume, never restart.
- The first completed unit of each phase re-projects the phase cost. If the projection exceeds the ceiling, stop and report (Stage-26 lesson).
- A unit launches only if spent + reserved + projected ≤ ceiling − 0.5.
- Wall time ≈ core-h/8: P1 about 0.6 h, P2 about 2.2 h, P3 1–4 h.

## 2. Per-candidate projected cost (central, allocated core-h)

| id | candidate | bf def2-SVP (neutral) | bf aug (cation) | Tier 1 | Tier 2 | Tier 3 |
|---|---|---|---|---|---|---|
| L02 | 3-tert-butyl | 195 | 338 (direct) | 0.52 | 1.53 | 9.09 |
| L03 | 3-(trimethylsilyl) | 199 | 342 (direct) | 0.56 | 1.62 | 9.67 |
| L04 | 3-phenyl | 203 | 348 (direct) | 1.22 | 1.73 | 10.28 |
| L05 | 3-fluoro | 108 | 188 | 0.06 | 0.25 | 1.44 |
| L09 | 3-amino | 118 | 206 | 0.08 | 0.33 | 1.88 |
| L12 | cyclobuta-fused | 137 | 238 | 0.14 | 0.51 | 2.94 |
| L13 | cyclohepta-fused | 209 | 361 (direct) | 1.35 | 1.88 | 11.24 |
| L14 | 1,2,4-benzotriazine | 165 | 284 | 0.28 | 0.88 | 5.16 |
| L01 | 3-methyl | 123 | 215 | 0.09 | 0.37 | 2.12 |
| L06 | 3-methoxy | 137 | 238 | 0.28 | 0.95 | 2.64 |
| L07 | 3-chloro | 112 | 192 | 0.07 | 0.28 | 1.60 |
| L08 | 3-(methylthio) | 141 | 242 | 0.31 | 1.04 | 2.88 |
| L10 | 3-cyano | 122 | 211 | 0.09 | 0.36 | 2.07 |
| L11 | 3-(trifluoromethyl) | 150 | 257 | 0.20 | 0.66 | 3.86 |
| L16 | 5,7-dihydrofuro[3,4-e] | 151 | 261 | 0.40 | 0.68 | 3.94 |
| L17 | 6-methyl | 123 | 215 | 0.09 | 0.37 | 2.12 |
| L18 | 5-methyl | 123 | 215 | 0.09 | 0.37 | 2.12 |
| L19 | 6-(trifluoromethyl) | 150 | 257 | 0.20 | 0.66 | 3.86 |
| L20 | 5-(trifluoromethyl) | 150 | 257 | 0.20 | 0.66 | 3.86 |
| L15 / L21 / L22 / L23 / L24 (P4) | extension | 243–261 | 420–447 (direct) | 2.4–3.1 | 3.0–3.7 | 17.9–22.3 |

The development species D0–D3 reuse their Stage-27/28 records. Their projected costs in `COST_PROJECTION.json` are for reference only and are not re-run.

## 3. Predeclared gates and selection rules

**Gate G0 (end of P1): can chemically constrained modifications drive the actuator?**
- **G0-a, reach:** at least one valid probe has ρ_par ≥ 0.5 (θ ≥ 119.70°).
- **G0-b, mechanism:** the frozen sign predictions hold for ≥ 4 of the 6 predicted probes. Those are L02 +, L03 +, L04 +, L05 −, L12 +, L13 ≤ 0; a sign counts only if |Δθ| ≥ 0.1°. L09 and L14 carry no prediction.
- **PASS** (a and b): recommend P2. **PARTIAL** (one of them): report, and you decide. **FAIL** (neither): stop. The constrained space cannot sustain the actuator, and Stage 30 closes with that negative result.
- If every probe reaching ρ ≥ 0.5 is realizability class (iv) (e.g. cyclobuta or silyl), PASS is labelled **PHYSICS_ONLY_REACH**.

**Tier-3 selection (end of P2; rule frozen now).**
1. Candidates with Tier-2 N_par ≤ τ + 1.0 = −5.66 kJ/mol and a valid setup, in increasing N_par order.
2. If there are fewer than 3, add the candidates with the largest ρ_par ≥ 0.5 that are not yet selected, to test H_A.
3. At most 3 candidates, within the P3 ceiling, in that priority order. Candidates dropped for budget are labelled NOT_RUN_BUDGET.

**Gate G2 (end of P3): advance to P4 or the final test only if all three hold:**
- ≥ 1 certified **E1**;
- H_A AGREE for ≥ 2 of the certified candidates (or for all, if fewer than 2);
- in the replay, A4's E1/E2 yield curve is not below A2's at 50 % of the A0 budget. This is descriptive at n = 19.

**Stop and report:**
- no E1, but an E2 from the electronic family: the target is chemistry-driven, and ISR is not needed for it;
- no E1 and no E2;
- H_A fails.

## 4. How the pilot separates physics guidance from ordinary substitution and selection bias

- **Exhaustive Tier-2 measurement of the frozen core library.** Arm comparisons are replay orderings over identical, prospectively measured data, so no arm is advantaged by having chosen what was measured.
- **Electronic controls L17–L20** quantify ordinary substitution effects on N2−N1. A chemistry-only hit is classified E2, never E1.
- **Same-composition θ₀ counterfactuals** for every certified hit measure the geometric share directly. E1 needs A AGREE with A_pred and γ ≥ 0.5.
- **Predictions frozen before data:** lever signs, A_pred = s_B·Δθ, class priors on the remainder, arm rules and seeds.
- **No replacement or post-hoc library edits.** All 19 core candidates are reported with their classes, failures included.

## 5. Numerical targets (frozen)

| Quantity | Value |
|---|---|
| τ | Δδ(N2−N1) ≤ −6.66 kJ/mol (50 % of −13.31); ΔG anchor 5.71 kJ/mol = 10× ratio |
| Retention | ρ_par ≥ 0.5 ⇔ Δθ ≥ +1.28° (θ ≥ 119.70°) |
| A_pred | −5.3034 × Δθ_par kJ/mol; AGREE band max(1.0, 25 %) |
| Geometric share | γ ≥ 0.5 |
| Method | PBE0 within max(1.0, 25 %); RESOLVED rule of Stages 27–28; u_num floor 0.05 kJ/mol |
| Thermochemistry | ΔδG₂₉₈ same sign, ≥ 0.5 \|N_el\|; robust over 250–400 K and qRRHO |

## 6. Approvals requested

1. **P0 (zero QM).** Freeze, literature classification, start geometries. Decision needed on the geometry builder:
   - **(a, recommended)** a new isolated conda environment with RDKit only. It gives canonical SMILES, a valence check and ETKDG 3D starts. Neither `rl_cdftrsp` nor `.venv18` is modified.
   - (b) hand-built starts from the parent R0 with substituent templates, validated by geomeTRIC connectivity. No install, but more error-prone.
2. **P1 = Gate G0: ≤ 6.0 allocated core-h** (central 4.2). It stops at the gate and returns the G0 report with a recommendation.
3. **Not requested now:** P2 (≤ 25), P3 (≤ 20), P4 and the final test. Each needs its own release after the preceding gate.
