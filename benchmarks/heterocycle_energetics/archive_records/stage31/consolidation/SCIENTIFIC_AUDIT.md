# ISR-CDFT — Stage 31 final scientific audit (Part A)

Written 2026-10-23. **Zero QM.** No frozen file, threshold, verdict or result was changed. Every number below is quoted from a stage report or recomputed read-only from stored records; the source is named each time. Evidence files are hashed in `workflow/EVIDENCE_INDEX.json`.

Status words used throughout:
- **DEMONSTRATED**: certified QM outcome under criteria frozen before the data.
- **SUPPORTED (scope)**: demonstrated, but only within the stated scope.
- **NOT SUPPORTED**: tested, and the evidence goes against the claim or does not reach it.
- **UNTESTED / HYPOTHESIS**: no calculation addresses it.

---

## 1. What ISR-CDFT is, as frozen

Three layers were frozen at different times. They share one object: the energy Hessian K of a verified minimum R0, used as the metric of an inverse problem.

| Layer | Frozen in | Statement | Validated domain |
|---|---|---|---|
| **L1. Radical descriptor inverse response** | `stage15/ISR_CDFT_THEORY_FREEZE.md` | ISR-1: Q₁ = (Δω/κ_ω) K⁻¹b, ΔE₁ = Δω²/2κ_ω, κ_ω = bᵀK⁻¹b. ISR-2: (K − λW)Q = λb with the production root rule. Three-gate tree (electronic, structural locality, one independent endpoint single point ≤ 0.002 eV). | Neutral doublets of 3–9 atoms, UKS/B3LYP-D3(BJ)/aug-cc-pVDZ, ω_pub, ±0.05 eV |
| **L2. Property-general ISR** | `stage23/STAGE23_CRITERIA.md` (Stages 20–24 code) | ISR-1 for any property vector J: Q = K⁻¹Jᵀ(JK⁻¹Jᵀ)⁻¹Δ (scalar and coupled targets); ISR-2 = joint KKT by homotopy; reduced ISR-2 in a 3-D subspace. Certification by independent QM with state continuity. | Radical ω/η, closed-shell KS gap and ΔSCF IP, Hirshfeld f⁻; 18 molecules |
| **L3. Actuator and composition layer** | Stage 25 actuator analysis; Stage 27 ladder; Stage 30 `MATHEMATICAL_FORMULATION.md` / `BENCHMARK_AND_BASELINES.md`; Stage 31 protocol | Retention r = cos²_{K⁻¹}(J, ∇c) and the minimum-strain clamp change Δc*. A response coefficient s_B measured on the clamped parent. Prediction A_pred = s_B·Δc for a new composition. Exact decomposition N = A + C + R by same-composition counterfactual clamps. E1 = geometry-mediated functional control (V1–V7). | 1,2,4-triazine N2−N1 protonation (and one pyrimidine reference) at B3LYP-D3(BJ)/aug-cc-pVDZ//def2-SVP, gas phase |

**The key distinction for the manuscript.** Only L1 and L2 are ISR-CDFT *inverse response* in the strict sense: a Hessian-metric solution checked by an independent endpoint calculation. L3 uses ISR in two places only:
1. to **choose the coordinate** (the actuator with the highest retention);
2. to **set the scale** Δc* (the clamp change that buys +0.010 e in f⁻ at the target N).

The response coefficient s_B is then **measured** by a QM clamp ladder on the parent. The candidate geometries Δc are **predicted from additive development increments** (Stages 28–30), not from the Hessian. Stage 27 showed post hoc that the basicity effect itself is mostly the cations' own preferred ring angles at the clamped N: the f⁻ descriptor gave the right sign but not the magnitude (s_B from the harmonic cation picture −5.63 vs measured −5.30; `stage27/STAGE27_REPORT.md`).

---

## 2. Evidence chain, stage by stage (frozen outcomes, unchanged)

### 2.1 Radical descriptor validation (L1), Stages 0–17

| Stage | Question | Frozen outcome | n |
|---|---|---|---|
| 0–5 | Hydroxymethyl proof of concept | ISR-1 closure 8.9 meV at +0.05 eV; ISR-2 0.71 meV (92 % better) | 1 radical |
| 6 | Target sweep | ISR-2 PASS at all six targets ±0.02…±0.10 eV (≤ 1.8 meV); ISR-1 only at ±0.02 | 1 radical |
| 7–9 | Multi-radical pilot; branch events | 90 % ISR-2 PASS; azanyl −0.05 is a true frontier crossing, fixed by branch-aware continuation (closure 2.9×10⁻⁷ eV) | 5 radicals |
| 10 | Event architecture | 0 false positives on regression | 5 + 20 |
| 11 | **Prospective** ISR-2 | 20 paired tests: linear MAE 4.9 meV, quadratic 3.0 meV, 90 % PASS; methylaminyl fails both signs (response pole) | 10 radicals |
| 12 | Methylaminyl diagnosis | QUADRATIC_RESPONSE_POLE_BREAKDOWN (selected root is the surrogate's global minimum) | 1 |
| 13 | **Prospective** pole guard | Raw ISR-2 14/14 PASS; guard 0 false safe; 4 radicals lost to stencil events (not replaced) | 12 radicals |
| 14 | Three-gate architecture | 7 accepted, 9 routed to nonlinear QM, 0 escaped failure; decision C by a frozen clause later shown defective (recorded, not changed) | 8 radicals |
| 15 | Spectator rule; energy audit | Spectator rule cleared all 49 flagged points; energy excess 0.007 %, 4.9 %, 7.8 %, 58 %, 137 % → **energy optimality not assured** (decision B) | 3 + 6 endpoints |
| 16 | Population compliance atlas (Tier 1: R0, K, b, κ_ω) | 103 valid radicals (47 historical + 56 prospective); frozen stability verdict **NOT SUFFICIENT** (median log κ and ρ(η₀, κ) not stable) | 103 |
| 17 | **Prospective** case-level physical validation | 16 paths: 5 accepted ISR-2 endpoints; 10 realised only by nonlinear constrained QM (poles 4, non-locality 5, closure 1, no root 1); 1 unresolved electronic event. Energy excess of accepted endpoints 0.03–30 % | 8 radicals |

**Reading.** The local radical theory works where the second-order model is valid and the tree catches the cases where it is not. The energy claim is an upper bound only. The population-level κ statistics did not stabilise by the frozen rule. Stage 17 is the honest case-level number: **5/16 paths certified by ISR-2 itself**, all 16 classified.

### 2.2 Property generalisation (L2), Stages 20–24 and 28

| Stage | Outcome (frozen) |
|---|---|
| 20 | η control ±25 meV: 6/6 certified at ISR-1 |
| 21 | Joint Δω = 0, Δη = ±25 meV: 6/6; ω drift 1.5–4.5 → 0.02–0.09 meV, equal to ½QᵀW_ωQ |
| 22 | Finite amplitude ±50/±75 meV: 12/12 (8 ISR-1, 4 ISR-2-only) |
| 23 | 24 cross-application challenges: **14 full / 4 partial / 6 rejected** as executed (the report headline "16 full" is an arithmetic error; erratum in `stage25/BENCHMARK_LEDGER.csv`). Scalar closed-shell 8/8. Radical ISR-1 misses predicted by stored W to < 1 meV |
| 24 | Reduced ISR-2 recovers imidazole 2/2 at 1/24–1/46 of full-W cost; acrylonitrile refused by the frozen conditioning check (cos 0.97–0.99) |
| 28 | **Independent prospective three-domain cohort**: 31/48 full (65 %; Wilson 50–77 %); 3/12 molecules SETUP_INVALID (state definition); 31/36 (86 %) given a valid setup; T1 scalar transfer NOT met (domain C), T2 coupled met. Reconciled 47/72 over 18 molecules |

Stages 20–22 used development radicals (B2/B4/B5); they are not independent tests.

### 2.3 Physical realisation and functional consequence (L3), Stages 25–27

- **Stage 25 actuator demonstrations** (two molecules): the ISR-predicted single clamp (triazine ∠N1–N2–C3 ±2.561°; acrylonitrile C=C ∓0.0135 Å) gives certified descriptor changes; setting, energy and constraint force predicted within 1–4 %. Releasing the clamp returns R0.
- **Stage 26** (P5 cyclopenta-fused triazine as a scaffold that imposes the angle): ρ 0.363, NOT_COMPELLING.
- **Stage 27** (functional consequence): the actuator shifts δ(N2−N1) protonation by −13.31 / +13.86 kJ/mol in the constrained parent (linear, PBE0 within 0.13); Gate A experimental calibration passed on relative PA/GB of three azines. Mechanism post hoc: the cations' own angle preferences.

### 2.4 Composition design (L3), Stages 28, 30, 31

| Evidence | Molecules | Frozen outcome |
|---|---|---|
| Stage 28 Phase A (development) | P5, T6 | P5 GEOMETRIC_CONTRIBUTION_ONLY (A −5.30 vs A_pred −5.20; net only 22 % of the target); T6 NOT_DEMONSTRATED |
| Stage 30 G0 + P2 (development) | 8 probes + 19 core | 7/19 met the target, **0/19 E1** (all E2); arms replay: chemistry-only best, ISR not better |
| Stage 30 P4 (development) | L21 | **E1 (PASS)** with thin margins (γ 0.540, PBE0 0.529); conformationally validated |
| **Stage 31 Group 1 (prospective)** | T01–T06 | **T01 E1 (PASS)** (γ 0.750; all margins wide); **T02 E1 (PASS)** for the kept conformer pair only (ρ 0.533, γ 0.565, PBE0 γ 0.534); T03 E2 (γ 0.430); T04 E2 (ρ 0.474); T05 PARTIAL (geometry control); T06 E2 at Tier 2, Tier-3a decomposition INDETERMINATE (chemistry control) |
| **Stage 31 Group 2 (prospective)** | Q00–Q07 | Reference gate PASS (actuator d(N1···C4), s_B −145.66 kJ mol⁻¹ Å⁻¹, τ −3.218); **no candidate met the target**; Q06 control NOT_E1; G2 H_A NOT_ASSESSABLE |
| Q06-SENS (not counted) | Q06 | rotamer artefact CONFIRMED (13.9 kJ/mol, 32 % of N, entirely in C); A stable; classification unchanged |

---

## 3. Mathematical provenance of the Stage-31 predictions

### 3.1 What enters each prediction

| Predicted quantity | Formula | Inputs | Origin of every input | Uses any Stage-31 QM? |
|---|---|---|---|---|
| Actuator coordinate (triazine) | top retention r = cos²_{K⁻¹}(J, ∇c) | K, J of the parent triazine (aug-cc-pVDZ Stage-23 setup) | Stage 23 setup; Stage 25 screen (`ACTUATOR_SCREEN.json`, mtime 2026-10-20 15:44) | no |
| Δc* = +2.561° | minimum-strain clamp change for Δf⁻(N2) = +0.010 e | same | Stage 25 | no |
| s_B = −5.3034 kJ mol⁻¹ deg⁻¹ | [δ_s(c₀+Δc*) − δ_s(c₀−Δc*)]/(2Δc*) | parent cation clamp ladder | Stage 27 units (`stage27/run/sp/tz*H*`, mtime 2026-10-20 21:40); reproduced by `tests/test_regression.py` | no |
| τ = −6.66 kJ/mol | ½ Δδ⁺(parent) | same ladder | Stage 27/30 | no |
| Frozen Δθ_par of T01–T06 | sum of development increments (C3 group from L02/L21−P5, annulation from L12/P5/…) | development Tier-1 geometries | Stages 28–30 (latest source P4 Option 3, 2026-10-22 01:27) | no |
| Frozen pre-QM A_pred, γ_pred, N | s_B·Δθ_par; N = A_pred + rest (two variants: additive, and with the L21 common-mode term −3.596) | above | `library/group1/PREDICTIONS.json`, frozen 2026-10-22 10:34:11 | no |
| A_pred on the observed geometry | s_B·Δc_obs | s_B (historical) and Δc of the **Tier-1/Tier-2 relaxed neutral** | neutral geometry from Stage-31 QM | **yes: the neutral geometry only** |
| Pyrimidine actuator, Δc*, s_B, τ | same formulas | parent pyrimidine only | Stage-31 reference run (R1–R4), before any pyrimidine candidate | parent only; no candidate data |

### 3.2 Timeline and hash verification (performed read-only today)

| Event | Time |
|---|---|
| Last development input (P4 Option 3 results) | 2026-10-22 01:27 |
| Group-1/Group-2 predictions frozen (`PREDICTIONS.json` stamp) | 2026-10-22 10:34:11 |
| Scientific freeze `freeze/FREEZE_SHA256.json` (69 files) | 2026-10-22 10:46:02 |
| R1 amendment freeze | 11:03:47 (revised 11:04:20) |
| **First Stage-31 QM unit** (REF_neutral, pyrimidine parent) | 2026-10-22 11:46:07 (the first ISR-setup R0 run began 11:32, also after the freeze) |
| First Tier-3a unit (CFN_T01_s2) | 2026-10-22 22:52:04, after FREEZE_SHA256_R2 (22:50:08) |
| First Tier-3b unit (PB_T01_N1) | 2026-10-23 02:40:05, after FREEZE_SHA256_R3 (02:36:19) |

**Hash check today (my own read-only script; `stage31/run` and the frozen tools were not executed).**
- The scientifically decisive files **match the original pre-QM freeze**: `library/group1/PREDICTIONS.json`, `library/group1/library.csv`, `library/group2/*`, `isr31/config.py`, `isr31/isr.py`, `isr31/decomp.py`, `isr31/certify.py` (63 of 69 files match).
- The six files that differ (`qm.py`, `units.py`, `reference.py`, `isr_setup_wrapper.py`, the dry-run test and its output) were changed only by the operational amendments of `RELEASE1_EXECUTION.md` §2 and §5–§8 (memory switch, `__main__` guard, thread pinning, scheduler). Each was re-frozen in R1 or R1-B2. **Every file matches its latest freeze manifest** (R1-B2 8/8, R2 15/15, R3 10/10).

### 3.3 Independence verdict

| Claim | Verdict |
|---|---|
| s_B, Δc*, τ and the actuator are independent of every prospective outcome | **Verified.** All come from parent-only calculations dated 2026-10-20, two days before any Stage-31 QM. No candidate cation enters them. |
| The frozen Δθ, A_pred, γ and N predictions are independent of the prospective outcomes | **Verified** (hash plus timestamp). They depend on development molecules, which are disjoint from the library by the InChIKey leakage guard. |
| The measured counterfactual A is an independent measurement of what A_pred predicts | **Yes, with one shared input, by construction.** A uses six clamped/relaxed **cation** energies of the candidate itself; A_pred uses none. Both use the candidate's relaxed-neutral Δc: A_pred multiplies it by s_B, and A clamps the cations at c_X = c₀ + Δc. H_A is therefore a test of **slope transfer** (does s_B, measured on the parent, give the candidate's geometric term?), not a test of the geometry prediction. The geometry prediction is tested separately (Δθ observed vs frozen, ≤ 0.031°). |
| The pre-QM prediction also agrees, not only the conditional one | **Yes.** Frozen pre-QM A_pred vs measured A: T01 −16.49 vs −17.18; T03 −9.76 vs −10.05; T02 bracket −8.97…−7.26 contains −7.59. All inside the AGREE band. |
| γ and class predictions were unambiguous | **No.** Two variants were frozen (additive and common-mode). The common-mode variant matched (T01 0.747 vs 0.750; T03 0.433 vs 0.430). The additive variant did not (T01 0.893; T03 0.515, which would have said E1). T03 was declared a boundary case before the data. The manuscript must present T03 as "boundary predicted, E2 observed", not as a predicted E2. |
| The library was not chosen with knowledge of outcomes | **Verified for outcomes.** Selection used development results by design (the hypothesis molecules combine levers measured in development). That is a design prior, not leakage. |

### 3.4 Accuracy of the slope-transfer hypothesis H_A across all determinate counterfactuals

| Molecule | Frame | Δc | A_pred | A measured (B3LYP) | A − A_pred | Relative | Status |
|---|---|---|---|---|---|---|---|
| P5 (dev, Stage 28) | vs M | +0.980° | −5.20 | −5.30 | −0.10 | +2 % | AGREE |
| L21 (dev, Stage 30) | parent | +1.691° | −8.97 | −9.33 | −0.36 | +4 % | AGREE |
| **T01** | parent | +3.140° | −16.65 | −17.18 | −0.53 | +3.2 % | AGREE |
| **T02** | parent | +1.365° | −7.24 | −7.59 | −0.35 | +4.8 % | AGREE |
| **T03** | parent | +1.846° | −9.79 | −10.05 | −0.26 | +2.7 % | AGREE |
| T06 (control) | parent | +0.733° | −3.89 | −3.77 | +0.12 | −3.0 % | indeterminate, not counted |
| Q06 (control, pyrimidine) | parent | +0.0063 Å | −0.92 | −0.96 | −0.04 | +4.8 % | AGREE, not RESOLVED (\|A\| < 1) |

- **Prospective: 3/3 AGREE** (Wilson 95 % lower bound 0.44). **Including development: 5/5** (lower bound 0.57).
- **Systematic bias:** in all five determinate triazine counterfactuals the measured |A| exceeds A_pred by 2–5 %, i.e. the effective slope (−5.45 to −5.56) is steeper than s_B (−5.30). The bias shows no trend with Δc (0.98–3.14°), so it is not obviously parent-ladder curvature. **Hypothesis only:** composition-dependent cation angle stiffness.
- The AGREE band (max(1, 0.25|A_pred|)) is about 5–8 times wider than the observed errors. H_A would still pass at a 10 % band; it would fail at 2 % for T02 and T01.

---

## 4. Success criteria classified by justification (all thresholds and outcomes preserved)

Classes:
- **P** = physical justification (the quantity has a physical meaning that fixes the form of the test);
- **N** = numerical necessity (set by finite differences, convergence or reproducibility);
- **C** = protocol convention (a reasonable choice whose value is not fixed by physics or numerics).

Many criteria mix classes: the *form* is physical while the *value* is conventional. Both are given.

### 4.1 Radical ISR-CDFT (Stage-15 freeze)

| Criterion | Value | Form | Value | Comment |
|---|---|---|---|---|
| FD scales (H, b, W) | 0.003 Å predictive, 0.006 Å check | N | N | Two-scale agreement is reported for every tensor |
| Endpoint closure band | 0.002 eV | P (independent QM certifies the target) | C | 4 % of a ±0.05 eV target; set in Stage 6 |
| PARTIAL band | 0.010 eV | — | C | Reported only, never accepted |
| Orbital assignment margin | 0.1 | N | C | Overlap-based label confidence |
| Stencil overlap / density change | 0.95 / 0.05 | P (same SCF root) | C | The 0.05 density proxy is conservative: 56/56 flagged points in Stage 15 had no second root |
| ⟨S²⟩ change / ceiling | 0.15 / 1.0 | P (same spin state) | C | |
| Connectivity | 0.30 Å bond change / 0.65 Å closest pair | P (fixed topology) | C | |
| Structural envelope | 0.0897 Å RMS / 0.1182 Å atom / 30.5° torsion | C (validated-domain bound) | empirical (largest passing case) | Rejected 4 of 11 closing candidates in Stage 14 |
| ε_num | 10⁻⁶ eV | N | N | Numerical identity of ω_pub |
| Nonlinear convergence / confirmation | 10⁻⁵ eV / 0.002 eV | N | N / C | |
| Pole metrics | — | — | none frozen | Diagnostics only |

### 4.2 Property-general certification (Stages 23, 28)

| Criterion | Value | Form | Value |
|---|---|---|---|
| Targets | Δω ±25 meV; Δgap ±100 meV; Δf⁻ ±0.010 e | C | C |
| Certification band | 8 % of target | P (QM certifies) | C |
| Held-fixed property drift | inside the same band | P | C |
| State continuity (hole identity, stability, root checks) | pass/fail | P | N |
| Admissibility of ISR-2 (perturbation ratio, convexity) | Stage-22/23 values | N (perturbative validity) | C |
| Conditioning refusal | \|cos_K\| > 0.90 | N (ill-conditioned inverse) | C |
| Energy ratio QM/harmonic | [0.5, 2] | N | C |

### 4.3 Composition design (Stage 30 frozen, Stage 31 generalised to σ)

| Criterion | Value | Form | Value | Comment |
|---|---|---|---|---|
| **Target scale τ** | ½ Δδ⁺ = −6.66 kJ/mol (triazine), −3.218 (pyrimidine) | C | C | Δδ⁺ itself inherits the conventional Δf⁻ = +0.010 e through Δc*. τ is therefore a convention two steps removed from physics |
| **V1** ρ ≥ 0.5 | ρ = Δc/Δc* | P (geometry encodes the actuator) | C (majority) | Scale-dependent through Δc* |
| **V2** AGREE | \|A − A_pred\| ≤ max(1, 0.25\|A_pred\|) | P (test of slope transfer) | 1 kJ/mol floor: N/method resolution; 25 %: C | |
| RESOLVED | \|v\| ≥ 1; ≥ 3u_num; PBE0 same sign and ≥ 1; u_meth < \|v\|; states OK | P (method robustness) | 1 kJ/mol: C; 3u_num: N | |
| **V3** N meets τ and RESOLVED | | P (functional effect exists) | C (τ) | |
| **V4** γ = A/N ≥ 0.5, same sign | | P (attribution to geometry) | C (majority) | The decomposition is exact but path-dependent: clamping the actuator first is one of several valid orderings |
| **V5** method agreement | \|N − N_PBE0\| ≤ max(1, 0.25\|N\|), same for A | P | C | |
| **V6** thermal | ΔΔG₂₉₈ same sign and ≥ ½\|N_el\|; sign at 250–400 K; qRRHO | **P** (free energy is the observable-relevant quantity) | C (½, T range) | |
| **V7** robustness | states OK; Hessian-verified minima (no imaginary > 30i); replica ≤ 0.05 kJ/mol; lowest declared conformer | P (stationary points) | N (30i, 0.05) | "Lowest declared conformer" is limited by the declared sampling (Q06, T02) |
| u_num floor | 0.05 kJ/mol | N | N | Replicas measured 0.001–0.003 |
| Clamp tolerance | 0.01° / 10⁻⁴ Å | N | N | Achieved ≤ 2.2×10⁻⁴° |
| Same-structure test | 2×10⁻³ Å, 0.05 kJ/mol | N | N | Fixes the A4 population defect |
| Tier-1 L_E tie-break window | 3 kJ/mol | C (efficiency) | C | Validated 12/12 on Stage-30 pairs |
| **Neutral rotamer-family window** | 10 kJ/mol | C (efficiency) | C | **Demonstrated failure mode:** excluded Q06's cation-relevant anti rotamer (18.6 kJ/mol in the neutral, 13.9 kJ/mol *lower* in N3H⁺) |
| Decomposition consistency (CF neutral strain ≥ −u_num) | at L_E on L_geo geometries | P (a clamp cannot lower the energy) | N | **Level mismatch:** T06 fails by −0.069 kJ/mol at L_E while its L_geo strain is +0.128 |
| Reference gate (G2) | r ≥ 0.5; \|Δδ⁺\| ≥ 3; PBE0 sign; linearity 0.5–2; ≥ 3u_num; symmetry ≤ 0.1 | P/N | C | |
| Gate A (Stage 27) | ±4 kJ/mol vs experimental relative PA/GB | P | C | Experimental uncertainties not retrieved |

**Summary.** The *forms* of V2–V7 and the state checks are physically or numerically motivated. **The magnitudes that decide success — τ, ρ ≥ 0.5, γ ≥ 0.5, the 25 % agreement band and the 8 % certification band — are protocol conventions.** T02 passes V1 by 0.084° and V4 by 0.88 kJ/mol. A slightly different convention would have changed its verdict; T01's would not change. The manuscript should report the continuous quantities (ρ, γ, A − A_pred, N) beside the verdicts and say which thresholds are conventions.

---

## 5. Claims ledger

### 5.1 Predictive accuracy

| Claim | Status | Evidence |
|---|---|---|
| ISR-1 / ISR-2 realise a prescribed descriptor change within the band when the local model is valid | **SUPPORTED (scope)** | Radicals: Stages 6, 11, 13 (14/14), 17 (5/16 by ISR-2 itself). Closed shell: Stage 23 scalar 8/8; Stage 28 31/36 given a valid setup |
| ISR's own quantities predict the size of its failures before QM | **DEMONSTRATED** | Stage 23 domain A: predicted ISR-1 misses 9.6/11.9 meV vs QM 9.3–9.6/11.7–11.9; Stage 24 subspace curvature within 1 %; coupling penalty 1/(1−cos²) (acrylonitrile ×20) |
| The harmonic actuator model predicts clamp setting, energy and force | **DEMONSTRATED (2 molecules)** | Stage 25: within 1–4 % |
| The parent response coefficient s_B transfers to new compositions (H_A) | **SUPPORTED (one family)** | 3/3 prospective, 5/5 with development, errors 2–5 %, with a consistent sign of bias |
| Additive development increments predict the actuator angle of new triazines | **DEMONSTRATED (5 molecules)** | ≤ 0.031° (T01–T03, T05, T06). Not an ISR prediction: it is empirical additivity |
| ISR predicts whether a candidate is E1 | **NOT SUPPORTED as a standalone claim** | Class predictions depended on the remainder (chemistry) variant; T03 was a declared boundary case |
| An accepted ISR endpoint is the minimum-energy realisation | **NOT SUPPORTED** | Stage 15 (137 % excess); Stage 17 (up to 30 %). Upper bound only |

### 5.2 Physical mechanism

| Claim | Status | Evidence |
|---|---|---|
| A certified geometric share γ ≥ 0.5 exists for prospectively designed molecules | **DEMONSTRATED** (T01; T02 for the kept conformer pair) | Release 3, all V1–V7 |
| The geometric term in T01/T02/T03 is the ISR-specified actuator's effect | **SUPPORTED (decomposition-defined)** | A from same-composition clamps. The attribution is exact for the chosen decomposition order; other orderings were not computed |
| The basicity effect is transmitted through f⁻ (the ISR descriptor) | **NOT SUPPORTED** | Stage 27 post hoc: cation angle preferences explain s_B (−5.63 harmonic vs −5.30); f⁻ gave the sign only |
| The ipso-angle and annulation levers are new chemistry | **NOT SUPPORTED** (classical: Domenicano 1983; Mills–Nixon) | Stage 30 novelty assessment |
| Cancellation between geometry and chemistry is systematic | **PARTIAL** | Pyrimidine alkyl members: remainder +1.7 to +6.0 opposes A_pred; triazine: remainder cooperative (−5.5 to −13.3) in T01–T03. Class-dependent; n small |

### 5.3 Novelty

| Claim | Status |
|---|---|
| Hessian-metric pseudoinverse, Taylor/KKT, SQP | **Not novel** (textbook) |
| Inverse design as a goal; composition-space gradient design; alchemical design | **Not novel** (Kuhn–Beratan 1996; Wang 2006; von Lilienfeld 2005; Shiraogawa 2023) |
| Forward strain → conceptual-DFT reactivity with forces | **Not novel** (Bettens et al. 2020; COGEF) |
| Distortion/interaction-type decomposition | **Not novel** (Bickelhaupt & Houk 2017) |
| C1 one certified inverse formulation across open-shell, closed-shell and atom-condensed descriptors | **Defensible**, pilot to cohort scale (Stages 20–28) |
| C2 pre-QM prediction of strain, cross-talk, coupling penalty and failure | **Defensible** |
| C4 inverse actuator map (descriptor change → minimum-strain clamp, force, retention) | **Defensible** (2 molecules) |
| A closed, falsifiable chain specification → actuator → composition → certified mechanistic attribution, validated prospectively | **Defensible as demonstrated once** (T01, T02 in one family). The Stage-30 novelty criterion also requires a yield advantage, which is **not demonstrated** |

### 5.4 Molecular design

| Claim | Status |
|---|---|
| Prospectively designed molecules achieve the functional target by geometry (E1) | **DEMONSTRATED**: 2 of 4 Group-1 hypothesis/open molecules (T01, T02); 0 of 3 Group-2 hypothesis molecules |
| Controls behave (no E1 in a negative control) | **DEMONSTRATED**: 0/5 (T05, T06, Q04, Q05, Q06) |
| The designed molecules are synthetically realisable | **UNTESTED**: T01 class (iv), no PubChem record for T01–T04/T06 |
| The gas-phase N2/N1 protonation switch corresponds to an experimental observable | **UNTESTED**: the parent alkylates at N1 experimentally (Šlachtová 2023), while the computed Fukui order is N2 > N1 |
| ISR-guided acquisition finds E1 molecules more cheaply than chemistry-only acquisition | **NOT SUPPORTED** at pilot scale: Stage 30 replay favoured chemistry-only; Stage 31 replay is descriptive (n = 6); ISR is slowest to the first hit because it pays guidance up front |

### 5.5 Transferability

| Claim | Status |
|---|---|
| Across descriptor classes (ω, η, gap, IP, f⁻) | **SUPPORTED** at 2–6 molecules per class; independent cohort 31/48 |
| Across molecules within the radical domain | **SUPPORTED (≤ 9 atoms for ISR-2)**; Tier-1 compliance to 24 atoms (103 radicals) without ISR-2 validation |
| Population-level stability of compliance statistics | **NOT SUPPORTED** (frozen verdict NOT SUFFICIENT) |
| Across scaffold families for composition design | **NOT DEMONSTRATED**: pyrimidine has a functional actuator, but no candidate met the target |
| Across levels of theory | **PARTIAL**: PBE0 single-point checks only (Stage 28 5/6 inside band; Stage 31 A within 0.17 kJ/mol). No other basis, no correlated wavefunction check, no solvent |
| To charged, larger or flexible systems | **PARTIAL / UNTESTED**: conformer handling is the limiting step (Q06, T02) |

### 5.6 Computational efficiency

| Claim | Status |
|---|---|
| ISR is cheaper than conventional constrained optimisation per target | **NOT SUPPORTED**: CCO certified 8/9 vs ISR 7/9 and was cheaper in 6/7 where both certified; break-even 2.6–7.8 targets per molecule |
| The marginal cost of a further target is near zero once K, J (and W) exist | **DEMONSTRATED** (amortisation) |
| Endpoint certification is cheap relative to response construction | **DEMONSTRATED**: 0.1–0.14 % of a W stencil per target |
| Reduced ISR-2 avoids the full curvature tensor | **DEMONSTRATED (1 molecule)**: 1/24–1/46 of full-W cost |
| Certified E1 molecule cost | **MEASURED**: T01 16.9, T02 21.4 alloc core-h each through Tier 3b (plus the family reference, 3.4–4.2) |

---

## 6. Strongest defensible statements, and statements that must not be made

**Defensible.**
1. For a fixed molecule, the energy Hessian turns a prescribed change of an electronic descriptor into a minimum-strain displacement whose cost, cross-talk, coupling penalty and failure mode are predicted before the endpoint calculation; every accepted endpoint is certified by independent QM. Validated across radical and closed-shell descriptors, with failures classified and counted.
2. The displacement can be expressed as one interpretable clamped coordinate whose setting, energy and holding force are predicted within a few per cent (two molecules).
3. In the 1,2,4-triazine family, the response coefficient of that coordinate, measured once on the clamped parent, predicts the geometric contribution to N2/N1 protonation selectivity in new compositions within 2–5 % (3/3 prospective, 5/5 overall).
4. Two prospectively designed triazines (T01; T02 for its kept conformer pair) were certified under frozen criteria to achieve the functional target predominantly through the encoded geometry, while negative controls did not.

**Not to be claimed.**
- Minimum-energy inverse design; general cost superiority; superiority over chemistry-only or random acquisition.
- Generalisation to other scaffold families (pyrimidine gave none).
- That the f⁻ descriptor is the physical mechanism of the basicity change.
- Experimental realisability, solution-phase selectivity, or alkylation regiochemistry.
- A population-weighted geometric share for T02.
- That T03's E2 outcome was predicted unambiguously.
- Any number from the Stage-23 report headline (use the erratum), or the A4 population value (excluded).

---

## 7. Errata and integrity incidents to disclose

| Item | Where recorded | Effect |
|---|---|---|
| Stage-23 report headline "16 full" should be 14 | `stage25/STAGE25_REPORT.md`, `BENCHMARK_LEDGER.csv` | Report text only; evidence files correct |
| Stage-14 absolute 2×10⁻⁴ eV criterion defective; decision C kept | Stage 14/15 amendments | Withdrawn in Stage 15 |
| Stage-29 `INTEGRITY_POST.json` overwritten by a re-run verifier | `stage30/INTEGRITY_NOTE.md` | Not restored; preserved copy kept |
| P4 Amendment-4 population average without dedupe (−15.56) | `stage31/EXCLUSIONS.json` | Excluded from scientific output |
| Release-1 claim that Q06's N "mostly" measured the rotamer penalty | `Q06_SENS_REPORT.md` §4 | Corrected to 32 % |
| Release-1 sleep accounting (3.23 core-h during sleep); `cost.py` SLEEP_RE parser defect | `RELEASE1_SLEEP_ACCOUNTING_CORRECTION.md` | Accounting over-charges only |
| R1-B2 justification used sleep-inflated Q06 timings | `RELEASE1_REPORT.md` §7 | Conservative bound; 6-minute delay only |
| Stage-16 cohort denominators (587 / 487 / 418 vs 417/414 reproduced) | `stage16/COHORT_PROVENANCE.md` | Ruling outstanding |

---

## 8. Remaining uncertainty (quantified where possible)

| Source | Size | Affects |
|---|---|---|
| Method (B3LYP vs PBE0) on A | 0.01–0.17 kJ/mol | V2, H_A |
| Method on N | 0.78 (T01), 0.92 (T02) kJ/mol | V3, γ_PBE0 (T02 0.534) |
| Numerical (replica) | 0.001–0.003 kJ/mol; floor 0.05 | negligible |
| L_E // L_geo level mismatch at small clamps | up to ~0.07 kJ/mol (T06) | decomposition consistency checks |
| Thermal correction | +0.91 (T01), +1.10 (T02) kJ/mol | V6 (passes) |
| Conformer sampling | 13.9 kJ/mol (Q06 N3H⁺); T02 N2H⁺ rotamers 0.58 kJ/mol apart, ~44 % alternative population | γ for T02; Q06 magnitude |
| Basis-set / functional family beyond PBE0 | not measured | everything |
| Solvent, counter-ion, kinetics | not modelled | any experimental connection |
| Gas-phase absolute PA offset | +10–11 kJ/mol vs NIST (constant) | absolute values only |
