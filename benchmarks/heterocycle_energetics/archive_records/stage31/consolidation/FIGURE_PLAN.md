# ISR-CDFT manuscript — figure, table and supplementary plan

Written 2026-10-23, zero QM. Every panel lists its data source and status:
- **[HAVE]**: the numbers exist in a frozen result file.
- **[DERIVE]**: can be computed from stored records with zero QM (a figure script is still needed).
- **[ABSENT]**: not computed. It may appear only as a stated limitation or future hypothesis, never as a result.

Panels that carry prospective evidence are marked **(P)**; development or purposive evidence is marked **(D)**.

## Main figures (six)

### Figure 1 — The inverse structural response problem and its certification loop
- **a.** Schematic: R0, K, J; ISR-1 Q = K⁻¹Jᵀ(JK⁻¹Jᵀ)⁻¹Δ; ISR-2 KKT; electronic, locality and endpoint gates; independent QM certification. [HAVE] `stage15/ISR_CDFT_THEORY_FREEZE.md` §1–9, `stage23/STAGE23_CRITERIA.md`
- **b.** Price and coupling laws: ΔE = Δ²/2κ; coupling amplification 1/(1−cos²_K). Data: Stage-23 scalar vs coupled strains (acrylonitrile 0.087 → 1.73 kcal/mol at cos 0.975). [HAVE] `stage23/run/STAGE23_RESULTS.json`
- **c.** Hydroxymethyl worked example: ISR-1 vs ISR-2 closure across the ±0.02…±0.10 eV sweep. [HAVE] `stage6/TARGET_SWEEP_SUMMARY.md`

### Figure 2 — Radical validation: accuracy, failure classes and energy honesty (D + P)
- **a.** Predicted vs QM-realised Δω for every accepted ISR-2 endpoint (Stages 6, 7, 11, 13, 14, 17), coloured by cohort type. Prospective cohorts (11, 13, 17) are marked. [DERIVE] stage master CSVs
- **b.** Decision-tree outcome flow for Stage 17 (16 paths: 5 accepted, 10 nonlinear, 1 unresolved) and Stages 13–14. [HAVE] `stage17/STAGE17_COMPLETION_REPORT.md`
- **c.** Three failure mechanisms, with the type case for each (azanyl branch crossing; methylaminyl pole; allyl non-locality). [HAVE] Stage 8, 12, 14 reports
- **d.** Energy audit: endpoint excess over the local constrained minimum (Stage 15: 0.007 %…137 %; Stage 17: 0.03 %…30 %). This panel makes the upper-bound claim explicit. [HAVE]
- **e.** Compliance κ_ω across 103 radicals (Tier 1), with the frozen stability verdict NOT SUFFICIENT stated in the panel. [HAVE] `stage16/prospective/response_atlas_a3.csv`, `stability_a3_verdicts.json`

### Figure 3 — One formulation across descriptor classes; independent cohort; conventional baseline (D + P)
- **a.** Outcome matrix: Stage 23 (14/4/6 as executed), Stage 24 recoveries, Stage 28 independent cohort (31/48; 31/36 given a valid setup), with SETUP_INVALID molecules kept in the denominator. [HAVE] `stage25/BENCHMARK_LEDGER.csv`, `stage28/report/STAGE28_RESULTS.json`
- **b.** Pre-QM failure prediction: stored-W prediction vs QM ISR-1 miss (domain A); subspace curvature vs ±Q₁ endpoint curvature. [HAVE] `stage25/figure_data/fig2a_*.csv`, `fig2b_*.csv`
- **c.** η and joint ω/η control, including finite amplitude (Stages 20–22; development radicals, labelled). [HAVE]
- **d.** ISR vs CCO on 9 coupled challenges: certification, strain, cost, break-even. CCO 8/9 vs ISR 7/9. [HAVE] `stage25/BASELINE_COMPARISON.csv`, Stage-28 results

### Figure 4 — From a descriptor target to a physical actuator and a functional property (D)
- **a.** Actuator retention screen and the two demonstrations: triazine ∠N1–N2–C3 ±2.561° → Δf⁻ ±0.010 e; acrylonitrile C=C → Δgap ±100 meV. Predicted vs QM setting, energy and force (1–4 %); release returns R0. [HAVE] `stage25/PHYSICAL_CONTROL_RESULTS.json`, `figure_data/fig4a_*.csv`
- **b.** Functional consequence: clamp ladder of δ(N2−N1) protonation (−13.31 / +13.86 kJ/mol; PBE0 overlay; constrained site reversal). [HAVE] `stage27/run/STAGE27_RESULTS.json`
- **c.** Mechanism inset: the cations' preferred angles (115.1° N1H⁺, 124.8° N2H⁺) reproduce s_B harmonically (−5.63 vs −5.30). It is labelled post hoc, and it states that f⁻ gave the sign, not the magnitude. [HAVE]
- **d.** Gate A experimental calibration (relative PA/GB of three azines). [HAVE]

### Figure 5 — Prospective composition design in the 1,2,4-triazine family (P)
- **a.** Design chain: functional target → actuator → s_B → levers (C3 ipso angle, annulation) → frozen library T01–T06 with roles (hypothesis, open question, geometry control, chemistry control). Freeze timeline (predictions 10:34, freeze 10:46, first QM 11:46). [HAVE] `library/group1/*`, `freeze/*`
- **b.** Predicted vs observed actuator angle (≤ 0.031°), with the note that these predictions come from additive development increments. [HAVE] `run/pilot/RELEASE1_REPORT.json`
- **c.** **H_A**: A_pred vs counterfactual A for P5 (D), L21 (D), T01, T02, T03 (P) on the identity line, with AGREE bands. T06 (indeterminate) and Q06 (unresolved) are shown open and not counted. Inset: the effective slope vs s_B, showing the 2–5 % same-sign bias. [HAVE] `RELEASE2_RESULTS.json`, Stage 28/30 results
- **d.** Decomposition bars N = A + C + R for T01, T02, T03, T06, Q06 at B3LYP and PBE0, with the τ line and the γ = 0.5 line. [HAVE] `RELEASE2_RESULTS.json`, `RELEASE3_RESULTS.json`
- **e.** Certification scorecard V1–V7 for T01 and T02, with margins. T02's thin margins are drawn explicitly (ρ 0.533; γ 0.565 / 0.534 PBE0). [HAVE] `RELEASE3_RESULTS.json`

### Figure 6 — Limits: a second family, conformers and acquisition cost (P)
- **a.** Pyrimidine: the reference gate passes (actuator d(N1···C4); s_B −145.7 kJ mol⁻¹ Å⁻¹), but no candidate meets τ. A_pred vs N for Q01–Q07, with the remainder opposing the lever. [HAVE] `reference/pyrimidine/REFERENCE.json`, `RELEASE1_REPORT.json`
- **b.** Conformer sensitivity: Q06 syn vs anti (13.9 kJ/mol, entirely in C; A stable); the T02 N2H⁺ near-degenerate rotamers and N for every pairing (−12.84…−14.95). [HAVE] `Q06_SENS_RESULTS.json`, `RELEASE3_RESULTS.json`
- **c.** Arms replay: cumulative certified E1 vs cumulative core-h for EXH, ISR, GEOM, CHEM and RAND, using certified E1 (not Tier-2 flags), with the guidance cost included. [DERIVE] (`isr31/arms.py` on the final data, zero QM; it has not been run on certified outcomes). It is labelled descriptive (n = 6) and carries the CHEM post hoc caveat.

## Main tables

| Table | Content | Source |
|---|---|---|
| T1 | Frozen criteria with their classification (physical / numerical / convention) and values | `SCIENTIFIC_AUDIT.md` §4 |
| T2 | Prospective Stage-31 outcomes, all 13 candidates + Q07: role, Δθ predicted/observed, ρ, A_pred, A, N, C, R, γ, class, verdict | `RELEASE1/2/3` results |
| T3 | Claims ledger: demonstrated / supported (scope) / not supported / untested | `SCIENTIFIC_AUDIT.md` §5 |
| T4 | Cost ledger: per stage, per product (certified E1 16.9–21.4 core-h), and the time profile (optimisation 57 %, stability 24 %) | `SOFTWARE_READINESS.md` §7 |

## Supplementary information

| SI | Content | Status |
|---|---|---|
| S1 | Full theory: L1 equations (Stage-15 freeze), property-general L2, actuator theory, decomposition; derivation of r = cos²_{K⁻¹} and of the coupling penalty | [HAVE] |
| S2 | Numerical validation: two-scale FD, D3(BJ) route check, translation invariance, F_num, Multiwfn raw-precision check, spectator rule | [HAVE] |
| S3 | Electronic-state definitions and continuity checks; event classes; root and spin probes | [HAVE] |
| S4 | Radical cohort tables (Stages 7, 11, 13, 14, 15, 17), including every non-accepted path and its route | [HAVE] |
| S5 | Tier-1 atlas (103 radicals), cohort provenance (587 / 487 / 418 / 414) and the outstanding denominator ruling | [HAVE] |
| S6 | Stage 23/24/28 challenge-level table with SETUP_INVALID cases; Stage-23 headline erratum | [HAVE] |
| S7 | Stage-25 actuator screens and force decompositions | [HAVE] |
| S8 | Stage 27 Gate A, ladder, PBE0; Stage 28 Phase A (P5, T6); Stage 30 development screen (19 candidates, 0 E1; L21 E1 with thin margins) | [HAVE] |
| S9 | Stage 31 frozen protocol, libraries, predictions, freeze manifests, amendments (operational vs scientific), approval files | [HAVE] |
| S10 | Unit-level tables for every Stage-31 unit: steps, states, gaps, clamps, conformer labels, timings | [DERIVE] from unit records |
| S11 | Hessian frequencies, thermochemistry 250–400 K, qRRHO (T01, T02, parent) | [HAVE] |
| S12 | Conformer analyses: T01 and T02 rotamer populations (electronic), Q06-SENS, the A4 population defect and its exclusion | [HAVE] |
| S13 | Cost and operations: ledgers, the sleep correction, guards, memory benchmark | [HAVE] |
| S14 | Literature matrix and baseline definitions | `LITERATURE_BASELINE_MATRIX.md` |
| S15 | Reproducibility: environment lock files, equation ↔ code map, family JSON layer, evidence index with hashes | `workflow/` |

## Items that must not appear as results (no data exist)

- Synthesis or measurement of any designed molecule.
- Solution-phase protonation or alkylation selectivity.
- Higher-level (correlated wavefunction or larger basis) verification of T01/T02.
- Ensemble-averaged γ for T02.
- An E1 in a second scaffold family.
- A powered yield comparison between acquisition arms (Stage-31 protocol §6 requires ≥ 10 E1 and 60–120 candidates).
