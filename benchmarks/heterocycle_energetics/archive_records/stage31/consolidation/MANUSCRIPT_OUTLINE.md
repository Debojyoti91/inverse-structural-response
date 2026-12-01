# ISR-CDFT foundational manuscript — evidence-based plan and outline

Written 2026-10-23, zero QM. Companion files: `SCIENTIFIC_AUDIT.md` (claims and provenance), `LITERATURE_BASELINE_MATRIX.md`, `FIGURE_PLAN.md`, `SOFTWARE_READINESS.md`, `workflow/`.

Every statement is tagged:
- **[D]** demonstrated under frozen criteria;
- **[S]** supported within a stated scope;
- **[H]** hypothesis or future work. [H] statements may appear only in the Outlook.

---

## 1. Positioning and venue

- **What the evidence supports:** a rigorous methods paper with one prospective design validation. The evidence chain is method → validation with failures → physical actuator → functional property → prospectively certified designs in one family, with a negative second family.
- **What it does not support:** a flagship "general inverse design" claim. Missing are a second-family success, experiment, higher-level checks and a cost/yield advantage (Stage-25 verdict, still valid).
- **Recommended venue class:** a broad-readership chemistry methods journal (e.g. *Chem. Sci.*, *JACS Au*, *J. Chem. Theory Comput.*). The choice is yours.
- **Alternative:** split into Paper I (L1 + L2: theory, radical and closed-shell validation, CCO comparison) and Paper II (L3: actuator, basicity, prospective design). A single paper is recommended, because the chain is the contribution.

**Working titles.**
1. *Inverse structural response: certified minimum-strain routes from electronic-descriptor targets to molecular geometry and design*
2. *Pricing an electronic property change in strain: inverse structural response theory and prospective validation*

## 2. Central claim (one sentence)

> The energy Hessian of a molecule turns a requested change of an electronic descriptor into a minimum-strain distortion and a physically interpretable actuator coordinate. The same quantities predict the price, cross-talk and failure of that request before any endpoint calculation [D]. Within the 1,2,4-triazine family, the actuator's response coefficient, measured once on the parent, predicts the geometric contribution to site-selective protonation in new compositions, and two prospectively designed molecules were certified to achieve the target predominantly through the encoded geometry [D, one family].

## 3. Abstract skeleton (≈ 200 words; each sentence carries its tag)

1. Problem: forward quantum chemistry maps structure to property; for a given molecule, which distortion buys a requested electronic change, at what price, and when is the request ill-posed? (framing)
2. Method: ISR-CDFT, a Hessian-metric inverse response with second-order and subspace corrections, an actuator map and independent QM certification. [D]
3. Radical validation: accepted endpoints close within 2 meV; failures fall into three classified mechanisms; endpoint energies are upper bounds (excess 0.03–30 % prospectively). [D]
4. Generality: one formulation across ω, η, KS gap, IP and Hirshfeld f⁻; independent cohort 31/48 (86 % given a valid state definition); a seeded conventional optimiser is at least as robust (8/9 vs 7/9). [D]
5. Actuator: a single clamped coordinate realises the target, with setting, energy and force predicted within 1–4 %. [D, 2 molecules]
6. Design: prospective triazines; slope transfer within 2–5 % (3/3); T01 and T02 certified E1; controls behave; the pyrimidine family gives no success. [D/S]
7. Scope sentence: gas phase, one level of theory, no experiment. [limitation]

## 4. Section outline

### 4.1 Introduction
- Forward vs inverse quantum chemistry. Composition-space inverse design (Kuhn–Beratan; LCAP; alchemical; Shiraogawa; QIM) and forward strain–reactivity analysis (COGEF; Bettens 2020; nuclear reactivity indices).
- The gap: a per-molecule, Hessian-priced, certified inverse map from a descriptor change to geometry, with predicted failure, and its use as a design specification.
- Contributions C1, C2, C4 (Stage-25 novelty table) plus the prospective chain. State explicitly what is textbook: the pseudoinverse, KKT and SQP.

### 4.2 Theory (Fig. 1; SI S1)
- L1: κ_ω, ISR-1, ISR-2, generalised tuning modes and poles, sign asymmetry. [D]
- L2: vector J, coupled targets, cross-talk J_other·Q, coupling penalty 1/(1−cos²_K), reduced ISR-2. [D]
- Certification: electronic continuity, structural locality, endpoint QM band. The **upper-bound energy statement** belongs here, not in the discussion. [D]
- Actuator: r = cos²_{K⁻¹}(J, ∇c), minimum-strain setting, constraint force. [D]
- Composition layer: s_B, A_pred = s_B·Δc, exact decomposition N = A + C + R, E1 criteria. Say which thresholds are conventions (Table T1). [D]

### 4.3 Computational methods
- Levels: UKS/B3LYP-D3(BJ)/aug-cc-pVDZ (radicals); RKS L_geo / L_E / L_M (closed shell); FD scales; Multiwfn Hirshfeld (pro-atom provenance from Stage 18C); geomeTRIC criteria; RRHO/qRRHO.
- Pre-registration: hash freezes before QM, amendments recorded separately and never entering primary counts, no replacement of molecules, checkpoint resumption.
- Cost accounting: allocated core-h binding; sleep correction disclosed.

### 4.4 Results I — local inverse response in radicals (Fig. 2)
- Proof of concept and target sweep (hydroxymethyl). [D, n = 1]
- Prospective cohorts: Stage 11 (MAE 4.9 → 3.0 meV; methylaminyl pole), Stage 13 (14/14 raw ISR-2), Stage 17 (5/16 ISR-2 certified; 10 nonlinear; 1 unresolved). [D]
- Failure mechanisms and routing; the energy audit. [D]
- Tier-1 compliance atlas (103 radicals) with the NOT SUFFICIENT stability verdict reported plainly. [D]

### 4.5 Results II — one formulation across descriptor classes (Fig. 3)
- η, joint ω/η, finite amplitude (development radicals; labelled). [D]
- Cross-application pilot (14/4/6 as executed; erratum) and independent cohort (31/48; scalar 18/18 and coupled 13/18 given a valid setup; T1 not met in domain C). [D]
- Pre-QM failure prediction. [D]
- Conventional optimiser comparison: CCO more robust; ISR break-even 2.6–7.8 targets; the CCO was seeded with ISR gradients. [D]

### 4.6 Results III — actuators and a functional property (Fig. 4)
- Two actuator demonstrations; clamp release; Cartesian vs actuator strain 1/r. [D]
- Clamp ladder of site protonation; Gate A; the post hoc cation-angle mechanism (f⁻ gave the sign only). [D]

### 4.7 Results IV — prospective composition design (Fig. 5)
- Development history in brief: P5 (geometric contribution only), the 19-candidate screen (0 E1), L21 (E1, thin). It motivates the levers and is never counted. [D]
- Frozen library and predictions; freeze timeline; leakage guard. [D]
- Geometry transfer (≤ 0.031°; additive, not ISR). [D]
- H_A slope transfer 3/3 prospective, 5/5 overall, with the 2–5 % same-sign bias. [D]
- Certification: T01 E1 with wide margins; T02 E1 for the kept conformer pair, thin margins, ensemble γ unmeasured; T03 E2 (declared boundary case); T04 E2; controls T05/T06/Q04–Q06 not E1 (T06 decomposition indeterminate by a level-mismatch check, reported). [D]

### 4.8 Results V — limits (Fig. 6)
- Pyrimidine: the actuator exists, but chemistry opposes the lever; no target met; cross-family generalisation not demonstrated. [D]
- Conformers: Q06 (13.9 kJ/mol rotamer artefact, in C only), T02 rotamer pairing. [D]
- Acquisition: no yield advantage shown; ISR pays its guidance cost up front; the arms replay is descriptive. [D]

### 4.9 Discussion
- What the Hessian metric buys: price, failure prediction and an interpretable actuator; and what it does not: minimum-energy guarantees, global search, or cheapness for single targets.
- Why the composition result is a slope-transfer law, not a full ISR prediction: s_B measured, Δc from additive levers, f⁻ is not the mechanism.
- Relationship to distortion/interaction analysis and to alchemical design.
- How the criteria conventions affect verdicts (T02 vs T01).

### 4.10 Outlook — hypotheses only [H]
- E1 in a second family; cation-side conformer sampling; larger frozen library (60–120 candidates) for a powered acquisition test; higher-level checks; solvent; an experimentally measurable observable (gas-phase basicity bracketing, or protonation-site NMR) on a realizable molecule; open-shell composition design.

## 5. Mandatory disclosures (in the main text or SI)

- The Stage-23 headline erratum; the Stage-14 withdrawn criterion; the Stage-29 integrity incident; the A4 population exclusion; the Q06 "mostly" correction; the sleep accounting.
- Development vs prospective separation for every number.
- All failed and invalid molecules kept in denominators: Stage 28 SETUP_INVALID; Stage 13 radicals lost to stencil events; Stage 16 INVALID_R0.
- Thresholds that are conventions, and how close T02 came to them.
- The CCO baseline was seeded with ISR gradients; the CHEM prior in Stage 31 was post hoc.
- One level of theory, gas phase; f⁻ vs experimental N1 alkylation.

## 6. Pre-submission work list (all zero-QM unless marked)

| # | Task | Type |
|---|---|---|
| W1 | Figure scripts for Figs. 2a, 5c, 6c and Table T2 from stored records (each script hashed with its outputs) | zero QM |
| W2 | Arms replay on certified E1 outcomes (`isr31/arms.py`), descriptive | zero QM |
| W3 | Re-verify every reference DOI; verify the three entries without DOI | literature |
| W4 | Your ruling on the Stage-16 cohort denominators (587 / 487 / 418) | decision |
| W5 | Decide the venue and whether to split the paper | decision |
| W6 | Assemble the data release (`EVIDENCE_INDEX.json` subset plus geometries) and the code release (vendored frozen core) | packaging |
| W7 | Optional, **new QM, needs your separate approval; not part of the current evidence**: higher-level spot checks of T01/T02 N and A; cation-side rotamer completion for T02 | [H] |

## 7. Language guide

| Use | Avoid |
|---|---|
| "certified", "within the band", "upper bound on the energy cost" | "optimal", "minimum-energy design" |
| "geometric contribution (counterfactual A)", "slope transfer" | "ISR predicted the basicity" |
| "in the 1,2,4-triazine family", "for the kept conformer pair" | "generally", "for designed molecules" |
| "a conventional optimiser seeded with ISR gradients was at least as robust" | "outperforms conventional optimisation" |
| "computational design; no synthesis attempted" | "realisable", "experimentally relevant selectivity" |
