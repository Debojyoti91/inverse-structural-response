# Stage 25 — Scientific closure and physically constrained demonstration of ISR-CDFT

2026-10-20. Predeclared plan: `run/PLAN_PREDECLARED.md` (sha256 in the first ledger line; written before any Stage-25 QM). New QM: **2.978 allocated / 2.723 CPU core-h** (ceiling 6.0). Stages 0–22 (270,608 files), Stage 23 (2,253) and Stage 24 (407) are verified unchanged (`run/INTEGRITY.json`). Scripts:
- `s25_ledger.py`: Task 1
- `s25_actuator.py`: zero-QM actuator screen
- `s25_qm.py`: Stage-25 QM
- `s25_compare.py`: Task 3
- `s25_assemble.py`: results, figure data, integrity

Figure source data is in `figure_data/`.

## 1. Canonical benchmark record (Task 1) — `BENCHMARK_LEDGER.csv`

**Erratum (mine).** The Stage-23 report headline "16/24 full (14 ISR-1, 2 ISR-2), 4 partial, 4 rejected" is an arithmetic error in the report text. The authoritative evidence (24 `challenge.json` records, i.e. the validator classifications of the executed QM endpoints, also in `stage23/run/CHALLENGES.csv`) gives:

| | Full | Partial | Rejected |
|---|---|---|---|
| **Stage 23 as executed** | **14** (12 ISR-1 + 2 ISR-2) | **4** (ISR-2, admissibility-limited) | **6** |
| A (radicals) | 2 | 4 | 2 (ethyl coupled +, cyano(methyl)aminyl coupled +) |
| B | 6 | 0 | 2 (acrylonitrile coupled ±) |
| C | 6 | 0 | 2 (imidazole coupled ±) |
| **Current status, with Stage-24 recovery** | **16** | 4 | **4** |

- The two later full results are imidazole coupled ± (Stage-24 reduced ISR-2). Their Stage-23 REJECTED outcome is kept in the ledger.
- Stage 24's "four rejections" scope covered the four closed-shell rejections. The two radical rejections had already received ISR-2 in Stage 23 and were not revisited.
- No Stage-23/24 file was changed. The erratum lives in this ledger and report.

## 2. Physically constrained inverse control (Task 2) — `PHYSICAL_CONTROL_RESULTS.json`

**Selection (prospective, zero QM).**
- Harmonic actuator theory: clamping an internal coordinate c and relaxing everything else retains the fraction r = cos²_{K⁻¹}(J, ∇c) of the ISR response. Reaching the full target through c costs ΔE_ISR / r, and the constraint force follows from the same model.
- Screen: all primitive internal coordinates and heavy-atom separations of all six molecules (`run/ACTUATOR_SCREEN.json`).
- Application A was excluded by rule: its scalar ISR-1 lay outside the accuracy domain predicted pre-QM by W.
- **Primary: 1,2,4-triazine**, f⁻ at N2, actuator = ring angle N1–N2–C3 at the reactive nitrogen (r = 0.796).
- **Contrast: acrylonitrile**, KS gap, actuator = C1=C2 bond length (r = 0.712).

**Protocol.** Clamp only the actuator at the ISR-predicted setting and relax every other degree of freedom by QM constrained optimisation (geomeTRIC `$set`, project convergence criteria). Then certify the stationary structure with the unchanged Stage-23 validator and bands, decompose the QM gradient into constraint and residual forces, and release the clamp.

| | Triazine + | Triazine − | Acrylonitrile + | Acrylonitrile − |
|---|---|---|---|---|
| Actuator change (ISR-predicted) | +2.561° (118.19 → 120.76°) | −2.561° | −0.0135 Å (1.3406 → 1.3271) | +0.0135 Å |
| Target | Δf⁻ = +0.010 e | −0.010 e | Δgap = +100 meV | −100 meV |
| QM at the constrained stationary structure | **+0.00987 e** | **−0.01000 e** | **+100.39 meV** | **−99.53 meV** |
| Certified (band) | yes (0.0008 e) | yes | yes (8 meV) | yes |
| ΔE_QM (harmonic prediction) | 0.375 (0.380) kcal/mol | 0.385 (0.380) | 0.125 (0.122) | 0.119 (0.122) |
| Constraint force, QM (predicted) | 0.0265 (0.0271) Eh/rad = 0.116 aJ/rad; 0.87 / 1.51 / 0.87 nN on N1/N2/C3 | 0.0276 Eh/rad | 1.30 nN compression (1.25) | 1.21 nN tension |
| Residual force off the actuator | ≤ 0.005 nN | ≤ 0.005 nN | ≤ 0.0014 nN | ≤ 0.0014 nN |
| Largest other changes | max atom 0.025 Å, bonds ≤ 0.006 Å, planar | same | max atom 0.007 Å, angles ≤ 0.3° | same |
| Cross-talk (unconstrained property) | IP −61 meV, gap −61 meV | IP +44 meV | IP +46 meV | IP −46 meV |
| QM/harmonic energy ratio; states | 0.995; stable; hole = HOMO; roots agree | 1.004 | 1.026 | 0.975 |

- **Retention test (clamp at the Stage-23 ISR-1 coordinate value).** Triazine Δf⁻ = 0.00789 e vs predicted r·Δ = 0.00796 e. Acrylonitrile Δgap = 71.4 meV vs predicted 71.2 meV.
- **Releasing the clamp** (unconstrained relaxation from the + structures) returns both molecules to R0: rmsd 0.0019 / 0.0001 Å, Δf⁻ 1×10⁻⁶ e, Δgap 0.03 meV. The electronic change exists only while the coordinate is held. The clamp is necessary and, at the harmonic level, sufficient.
- **Cartesian ISR structure vs actuator structure.** The Stage-23 certified ISR-1 structures are not stationary under the single clamp. They need off-actuator holding forces of up to 0.65 nN (triazine) and 0.84 nN (acrylonitrile). The actuator route instead finds a constraint-stationary structure that reaches the full target at 1/r times the ISR strain: QM 1.24× and 1.42× vs predicted 1.26× and 1.40×. It does so at the price of more cross-talk. In triazine the IP moves by −61 meV, against −19 meV for the free minimum-strain distortion.
- **What this shows.** A prescribed electronic-descriptor change can be realised as the stationary structure of a molecule in which a single, chemically interpretable internal coordinate is held. The required setting, energetic price and constraint force were all predicted before QM, and each prediction held within 1–4 %. A ring-angle opening of 2.6° at a reactive aza-nitrogen shifts its condensed Fukui index by 0.01 e (about 5 % of f⁻ = 0.193 e) for 0.38 kcal/mol, and is held by ~1.5 nN on the vertex atom.
- **What this does not show.** The clamp is computational. No synthesis, scaffold (ring fusion, bridging, coordination) or mechanical actuation that delivers these settings was designed or demonstrated. A change in f⁻ is not a demonstrated change of electrophilic selectivity, and a change in KS gap is not an optical or device measurement. All values are isolated-molecule B3LYP-D3(BJ)/aug-cc-pVDZ.

## 3. ISR vs conventional constrained optimisation (Task 3) — `BASELINE_COMPARISON.csv`

Six coupled challenges, one ISR failure and one ISR success per application. Targets, R0, property definitions, validator and admissibility are identical for both methods. CCO = the unchanged Stage-23 SQP (model Hessian + BFGS, Broyden constraint Jacobian started from the same R0 property gradients). Costs are allocated core-h.

| Challenge | ISR outcome | CCO outcome (iterates) | ΔE_QM ISR / CCO (kcal/mol) | ISR setup (of which Hessian/curvature) | CCO setup / per-target optimisation | Break-even (targets) |
|---|---|---|---|---|---|---|
| ethyl coupled + | rejected (ISR-1 miss 11.9 meV; ISR-2 inadmissible) | **certified** (8) | (4.19 uncertified) / 2.905 | 0.010 (stored stencils reused) | 0.010 / 0.026 | — (ISR fails) |
| cyano(methyl)aminyl coupled − | **certified** (ISR-2) | **certified** (6) | 0.358 / 0.348 | 0.028 (reused) | 0.028 / 0.058 | 0 (identical setup) |
| acrylonitrile coupled + | rejected (ISR-1); reduced ISR-2 not executable (cos 0.971) | **not converged** in 12 (constraints met, stationarity not; uncertified) | — | 0.380 (+0.343) | 0.254 / 0.132 | — (neither certifies) |
| butadiene coupled + | **certified** (ISR-1) | **certified** (4) | 0.606 / 0.587 | 0.928 (0.379) | 0.549 / 0.085 | 4.5 |
| imidazole coupled + | rejected (ISR-1) → **certified** by reduced ISR-2 (Stage 24) | **certified** (6; certification run in Stage 25) | 0.658 / 0.675 | 1.921 (0.436 + 0.666 curvature) | 1.485 / 0.141 | 7.8 |
| triazine coupled + | **certified** (ISR-1; IP drift −6.8 meV, band 8) | **certified** (6; IP drift 0.04 meV) | 0.304 / 0.297 | 2.723 (0.585) | 2.139 / 0.229 | 2.6 |

Certification costs are the same for both methods: 0.05–0.31 core-h per target.

**Findings.**
1. **Robustness: the conventional optimiser is better for coupled targets.** Full certification: CCO 5/6. ISR 3/6 as first executed, 4/6 including the Stage-24 recovery. Where both succeed, the CCO is also more accurate on the held-fixed property (e.g. triazine IP drift 0.04 vs 6.8 meV), since it converges on QM values.
2. **Energy: ISR-1 is essentially optimal when it is valid.** Its strain is within 2–3 % of the converged CCO minimum. Reduced ISR-2 even came out 2.5 % lower than the secant-Jacobian CCO for imidazole.
3. **Cost: ISR is not cheaper for one target.** Its marginal per-target QM is zero, but it pays for the Hessian (and, where needed, the curvature) up front. Break-even against CCO is 2.6–7.8 targets in the same molecule.
4. **This CCO is not independent of ISR.** It is seeded with ISR's R0 property gradients. A conventional optimiser without them would have to obtain gradients of the gap, IP and f⁻ some other way, for example by finite differences at every iterate.
5. **Where ISR fails, the limiting factor:**
   - ethyl: curvature, with ISR-2 itself non-perturbative/non-convex;
   - acrylonitrile: conditioning (near-collinear gap and IP responses, |cos| 0.975) plus curvature, where CCO also failed to converge;
   - imidazole: curvature of the held-fixed IP, curable by reduced ISR-2;
   - setup cost: limiting only for single targets.

## 4. Novelty (Task 4) — `NOVELTY_ASSESSMENT.md`

Thirteen references were verified by DOI. The inverse-design aim, pseudoinverse/Taylor/SQP mathematics, composition-space and alchemical inverse design, learned property→structure maps, and forward strain→conceptual-DFT analysis with COGEF forces are all precedented. The closest precedent to the Task-2 demonstration is Bettens et al. (Chem. Sci. 2020): angular constraints on 2-butyne, conceptual-DFT reactivity, COGEF forces.

ISR-CDFT adds:
- **C1:** one certified energy-metric inverse formulation across open-shell, closed-shell and atom-condensed descriptors;
- **C2:** pre-QM, quantitative prediction of strain, cross-talk, coupling amplification and failure;
- **C3:** a low-rank curvature correction with conditioning safeguards;
- **C4:** the inverse actuator mapping (prescribed descriptor change → minimum-strain clamp setting, force and retention), now QM-demonstrated on two molecules.

C5 (general cost superiority) is not supported. The published TD3 work is a separate contribution and is not assessed as a failure.

## 5. Verdict

- **Demonstrated.**
  - Six molecules across three chemically distinct applications: all eight closed-shell scalar targets were met by first-order ISR with QM certification.
  - The model's own quantities predicted the outcome before any endpoint calculation: the strain cost, where the method would fail (A: 9.6 meV predicted vs 9.3–9.6 meV measured), and the curvature behind every coupled failure.
  - A 3-D subspace correction recovered one coupled failure at 1/46 of the full-tensor cost.
  - In Stage 25: in two molecules, a single interpretable internal coordinate held at its ISR-predicted value produces a certified, QM-stationary structure with the prescribed descriptor change. The setting, energy and constraint force were predicted to within 1–4 %, and the change disappears when the constraint is released.
- **Enabled (computationally).** A route from "which electronic descriptor change do I want?" to "which coordinate must be strained, by how much, at what energy and force?" (e.g. ≈ 2.6° and ≈ 1.5 nN at a ring nitrogen for Δf⁻ = 0.01 e).
- **Where it fails.** Strongly curved properties (open-shell ω); near-collinear coupled responses (acrylonitrile gap/IP); single-target cost against a seeded conventional optimiser; and coupled robustness, where CCO certified 5/6 against ISR's 3–4/6.
- **Maturity for a flagship Nature manuscript: not yet.**
  - The evidence is a carefully certified **pilot**: 2 molecules per application, 24 benchmark challenges, two actuator demonstrations, one level of theory.
  - Its strongest elements (pre-QM failure prediction and the inverse actuator map) are methodologically solid. However, the conceptual step beyond established inverse design and COGEF/conceptual-DFT mechanochemistry is incremental.
  - Nothing is yet connected to a chemically realised constraint or a measured observable.
  - The current package fits a rigorous methods paper. A flagship claim would need at least:
    - (i) a prospective chemical realisation of a predicted actuator setting, e.g. a computed or synthesised strained/fused scaffold that imposes the angle and reproduces the descriptor change;
    - (ii) a larger, predeclared cohort with statistics;
    - (iii) higher-level electronic-structure checks;
    - (iv) a consequential observable (barrier, regioselectivity or spectrum), not only a descriptor.
