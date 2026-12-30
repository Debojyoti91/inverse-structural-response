# Stage 23 — predeclared criteria: cross-application validation of ISR-CDFT

Written 2026-10-20, after the zero-QM feasibility audit (`STAGE23_FEASIBILITY_AUDIT.md`), the Application-A draw, the no-QM tests and a water engineering smoke test, and **before any QM on a pilot molecule**. Frozen by `stage23/freeze/FREEZE_SHA256.json`. Numbers here are not changed after pilot results exist; anything prompted by results goes into a dated amendment and a separate table.

## 1. Scope and history protection

- Stages 0–22 are validated history. Every file under `stage0`–`stage22`, `scripts/`, `input/`, `results/`, `failed_runs/` and the top-level `REPORT.md`, `RESULTS.json`, `environment.txt` (270,608 files) was hashed before Stage-23 work (`STAGES_0_22_SNAPSHOT_SHA256.json`) and is re-verified after the pilot. Stage-23 code imports Stage 7–22 functions read-only and writes only under `stage23/`. (Importing Stage 22 points the Stage 20–22 module run paths into `stage23/run/_legacy_writer_guard`; none of their writers is called.)
- Interrupted units are resumed from their checkpoints, never restarted.
- The six molecules are frozen. No molecule is replaced for any reason, including an invalid R0, a failed state definition or a failed endpoint.

## 2. Pilot systems

### 2.1 Application A (open-shell radicals): seeded draw
Pool: the 17 radicals with a stored full two-scale W stencil (Stages 11, 14, 17). Eligibility: E1 not one of the six Stage-18B–22 development radicals B1–B6 (this covers the coupled-solver tuning set B2/B4/B5); E2 a frozen Stage-16 TIER1_VALID input record; E3 complete stencil (all points, Q identical to the frozen modes, α HOMO/LUMO stored); E4 every stencil point SCF-converged and NO_EVENT under the frozen Stage-14 classifier; E5 R0 α frontier spacings ≥ 0.25 eV. Strata: carbon-centred, heteroatom-centred. One radical drawn uniformly per stratum, `numpy.default_rng(20261023)`. 15 of 17 were eligible (2-fluoroethyl-oxidanyl: no Stage-16 record; hydroperoxyl: HOMO spacing 0.155 eV). **Drawn: ethyl (C₂H₅) and cyano(methyl)aminyl (C₂H₃N₂).** Record: `selection/A_SELECTION.json`. These radicals took part in single-property ω ISR in Stages 11–17 but never in coupled-solver development.

### 2.2 Application B (closed-shell conjugated, organic-electronics building blocks): purposive
**trans-1,3-butadiene** (shortest polyene; gap set by bond-length alternation) and **acrylonitrile** (vinyl–cyano acceptor fragment). Rule: the cheapest closed-shell planar conjugated molecules of two different electronic types with no symmetry-required frontier degeneracy (linear and 3-fold-axis molecules excluded). Furan and thiophene were costed and not chosen on cost.

### 2.3 Application C (N-heteroaromatics): purposive
**1,2,4-triazine** (the smallest six-membered azine without a degenerate frontier; 1,3,5-triazine is D₃h with degenerate e′ levels and excluded) and **1H-imidazole** (π-excessive azole, contrasting with the π-deficient azine). Pyridine was excluded a priori because its first two cationic states (n and π) lie within ~0.1 eV experimentally; pyrimidine was costed (+0.8 core-h) and not chosen.

Starting geometries are hand-built planar structures (`inputs/*.xyz`). R0 is obtained by optimisation (section 4.2).

## 3. Property definitions, targets and certification bands

Electronic-structure level for every QM value: B3LYP-D3(BJ)/aug-cc-pVDZ, PySCF grid level 5, conv_tol 1e-10, conv_tol_grad 1e-7, max_cycle 200 (identical to the production settings; test T12). One rule for every band: **band = 8 % of the requested change** of the controlled property (= 2 meV at 25 meV, the Stage 20–22 standard). Each band must also be ≥ 10 × the measured numerical noise F_num of that property (section 4.3).

| App | Controlled property (unit) | Constraint (coupled) | Target Δ | Band (controlled) | Band (constraint) |
|---|---|---|---|---|---|
| A | ω = χ²/2η, energy-ordered α HOMO/LUMO of the UKS doublet (eV; `omega_pub`) | η = ε_LUMO,α − ε_HOMO,α (eV) | ±0.025 eV | 0.002 eV | η: 0 ± 0.002 eV |
| B | E_gap = ε_LUMO − ε_HOMO of the closed-shell RKS singlet, energy-ordered (eV) | vertical IP = E(UKS cation doublet) − E(RKS neutral), same geometry (eV) | ±0.100 eV | 0.008 eV | IP: 0 ± 0.008 eV |
| C | f⁻ₖ = qₖ(N−1) − qₖ(N), Hirshfeld (e) at the reactive atom k | vertical IP as in B (eV) | ±0.010 e | 0.0008 e | IP: 0 ± 0.008 eV |

- **A.** Unchanged Stage 16–22 definitions. The A target is ±25 meV, the amplitude used for this property class in Stages 20–22. A zero-QM preview at the Stage-16 Tier-1 amplitude ±50 meV (audit §5) predicted second-order ISR-1 errors of 15–47 meV and inadmissible ISR-2 solutions for both drawn radicals, i.e. ±50 meV lies outside the validated local domain. That preview is reported as a prediction. It was the reason for adopting ±25 meV rather than ±50 meV; no other number was chosen with model output in view.
- **B.** E_gap is a Kohn–Sham orbital gap. It is not an optical gap and not a transport gap, and no device-level claim is made. IP is ΔSCF. Its gradient is analytic, (∇E_cation − ∇E_neutral) at R0. D3(BJ) cancels exactly in the vertical difference.
- **C.** The cation (N−1) is used, never the anion: the vertical anions of azines/azoles are unbound and an aug-cc-pVDZ N+1 state would be a basis-set artefact. Hirshfeld charges come from Multiwfn (built-in free-atom densities, stock 75×434 grid), the route verified in Stage 18C. They are taken from main function 7→1 as the raw 8-decimal values. The CDFT module prints the same numbers rounded to 4 decimals (test T17: max |Δ| 4.8×10⁻⁵ e over B1–B6), and 4 decimals are too coarse for ±0.003 Å finite differences. **Reactive atom k** = the heavy atom with the largest f⁻ at R0, fixed by its index before any endpoint and never re-identified. Atom order is never changed by any geometry operation. Changing f⁻ₖ is a change of a condensed reactivity descriptor. It is not a demonstrated change of reaction selectivity or binding affinity.

## 4. State definitions, R0 validity and derivatives

### 4.1 Application A
The frozen R0, K, b_ω and modes (Stage 16) are used. b_η, W_ω and W_η come from the stored two-scale stencil (production central-difference formulas). Checks: D1 W_ω reassembles the stored tensor bit-for-bit; D2 stencil b_ω vs frozen b ≤ 1 %; D3 b_η two-scale relative difference ≤ 2 % and |(b₀.₀₀₆ − b₀.₀₀₃)·Q| ≤ 0.2 meV for both rows at all four ISR-1 candidates; D4 no flagged stencil point. QM: one R0 regression single point (ω and η reproduce to 1e-6 eV) plus UKS internal stability.

### 4.2 Applications B and C
1. R0: RKS geomeTRIC optimisation with the project criteria (energy 1e-7, grms 1.5e-4, gmax 2.5e-4, drms 6e-4, dmax 9e-4).
2. State definition at R0. S1: neutral RKS converged, internally stable and stable against RKS→UKS. S2: frontier spacings ε_HOMO − ε_HOMO−1 and ε_LUMO+1 − ε_LUMO ≥ 0.25 eV. S3: cation reference = the lowest converged UKS doublet with ⟨S²⟩ ≤ 0.80 among three starts (minao guess, Koopmans HOMO hole, MOM-held HOMO−1 hole); it must be internally stable. S4: if a state with a different hole orbital is located, it must lie ≥ 0.25 eV above the reference. Hole = the neutral occupied MO most depleted in the cation β density. If any of S1–S4 fails, the result is `SETUP_INVALID` and no challenge runs for that molecule (it is reported, not replaced).
3. Derivatives: Cartesian ±0.003 Å central differences (the Tier-1 step), one checkpoint per point, with continuation guesses from the R0 densities. Each point gets an RKS SCF + analytic gradient, giving the Hessian columns and E_gap. For C, each point also gets the UKS cation and two Multiwfn charge runs, giving f⁻ₖ and an FD IP used as a cross-check. The Hessian is symmetrised and projected (translation/rotation removed, vibrational_analysis algebra; test T05 reproduces stored Tier-1 outputs exactly). Mode-space gradients J = Lᵀ P (g/√m).
4. Checks, all of which must pass for challenges to run: H1 no imaginary frequency; H2 Hessian asymmetry ≤ 1 %; D2 translation invariance |Σₐ gₐ|/|g| ≤ 1 % for every gradient; D3 (C) FD vs analytic mode-space IP gradient ≤ 2 %; D4 stencil continuity (all converged, HOMO/LUMO identity, neutral occupied overlap ≥ 0.95 with R0; for C also cation ⟨S²⟩ ≤ 0.80, same hole with overlap ≥ 0.90, cation occupied overlap ≥ 0.95); F_num: band ≥ 10 × F_num for every property.

### 4.3 Numerical noise F_num (B/C)
F_num is measured at R0. For E_gap: |gap(minao start) − gap(atom-density start)|. For IP: the spread of same-hole cation solutions plus the neutral restart difference. For f⁻: the difference of f⁻ₖ between the two neutral starts. A Multiwfn fine-grid (150×974) run at R0 is a diagnostic of grid sensitivity, never a gate.

### 4.4 Endpoint validation (certification)
- **A** — the Stage-20 validator, unchanged (`eta_core.validate`: 10-point Gate-1 continuation trace, Gate 2, closure ≤ 2 meV, energy rule, UKS internal stability, continuation reproducibility), plus the η constraint (|Δη| ≤ 2 meV) and both-property reproducibility (spread ≤ 0.2 meV over the ≥ 3 endpoint evaluations), as in Stages 21–22.
- **B/C** (CS-G1 path rule). Neutral and cation are each continued R0 → s = 0.5 → s = 1. Between consecutive points: HOMO and LUMO tracked by maximal overlap must be the energy-ordered HOMO/LUMO, with overlap ≥ 0.90 and assignment margin ≥ 0.10; neutral occupied-subspace overlap ≥ 0.95; cation α and β occupied overlap ≥ 0.95; same hole orbital (overlap ≥ 0.90); cation ⟨S²⟩ ≤ 0.80; all SCFs converged. Relative density change > 0.05 is recorded as a diagnostic trigger only, never as a rejection by itself (Stage-16 directive); the root check decides. Root check: fresh minao-guess neutral and cation SCF at the endpoint. A fresh solution lower by > 1e-6 Eh means rejection (lower state). When the roots agree, every property must reproduce within 0.1 × band. Stability: neutral internal + RKS→UKS, cation internal. Closure: every requested row within its band. Energy rule: ΔE_QM > 0 and ΔE_QM/ΔE_harm ∈ [0.5, 2]. Admissibility (section 5) re-checked on the realised geometry.
- Failure categories: STATE (any continuity/stability/root/SCF item), GEOMETRY (Gate 2 / admissibility), ACCURACY (closure or constraint band), ENERGY (energy rule).

## 5. Admissibility, trust region and strain

5.1 **A**: the Stage-14 structural envelope (rms 0.0897 Å, max atom 0.118 Å, dihedral 30.5°), validated for this radical class, plus connectivity and the geometry check.

5.2 **B/C, TR23** (the radical envelope is not transferred; it is reported only as a diagnostic). Connectivity and geometry check, plus:
- max |Δ covalent bond| ≤ 0.05 Å. For a Morse bond with a ≈ 2 Å⁻¹, a|Δr| ≤ 0.1, so the cubic correction to the stretching energy stays ≲ 10 %.
- max |Δ angle| ≤ 5°.
- max |Δ dihedral| and |Δ out-of-plane| ≤ 15°. Torsion and pyramidalisation are where a harmonic model of a conjugated π system fails first; cos 15° = 0.97 keeps π overlap essentially intact.

The post-QM energy rule (section 4.4) is the model-validity check.

5.3 **Feasible fraction** (all applications, Stage-19 rule). If the full candidate is inadmissible, the largest contiguous fraction s ∈ (0, 1] with an admissible candidate is used (grid 20, bisection to 1e-3). A certified result at s < 1 is classified PARTIAL_TRUST_REGION, never as a full success. If s·|Δ| < band, the result is INFEASIBLE_TRUST_REGION.

5.4 **Strain report** (zero QM, never a gate). ΔE_harm in kcal/mol and in units of k_BT at 298 K; class THERMAL (≤ k_BT), LOW (≤ 1 kcal/mol), MODERATE (≤ 5), HIGH (> 5); the maximum per-atom harmonic restoring force −H Δx (nN), i.e. the external force needed to hold the geometry; and the energy share in modes below 200 and 500 cm⁻¹ (soft modes). A strained geometry is reported as a constrained structure, not as a stable molecular design.

## 6. The common solver and the challenge set

- ISR-1: Stage-21 `joint_solution` (m = 1 scalar, m = 2 coupled), unchanged. ISR-2: Stage-22 `isr2` (KKT homotopy from ISR-1), unchanged, including its admissibility checks: converged, reduced Hessian ≥ 0.1 K_min, KKT condition ≤ 1e10, constraint |cos| ≤ 0.90, perturbation ratio ≤ 0.5. Conditioning: Stage-21 labels (|cos_K| ≥ 0.98 ILL_CONDITIONED, i.e. not run; > 0.90 warning). Unit adapter: J/EV, W/EV, targets in native units. This is exact and leaves the minimum-energy solution invariant (tests T01–T04).
- Per molecule: scalar Δ = +δ, −δ; coupled (Δ_controlled = ±δ, Δ_constraint = 0). 24 challenges.
- Route order: ISR-1 first. **ISR-2 only after an ISR-1 QM rejection in category ACCURACY or ENERGY, and only where W exists (Application A).** A STATE rejection does not trigger ISR-2. B/C have no W: computing a full W (2M² points with cation and Multiwfn) is far outside the cap, so an accuracy rejection there is classified `..._ISR2_NOT_AVAILABLE`. For A, the zero-QM ISR-2 model solution is reported for every challenge (prediction only).
- Outcome labels: ISR1_CERTIFIED, ISR2_ONLY_CERTIFIED (each with an optional _PARTIAL_TRUST_REGION suffix), REJECTED_{STATE, GEOMETRY, ACCURACY, ENERGY, ACCURACY_ENERGY}[_ISR2_ALSO_REJECTED (QM) | _ISR2_INADMISSIBLE (pre-QM, Stage-22 checks or trust region) | _ISR2_NOT_AVAILABLE (no W)], ILL_CONDITIONED, INFEASIBLE_TRUST_REGION, NOT_RUN_BUDGET, NOT_RUN_SETUP_INVALID.

## 7. Conventional target-constrained optimisation (CCO)

- Method: SQP in Cartesian coordinates with rigid-body motion projected out. Minimise E_QM subject to P_i(R) = P_i(R0) + Δ_i, using the same QM property definitions as ISR. The QM energy gradient is analytic at every iterate. The Hessian starts from the geomeTRIC model Hessian (Bᵀ H_int B) with damped BFGS updates. The constraint Jacobian starts from the same R0 property gradients as ISR and is updated by Broyden secant steps. Trust: max-atom step ≤ 0.10 Å. Converged when every |c_i| ≤ band_i and the projected Lagrangian gradient has rms ≤ 1.5e-4 and max ≤ 2.5e-4 Eh/bohr (the project R0 optimisation thresholds). Cap: 12 QM iterates. The start is R0.
- Identical certification: the converged geometry is mapped to mode coordinates (mass-weighted Eckart alignment; residual reported) and passed through the same validator and the same admissibility rule as ISR.
- Scope (cost): one CCO per application, on the cheaper molecule of each pair (ethyl, acrylonitrile, imidazole), for the coupled +δ challenge (scalar +δ if the coupled problem is ill-conditioned).
- Known limitation, documented before use (test T15): with curved constraints a secant Jacobian converges on the constraint surface but only approximately to the constrained minimum (+0.7 % energy on the analytic test; +0.17 % on the linear test, where the exact answer is the ISR-1 solution).
- Cost accounting: ISR setup = Hessian + property-gradient stencil (B/C) or 0 new QM (A, reused stencils); ISR marginal = 0 QM per target (candidate generation) + certification. CCO setup = the R0 property gradients (the SCF part of the same stencil, without nuclear gradients; estimated from the measured per-point SCF/gradient split). CCO marginal = its QM iterates + certification. Both are reported; break-even = setup difference / marginal difference.

## 8. Budget and execution

- Hard cap 12.0 additional allocated core-h (wall × allocated threads, summed over processes). Pre-unit rule: a unit runs only if spent + projected ≤ 11.5. A unit not run is labelled NOT_RUN_BUDGET.
- Pre-QM estimate (`COST_ESTIMATE.json`): low 7.7, central 11.7, high 19.1 allocated core-h.
- **Cost gate G-COST** after the acrylonitrile setup (the first pure-RKS stencil). Recalibrate the RKS factor from its measured cost and re-project the remainder. GO if the projected total ≤ 11.5. Otherwise R1: drop the C conventional comparison, then GO if ≤ 11.5. Otherwise STOP_BEFORE_C_SETUPS, report the cost blocker, and run no C QM.
- Order: A setups → acrylonitrile setup → G-COST → butadiene, imidazole, triazine setups → challenges (A and B first, then C; at most four concurrent processes × 4 threads) → CCO.
- Engineering smoke tests on H₂O (not a pilot molecule) are in the ledger as kind `engineering_smoke`, counted in the total.

## 9. What is established by QM vs predicted

QM-established: endpoint values, closures, state/stability checks, QM strain energies and cost. Predictions (labelled as such): zero-QM ISR-2 model solutions, harmonic strain and holding forces, and the ±50 meV preview. Proposed applications (no claim): organic-electronic relevance of gap control; reactivity or selectivity implications of f⁻ changes.
