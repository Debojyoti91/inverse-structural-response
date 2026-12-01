# Stage 27: functional demonstrations (primary: strain-controlled site basicity; conditional backup: optical transfer)

Approved by the user on 2026-10-20, with seven scientific corrections, all of which are built in below. Written before any Stage-27 QM and frozen by sha256 in `freeze/FREEZE_SHA256.json`. Any change after freezing goes into a dated amendment and never alters primary classifications.

**Scope.**
- Stages 0–26 and `decision_post26/` stay unchanged (`freeze/STAGE26_SNAPSHOT_SHA256.json`; `s27_integrity.py verify`).
- The Stage-26 result and its NOT_COMPELLING decision are not revisited.

**Central question.** Can ISR-prescribed structural strain quantitatively control a chemically meaningful, independently calculated thermodynamic property (site-resolved protonation energetics), and not merely another electronic descriptor?

## 1. Levels of theory and thermochemistry (correction 1)

**Geometries and Hessians (L_geo).**
- RKS B3LYP-D3(BJ)/def2-SVP, DFT grid level 4, conv_tol 1e-10, max_cycle 200.
- geomeTRIC with the project criteria: energy 1e-7, grms 1.5e-4, gmax 2.5e-4, drms 6e-4, dmax 9e-4; at most 100 steps.
- Analytic Hessian (PySCF `rks` Hessian, including the D3 term) at L_geo for every **relaxed** species.

**Electronic energies (L_E).**
- RKS B3LYP-D3(BJ)/aug-cc-pVDZ single point at the L_geo geometry, using project settings (grid 5, conv_tol 1e-10).
- `max_memory` is 20,000 MB so every species up to 340 basis functions keeps in-core integrals. This changes no number.
- Internal and RKS→UKS stability analysis at L_E.

**Method check (L_M).** PBE0-D3(BJ)/aug-cc-pVDZ single point at the same geometry.

**Thermochemistry** (relaxed species only).
- Harmonic oscillator, rigid rotor, ideal gas.
- Unscaled L_geo frequencies; T = 298.15 K; P = 101,325 Pa.
- Rotational symmetry numbers as PySCF assigns them, and recorded. Methyl torsions are treated harmonically (a stated limitation).
- H(X) = E_L_E(X) + [H_tot − E]_L_geo(X), and the same for G.
- Free proton: H(H⁺) = 5/2 RT; S(H⁺) from the Sackur–Tetrode equation at the same T and P; stationary-electron convention.
- The absolute PA/GB convention affects only absolute values. Every gate below uses **relative** quantities.

**Quantities (always labelled).**

| Symbol | Definition | Name |
|---|---|---|
| ΔE_el(k) | E(BH⁺_k) − E(B) at L_E | electronic protonation energy at site k |
| PA_el(k) | −ΔE_el(k) | electronic proton affinity |
| PA₂₉₈(k) | −[H(BH⁺_k) − H(B) − H(H⁺)] | proton affinity (298 K enthalpy) |
| GB₂₉₈(k) | −[G(BH⁺_k) − G(B) − G(H⁺)] | gas basicity (298 K Gibbs energy) |
| δX(i−j) | X(BH⁺_i) − X(BH⁺_j), X = E_el, H or G | site difference; negative means site i is more basic |

Experimental PA is compared only with PA₂₉₈ and experimental GB only with GB₂₉₈. Electronic values are never compared with experiment.

**Fallback.** If the Hessian or thermochemistry route fails or is inconsistent (Hessian error, or more than one imaginary frequency above 30i cm⁻¹ in a relaxed species), the affected comparisons are restricted to clearly labelled ΔE_el. The PA/GB gate is then **not evaluated** (it is not passed by substitution), and this is reported.

## 2. Stage A: independent experimental calibration (corrections 1 and 6)

**Bases.**

| Base | Experimental PA (kJ/mol) | Experimental GB (kJ/mol) |
|---|---|---|
| 2,3-lutidine | 958.9 | 927.0 |
| 6,7-dihydro-5H-1-pyrindine (2,3-cyclopentenopyridine) | 957.5 | 925.6 |
| 5,6,7,8-tetrahydroquinoline | 966.0 | 934.1 |

- Source: Hunter & Lias 1998, via NIST WebBook (retrieved 2026-10-20).
- Each base and its N-protonated cation is computed.
- The experimental uncertainties could not be retrieved (the JPCRD reprint was not accessible). This is a stated gap.

**Like-for-like experimental differences.**

| Difference | ΔPA_exp (kJ/mol) | ΔGB_exp (kJ/mol) |
|---|---|---|
| cyclopenteno − tetrahydroquinoline | −8.5 | −8.5 |
| cyclopenteno − lutidine | −1.4 | −1.4 |

**Gate A** (as approved). For **both** PA₂₉₈ and GB₂₉₈ the following must hold:
- the computed cyclopenteno − THQ difference is within ±4.0 kJ/mol of −8.5 **and** negative;
- the computed cyclopenteno − lutidine difference is within ±4.0 kJ/mol of −1.4.

Outcomes:
- If the thermochemistry fallback applied, Gate A = NOT_EVALUABLE. This is treated as a gate failure for the purpose of the stop rule.
- **Gate A failure is the primary's scientific stop condition:** Stages B and C are not run, and the backup trigger B-T1 applies.
- Absolute computed PA/GB versus experiment are reported, but never gated.

## 3. Stage B: the ISR-prescribed deformation of 1,2,4-triazine (corrections 2, 3 and 5)

**Atom mapping.** Atom order N1 N2 C3 N4 C5 C6 H3 H5 H6, as in Stage 23. Sites: N1 = index 0, N2 = 1, N4 = 3. The proton (or methyl C) is attached to the named site in the start geometry. After optimisation it must still be bonded to that site (N–H ≤ 1.10 Å, N–C ≤ 1.60 Å) and nearer to it than to any other heavy atom; otherwise the species is flagged MIGRATED and excluded from site comparisons.

**Clamp values (prospective, correction 5).**
- θ = ∠N1–N2–C3.
- θ₀ = θ of the relaxed parent at L_geo.
- The clamps are θ₊ = θ₀ + 2.56143° and θ₋ = θ₀ − 2.56143°. 2.56143° (0.0447054 rad) is the Stage-25 ISR actuator change for Δf⁻(N2) = ±0.010 e. These values are fixed now and never altered.
- The Stage-25 absolute values (120.7553°, 115.6324° at aug-cc-pVDZ) are reported for comparison only.

**Constrained protonation cycle (correction 3).**
- At clamp value c ∈ {θ₀, θ₊, θ₋}, the neutral B_c and each cation B_cH⁺_k (k = N1, N2, N4) are optimised with the same single constraint θ = c. Every other coordinate relaxes, including the N–H proton.
- Constrained results are electronic only:
  - ΔE_el^c(k) = E(B_cH⁺_k) − E(B_c)
  - δE_el^c(i−j) = E(B_cH⁺_i) − E(B_cH⁺_j)
- No Hessian is computed for them: a constrained point is not stationary.
- Strain effect at clamp c: **Δδ^c(i−j) = δE_el^c(i−j) − δE_el^θ₀(i−j)**. The reference is the **self-clamped** cycle at θ₀ (neutral = relaxed parent; cations clamped at θ₀). Every compared state therefore carries the identical constraint and differs only in the clamp value.
- Also reported: ΔE_el^c(k) − ΔE_el^θ₀(k) for each site (the site's own constrained PA_el shift).

**Fully relaxed parent (separate and labelled).** B and BH⁺_k (k = N1, N2, N4) unconstrained, with Hessians, giving PA₂₉₈, GB₂₉₈ and δ. These are never mixed with constrained numbers.

**Methyl-cation affinity (correction 2).**
- MCA_el and MCA₂₉₈ at N1/N2/N4 of the relaxed parent (CH₃⁺ reference: relaxed, with Hessian).
- **Reported only.** Its agreement with experimental N1 alkylation is not required. Protonation, methylation and Fukui site orders are each reported independently, and any disagreement among them is kept as a result.

**Descriptor prediction (frozen).** Stored Stage-25 data give f⁻(N2) − f⁻(N1) = +0.0247 e at the + clamp, −0.0104 e at the − clamp and +0.0075 e for the parent. If the descriptor carries over, N2 becomes relatively more basic at + and less basic at −:
- Δδ^θ₊(N2−N1) < 0
- Δδ^θ₋(N2−N1) > 0

A violation is reported as a genuine descriptor–thermodynamics disagreement (correction 7), not as a computational failure.

## 4. Uncertainty and the claim rule (corrections 4 and 7)

**Numerical uncertainty u_num.** The parent N2H⁺ cation (relaxed) is re-optimised from a start with every coordinate displaced by a seeded random ±0.05 Å (numpy seed 2026102027). u_num is the larger of 0.05 kJ/mol and |ΔE_L_E| between the two optimisations.

**Method uncertainty.** For each claimed difference, u_meth = |value(B3LYP) − value(PBE0)|.

**A strain effect Δδ^c(i−j) is RESOLVED only if all of the following hold:**
- (i) \|Δδ\| ≥ 1.0 kJ/mol;
- (ii) \|Δδ\| ≥ 3 u_num;
- (iii) the PBE0 value has the same sign and is itself ≥ 1.0 kJ/mol in magnitude;
- (iv) u_meth < \|Δδ(B3LYP)\|;
- (v) every species involved passes the state checks (§6) and the mapping check.

Otherwise it is NOT_RESOLVED. The same rule applies to the Stage-C quantities.

**Informative result (correction 7).** A RESOLVED Δδ for any site pair at either clamp is a substantive outcome, whether or not the preferred site reverses.

**Quantitative-control metrics** (reported for every RESOLVED pair):
- linearity: Δδ^θ₊ / (−Δδ^θ₋), reported as within 0.75–1.33 or outside it;
- strain sensitivity: s_B(i−j) = [Δδ^θ₊ − Δδ^θ₋] / (2 × 2.56143°), in kJ/mol per degree;
- the ratio of s_B to the descriptor change (kJ/mol per e of f⁻ difference), as an empirical transfer coefficient.

## 5. Stage C: does the real scaffold transmit the effect? (prediction frozen before Stage C runs)

**Species.**
- M (5,6-dimethyl), P5 (cyclopenta-fused) and T6 (tetrahydrobenzo-fused): neutral plus N1/N2/N4 cations, relaxed, with Hessians. These give PA₂₉₈, GB₂₉₈ and δ, and the series shows how much the result depends on the chosen reference.
- Constrained pair (same molecule):
  - **P5s**: cations clamped at θ(P5 neutral, L_geo); the neutral is relaxed P5.
  - **CF1**: neutral and cations clamped at θ(M neutral, L_geo).
- **Scaffold strain component:** Δδ_C(i−j) = δE_el(P5s; i−j) − δE_el(CF1; i−j).

**Prediction.**
- Δδ_C,pred = s_B(i−j) × [θ(P5) − θ(M)], with s_B from Stage B. It is written to `run/PREDICTIONS_C.json` (sha256 in the ledger) after Stage B and before any Stage-C QM.
- AGREE if |Δδ_C − Δδ_C,pred| ≤ max(1.0 kJ/mol, 0.25 |Δδ_C,pred|) and the signs agree whenever |pred| ≥ 1.0 kJ/mol.
- RESOLVED as in §4.

**Descriptor cross-check (zero QM).** Stage-26 f⁻ values give Δ[f⁻(N2) − f⁻(N1)] = +0.0067 e (P5 vs CF1) for comparison.

**Structural check.** θ(P5) − θ(M) at L_geo is reported against the Stage-26 aug-cc-pVDZ value of 0.930°. If they differ by more than 0.2°, this is a flagged level dependence; nothing is replaced.

## 6. State, minimum and conformer checks (correction 4)

**State checks.**
- Every species: L_E SCF converged, internally stable, and stable to RKS→UKS.
- Relaxed species: no imaginary frequency above 30i cm⁻¹. One mode between 0 and 30i cm⁻¹ is reported as numerical noise.
- Any failure flags the species, and it is excluded from claims.

**Conformers.**
- Species with methyl rotors (lutidine and its cation; M and its three cations) are optimised from two starts: the built methyl phase and one rotated by 60°. The lower L_geo energy is kept, and both are reported.
- Ring puckers (cyclopentene envelope, cyclohexene half-chair) are compared between neutral and cation by the sign and magnitude of the out-of-plane displacement of the ring CH₂ atoms. A change of pucker family is reported.

## 7. Budget and execution (correction 6)

**Ceilings.**
- Primary ≤ 10.0 allocated core-h. Backup ≤ 2.0. Combined ≤ 12.0.
- Strictly sequential: one QM process at a time, 4 threads.

**Cost control.**
- Each species is a ledgered unit. It starts only if spent + projected ≤ 9.5 (primary) or ≤ 11.5 (combined).
- The projection uses the measured per-component rates (L_geo step, Hessian, L_E SP), recalibrated after every unit.
- **Protocol re-check after the first measured unit** (2,3-lutidine neutral): measured component rates are written to `run/PROTOCOL_RECHECK.json`, and the whole remaining protocol is re-projected.
- If the projection exceeds the ceiling, predeclared reductions are applied in this order until it fits:
  - R1: drop the methyl-cation affinities;
  - R2: drop the PBE0 single points of species that enter no site difference (Stage-A cations and neutrals keep theirs);
  - R3: drop T6;
  - R4: stop after Stage B.

  Each reduction is recorded.

**Order.**
1. Stage A, then Gate A.
2. Stage B: relaxed parent → u_num replica → self-clamp cations → θ₊ set → θ₋ set → MCA.
3. Evaluate Stage B, then write PREDICTIONS_C.
4. Stage C: M → P5 → P5s → CF1 → T6.

## 8. Backup (optical transfer) and its trigger

**Trigger.** The backup runs only if at least one of the following holds:
- B-T1: Gate A fails or is not evaluable;
- B-T2: Stage B produces no RESOLVED Δδ for any site pair at either clamp (not informative);
- B-T3: a budget stop occurs before Stage B is complete.

Otherwise it is not run.

**Design** (as approved; frozen now).
- **Structures (existing, certified):** butadiene Stage-23 R0 and the ISR-1 scalar ± endpoints; acrylonitrile R0 and the Stage-25 full-target clamp ± structures (`stage25/run/demo/acrylonitrile_{p,m}_full`).
- **Observables:**
  - Full linear-response TDDFT (not the Tamm–Dancoff approximation), 10 roots, at B3LYP and CAM-B3LYP/aug-cc-pVDZ. The bright ππ* state is the root with the largest oscillator strength among the first 10.
  - ΔSCF vertical IP, reused from the stored Stage-23/25 records.
- **Transfer ratio:** ΔE(S_bright)/Δgap.
- **Failure criteria:**
  - B1: the bright-state character changes between ± (|transition-density overlap| < 0.9, or a different dominant HOMO→LUMO weight class);
  - B2: the ratio is outside [0.5, 1.5] or of opposite sign;
  - B3: |ΔE| < 10 meV;
  - B4: the two functionals disagree in sign.
- **Ceiling:** 2.0 core-h.

## 9. Outputs

- `run/STAGE27_RESULTS.json`, written by a separate reporting script (`s27_report.py`; selection/QM code and reporting code are kept in separate files).
- `STAGE27_REPORT.md`.
- Integrity verification at the end.
