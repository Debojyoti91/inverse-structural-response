# Stage 27 report: strain-controlled site basicity (primary); optical backup not triggered

2026-10-20. All numbers come from `run/STAGE27_RESULTS.json`, written by `s27_report.py` from the unit records, `GATE_A.json` and `STAGE_B.json`. Classifications are those of `s27_gates.py` under `STAGE27_CRITERIA.md` (frozen 19:54) and Amendment 1 (20:14, cost-only, written before any triazine data). Stages 0–26 and `decision_post26/` were verified unchanged after the run.

**Central question.** Can ISR-prescribed structural strain quantitatively control an independently calculated thermodynamic property (site-resolved protonation energetics)?

**Answer.** Yes, for the prescribed deformation itself. Within the constrained protonation cycle on 1,2,4-triazine, the ISR actuator (∠N1–N2–C3 ± 2.56°, prescribed in Stage 25 to move f⁻(N2) by ±0.010 e):
- shifts the N2/N1 relative protonation energy by **−13.3 / +13.9 kJ/mol**;
- reverses the preferred site of the constrained cycle at θ₋;
- is linear (ratio 0.96);
- agrees with PBE0 to ≤ 0.13 kJ/mol;
- has the sign that the Fukui descriptor predicted.

All six site-pair effects are RESOLVED.

Three limits keep this short of a molecular demonstration:
1. a post-hoc analysis shows the effect is mostly the cations' own preferred angles at the clamped site, not an effect transmitted through the descriptor;
2. no real scaffold was tested, because Stage C was dropped by the budget;
3. the constrained numbers are electronic energies only.

## 1. Stage A: experimental calibration (Gate A: PASS)

B3LYP-D3(BJ)/aug-cc-pVDZ energies at B3LYP-D3(BJ)/def2-SVP geometries with RRHO thermochemistry (unscaled frequencies, 298.15 K, 1 atm). Like-for-like quantities only. Values in kJ/mol.

| Difference | Calc PA₂₉₈ | Exp PA | Calc GB₂₉₈ | Exp GB | Window | Result |
|---|---|---|---|---|---|---|
| cyclopentenopyridine − tetrahydroquinoline | −9.53 | −8.5 | −9.32 | −8.5 | ±4.0, < 0 | pass |
| cyclopentenopyridine − 2,3-lutidine | −1.50 | −1.4 | −1.78 | −1.4 | ±4.0 | pass |

**Absolute values (reported, not gated).** Every calculated PA and GB is 10.1–11.2 kJ/mol above the NIST value. The offset is nearly constant, so it cancels in the relative quantities.

**Electronic differences (labelled, never compared with experiment).** −9.78 and −1.68.

**State checks.** All six species pass:
- converged, internally stable and RKS→UKS stable;
- HOMO–LUMO gap ≥ 1 eV;
- no imaginary frequencies;
- the proton stays on N.

**Conformers and ring shapes.**
- Lutidine: the two methyl starts are degenerate (0.001 kJ/mol).
- Lutidinium: the two starts differ by 8.9 kJ/mol, and the lower one is kept.
- The cyclopentene envelope keeps its shape on protonation.
- The tetrahydroquinoline half-chair turns into its mirror image on protonation: same shape type, opposite face.

**Symmetry number.** All species are Cs or C1, so σ = 1 is correct and no rotational-symmetry correction is missing.

**Gap.** The Hunter–Lias experimental uncertainties could not be retrieved, so the ±4 kJ/mol window is not compared with stated experimental error bars.

## 2. Stage B: the ISR-prescribed deformation of 1,2,4-triazine

**Clamps.**
- θ₀ = 118.415° (relaxed parent at L_geo).
- θ₊ = 120.976° and θ₋ = 115.854°, i.e. θ₀ ± 2.56143°. These were declared prospectively and are unchanged.
- Every constrained species meets its target within 2 × 10⁻⁴°.

**Cycle.** Neutral and cations carry the same single constraint; everything else, including the proton, relaxes.

**Checks.** All 16 triazine species pass the state and mapping checks. N–H distances are 1.026–1.029 Å, and the nearest other heavy atom is at least 1.97 Å away.

### 2.1 Site differences δE_el(i − j) = E(BH⁺_i) − E(BH⁺_j) (kJ/mol; negative means i is more basic)

| Pair | θ₀ (self-clamped) | θ₊ | θ₋ | Relaxed parent (unconstrained) |
|---|---|---|---|---|
| N2 − N1 | −3.44 | −16.75 | **+10.42** | −11.07 |
| N4 − N1 | +29.79 | +23.84 | +35.69 | +33.16 |
| N2 − N4 | −33.23 | −40.59 | −25.27 | −44.23 |

At θ₋ the constrained cycle prefers N1 over N2, a site reversal relative to θ₀. A reversal was not required: correction 7 counts a resolved shift as informative either way.

### 2.2 Strain effect Δδ = δ(clamp) − δ(θ₀) and the claim rule

| Pair | Δδ⁺ B3LYP | Δδ⁺ PBE0 | Δδ⁻ B3LYP | Δδ⁻ PBE0 | u_meth, largest | Class |
|---|---|---|---|---|---|---|
| N2 − N1 | −13.31 | −13.41 | +13.86 | +13.95 | 0.11 | RESOLVED (both clamps) |
| N4 − N1 | −5.95 | −5.92 | +5.90 | +5.87 | 0.03 | RESOLVED (both clamps) |
| N2 − N4 | −7.36 | −7.49 | +7.96 | +8.08 | 0.13 | RESOLVED (both clamps) |

**Numerical uncertainty.**
- The seeded ±0.05 Å replica of N2H⁺ reproduces the energy to 0.001 kJ/mol and the interatomic distances to 6 × 10⁻⁵ Å.
- u_num therefore takes the 0.05 kJ/mol floor. The 3·u_num bar is 0.15 kJ/mol, so every effect clears it by more than 30×.

**Quantitative-control metrics.**

| Pair | Linearity Δδ⁺/(−Δδ⁻) | s_B (kJ/mol/deg), B3LYP | s_B, PBE0 |
|---|---|---|---|
| N2 − N1 | 0.96 | −5.30 | −5.34 |
| N4 − N1 | 1.01 | −2.31 | −2.30 |
| N2 − N4 | 0.93 | −2.99 | −3.04 |

All three are linear within 0.75–1.33.

**Descriptor test (frozen prediction).** The prediction was Δδ⁺(N2−N1) < 0 and Δδ⁻(N2−N1) > 0. Both hold: **consistent**.

**Empirical transfer coefficient.** −774 kJ/mol per e of f⁻(N2)−f⁻(N1) change. This is fitted after the fact; no magnitude was predicted.

**Constrained single-site PA_el shifts** (kJ/mol, θ₊ / θ₋):

| Site | θ₊ | θ₋ |
|---|---|---|
| N1 | −4.38 | +4.55 |
| N2 | +8.93 | −9.31 |
| N4 | +1.57 | −1.35 |

Neutral clamp penalty: 1.83 (θ₊) and 1.34 (θ₋) kJ/mol. The mean, 1.59, matches the Stage-25 harmonic actuator estimate of ½·k_act·Δθ² = 1.59 kJ/mol.

### 2.3 Relaxed parent thermochemistry (separate from the constrained numbers)

| Pair | δE_el | δE_el PBE0 | δH₂₉₈ | δG₂₉₈ |
|---|---|---|---|---|
| N2 − N1 | −11.07 | −11.52 | −11.23 | −11.48 |
| N4 − N1 | +33.16 | +34.36 | +31.08 | +30.48 |
| N2 − N4 | −44.23 | −45.88 | −42.31 | −41.97 |

**Absolute values.** PA₂₉₈ (N1/N2/N4) = 860.7 / 872.0 / 829.6; GB₂₉₈ = 828.5 / 840.0 / 798.1 kJ/mol.

**Thermal corrections to the relaxed site differences.**
- N2 − N1: 0.2–0.4 kJ/mol.
- Pairs involving N4: up to 2.7 kJ/mol.

### 2.4 Site orders, reported independently (correction 2)

| Criterion | Order |
|---|---|
| Relaxed protonation (PA_el, PA₂₉₈, GB₂₉₈) | N2 > N1 > N4 |
| Hirshfeld f⁻ (parent, Stage 23: 0.193 / 0.186 / 0.149) | N2 > N1 > N4 |
| Experimental alkylation (Šlachtová et al. 2023; substituted triazines, solution, kinetic) | N1 |
| Methyl-cation affinity | not run (reduction R1) |

The gas-phase protonation and Fukui orders agree with each other and disagree with the experimental alkylation site. That disagreement is kept as a result. It is not a like-for-like comparison: different electrophile, solution versus gas phase, kinetic versus thermodynamic control, and substituted versus parent triazine.

## 3. Mechanism (post hoc; not predeclared and no classification depends on it)

The relaxed cations have very different angles at the clamped site:

| Species | N1–N2–C3 (deg) |
|---|---|
| neutral | 118.4 |
| N1H⁺ | 115.1 |
| N2H⁺ | 124.8 |
| N4H⁺ | 119.9 |

This matches the familiar ipso-angle widening at a protonated azine nitrogen.

**Harmonic test.** The θ₀ self-clamp penalties give each cation an effective stiffness:
- N1H⁺: 0.64 kJ/mol/deg² (0.80 Eh/rad²);
- N2H⁺: 0.55 kJ/mol/deg² (0.69 Eh/rad²).

With those stiffnesses and each cation's own preferred angle, a harmonic model using **θ₀ data only** predicts:

| Pair | Predicted s_B (kJ/mol/deg) | Measured s_B |
|---|---|---|
| N2 − N1 | −5.66 | −5.30 |
| N4 − N1 | −2.43 | −2.31 |
| N2 − N4 | −3.23 | −2.99 |

The N4 stiffness is poorly determined: Δθ is only 1.4°.

**Same picture in the relaxed-vs-clamped difference.** Clamping the cations at the neutral's angle already shrinks the relaxed N2 − N1 preference from −11.07 to −3.44 kJ/mol.

**Consequence.** The thermodynamic control is real, large and reproducible, but it is mostly a **local geometric effect**: the clamp penalises or favours each cation according to its own preferred angle. The ISR contribution is:
- choosing the actuator coordinate and its amplitude;
- correctly predicting the sign of the site shift.

The magnitude was not predicted by the descriptor. The f⁻ difference and the protonation thermodynamics move together, but the post-hoc analysis does not show that the descriptor causes the energetic change.

## 4. Limitations

1. **Electronic energies only.** The constrained cycle uses electronic energies by design, because constrained points are not stationary. How the thermal corrections change with the clamp was not computed. The relaxed thermal corrections to site differences (≤ 2.7 kJ/mol) are well below the N2 − N1 effect (13–14 kJ/mol) and smaller than the N4 effects (5.9–8.0), but that is a comparison, not a computed bound.
2. **No real scaffold was tested.** Stage C (M, P5, P5s, CF1, T6) and the methyl-cation affinities were removed by the predeclared reductions R1–R4, because the measured costs required them (Amendment 1 projection).
   - The Stage-C prediction was written before any Stage-C QM and stays untested (`run/PREDICTIONS_C.json`): Δδ_C(N2−N1) = s_B × Δθ ≈ −4.9 kJ/mol for the cyclopenta-fused vs counterfactual pair, using the Stage-26 Δθ of 0.930°.
   - Stage 26 found that the real scaffold realises only part of the prescribed angle (ρ = 0.36), and no scaffold cation was computed.
3. **Gas phase only, parent triazine only.** No solvation or counter-ion, and no experiment exists for these constrained species. Stage A calibrates the method against experiment only for pyridine strain-basicity differences.
4. **Thermochemistry treatment.** Harmonic methyl torsions; σ = 1 (correct for these point groups); absolute PA/GB overestimated by about 10–11 kJ/mol.
5. **Amendment 1.** The stability analysis was moved from aug-cc-pVDZ to def2-SVP after the first unit showed it cost 16× the SCF. This was a cost change only.
   - Lutidine and lutidinium have both checks.
   - All other species were checked at def2-SVP, with a converged aug-cc-pVDZ SCF and gap ≥ 1 eV required.
   - The change was made under correction 6 without prior user sign-off and is disclosed here.
6. **Hunter–Lias uncertainties.** Not retrieved (see §1).

## 5. Backup and budget

**Backup triggers.**
- B-T1 (Gate A failed): false.
- B-T2 (nothing resolved): false.
- B-T3 (budget stop before Stage B completed): false.

**The optical backup was therefore not run**, as the approval required.

**Cost** (allocated core-h):

| Part | Cost |
|---|---|
| Stage A species | 5.928 |
| Amendment-1 stability fix (lutidine, lutidinium) | 0.183 |
| Stage B | 1.213 |
| **Total** | **7.324 of 10.0 primary (7.324 of 12.0 combined)** |

- No unit failed, and no QM ran concurrently.
- The Stage-A pyridines were the dominant cost.

**Integrity.** `s27_integrity.py verify` passed for Stages 0–22, 23, 24, 25, and 26 plus `decision_post26` (no changed or missing files). The code hashes match the frozen criteria and the Amendment-1 records.
