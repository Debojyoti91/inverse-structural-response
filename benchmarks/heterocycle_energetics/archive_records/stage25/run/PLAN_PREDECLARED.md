# Stage 25 — predeclared QM plan (written before any Stage-25 QM; sha256 in the first ledger line)

## Demonstrator selection rule (Task 2)
Inputs are zero-QM only: the harmonic actuator screen `run/ACTUATOR_SCREEN.json`, using Stage-23 K, modes and gradients.

1. Eligible systems are those whose scalar first-order ISR lies inside its pre-QM-validated accuracy domain at the frozen Stage-23 target. Application A is excluded: the stored W predicted, before any Stage-23 QM, scalar ISR-1 errors of 3.7–9.6 meV against a 2 meV band (Stage-23 audit §5). B and C have no such prediction against them.
2. Primary = the eligible system whose best **single** internal coordinate retains the largest fraction r of the ISR response under clamped relaxation. Ties are broken in favour of angle/torsion/separation actuators over bond-length clamps, because imposed angular strain and distances are what COGEF/EFEI-type mechanical constraints act on.
3. Secondary (contrast) = the best single-coordinate system from a **different** application.

Result:
- **Primary: 1,2,4-triazine, f⁻(N2), clamp = ring angle N1–N2–C3** (vertex at the reactive atom; r = 0.796).
- **Secondary: acrylonitrile, KS gap, clamp = C1=C2 bond length** (r = 0.712).

Both scalar Stage-23 challenges of these molecules were certified, as were all eight B/C scalar challenges, so the choice does not depend on which outcomes were favourable.

## Demonstration protocol (both demonstrators, targets ±Δ as frozen in Stage 23: f⁻ ±0.010 e, gap ±0.100 eV)
- **D1. ISR actuator prediction (zero QM).** The minimum-strain clamp change for the full target, the harmonic ΔE and the constraint force.
- **D2. QM constrained optimisation.** Start at R0; the clamped coordinate is fixed at R0 + c*; every other degree of freedom relaxes (RKS, geomeTRIC `$set`, project convergence criteria).
- **D3. Certification** of the constrained stationary structure with the unchanged Stage-23 validator and bands. Validator geometry = Eckart projection onto the modes; the residual is reported. Direct QM properties at the optimised geometry are reported as well.
- **D4. Forces.** QM gradient at the constrained structure: the generalised constraint force λ = b·g / b·b, its per-atom forces in nN, and the residual |g − λ b|.
- **D5.** Electronic-state stability and root check come from the validator.
- **D6.** Unconstrained relaxation from the + structure: shows whether the response survives without the clamp.
- **D7.** QM gradient at the Stage-23 certified Cartesian ISR-1 structure (scalar +): the holding forces needed without any actuator.
- **D8 (+ only).** Clamp at the Stage-23 ISR-1 coordinate value: QM test of the predicted retention r.

Pass for a demonstration target: the validator certifies closure within the frozen band, with stability, root, energy rule and TR23 admissibility. A miss is reported as a limitation. Neither the coordinate nor the system is replaced.

## Fair comparisons (Task 3), coupled challenges, unchanged Stage-23 CCO interface
For each application, one case where ISR failed and one where ISR succeeded:
- A: ethyl + (existing) and cyano(methyl)aminyl − (new CCO);
- B: acrylonitrile + (existing) and butadiene + (new CCO);
- C: imidazole + (existing CCO; **its missing certification is run now**) and 1,2,4-triazine + (new CCO).

## Budget
Ceiling 6.0 allocated core-h; a unit runs only if spent + projected ≤ 5.5. The estimate below uses measured Stage-23/24 per-step costs at 4 threads.

| Item | Estimate (alloc core-h) |
|---|---|
| triazine demo, 2 targets + D6 + D7 + D8 | ≈ 1.9 |
| acrylonitrile demo, same set | ≈ 0.6 |
| CCO: cyano(methyl)aminyl, butadiene, triazine incl. certification | ≈ 1.4 |
| imidazole CCO certification | ≈ 0.26 |
| **central total** | **≈ 4.2** |
