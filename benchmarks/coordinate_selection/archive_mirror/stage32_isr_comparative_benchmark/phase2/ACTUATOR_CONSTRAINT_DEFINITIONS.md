# Frozen actuator and coordinate definitions

Every candidate is a **distance-clamped** intervention. At the frozen displaced distance, optimize the neutral at the reference electronic-structure level while all other nuclear coordinates relax. This is neither a distance-only Cartesian displacement nor an unconstrained electronic-target optimization. Atom labels are one-based; the machine reference bond graph uses explicitly identified zero-based indices.

| Parent | Label | Atoms | Coordinate | Change for +25 meV IP (Å) | Harmonic deformation (kcal/mol) |
|---|---|---|---|---:|---:|
| Acrolein | ISR | C1,C3 | Nonbonded separation across the chain angle | +.057532569 | .373286052 |
| Acrolein | GRADIENT | C2,C3 | Central single bond | +.037692682 | .470917629 |
| Acrolein | CHEMISTRY | C3,O4 | Carbonyl bond | -.047068053 | 1.935522063 |
| Acrolein | CONTROL | C1,O4 | Terminal heavy-atom separation | +.099327176 | 1.417786707 |
| Vinylacetylene | ISR | C1,C2 | Alkene bond | -.009588509 | .060345217 |
| Vinylacetylene | GRADIENT | C2,C3 | Central single bond | +.014454974 | .087864092 |
| Vinylacetylene | CHEMISTRY | C3,C4 | Triple bond | -.011322857 | .153514275 |
| Vinylacetylene | CONTROL | C1,C3 | Nonbonded chain separation | +.064732925 | .524700074 |

For -25 meV, reverse each setting change. The positive reference distances and both absolute clamp values are frozen at full precision in `FROZEN_PREDICTIONS.csv`; do not construct execution settings from the rounded table. Positive IP target does not always mean positive distance change. The harmonic energies are symmetric in sign; the separately recorded residual-reference-force correction changes sign.

## Normalization and transformations

Let q be normal-mode amplitude in bohr×amu^½, N the archived Cartesian mode map, and K the neutral harmonic energy Hessian in that basis. Cartesian coordinates in Å are R0+0.52917721092 Nq. The nominal archived masses give Nᵀmass N=I; they do not give NᵀN=I.

For c=|R_i-R_j| in bohr, the Cartesian Wilson row has opposite unit vectors on the two atoms. Set b=Nᵀ∇c. With J=J_IP in eV per amplitude and d the signed target in eV:

\[
C_b=b^TK^{-1}b,\quad v_b=J^TK^{-1}b,\quad
\Delta c_*=d C_b/v_b,\quad q_b=d K^{-1}b/v_b.
\]

Convert Δc* to Å once using the stated bohr conversion. Every selector's chosen coordinate receives this identical calibration and delivery procedure. Expected first-order response is Jᵀq_b=d; expected harmonic energy is ½q_bᵀKq_b. These are model statements, not observed independent target attainment. The actual finite-distance constraint is c(R)=c(R0)+Δc*, not bᵀq=d under a nonlinear geometry.

The original reference has 18 active vibrational degrees of freedom. At a fixed displaced scalar distance there are 17 remaining internal relaxation directions. Rigid translations/rotations are gauge freedoms, not physical restraints. No angle, torsion, plane or other bond is held fixed; planarity/local-basin checks are acceptance gates applied after relaxation. Cation nuclei are fixed identically to the resulting neutral geometry for the IP calculation.

## Conditions that must remain distinct

| Condition | Allowed motion | Used here? |
|---|---|---|
| ANGLE-ONLY /distance-only | One specified independent internal coordinate varies, all other independent internals fixed; needs a complete kinematic definition | No |
| ANGLE-CLAMPED /distance-clamped | One coordinate is held at its displaced value, all other permitted coordinates minimize neutral energy | Yes, distances only |
| RESTRICTED SUBSPACE | A fixed, explicit multidimensional displacement basis varies, its complement fixed | No new such QM study |
| FULL RESPONSE | All 18 active coordinates can respond to an electronic-property constraint | Harmonic equivalence/context only, not the candidate clamp validation |
| Coordinate held at R0 while others respond | One motion is forbidden while an electronic constraint is imposed | No |

The broader Phase-I screen contains angles, but the frozen validation panel does not. No selected distance is described as an angle-only intervention merely because its harmonic deformation bends an angle. The nonbonded restraints do not imply new bonds, demonstrated laboratory actuation or a synthetic implementation.

## Common feasibility requirements

Use the fixed reference connectivity, atom order and conformer. Require actual clamp error ≤1e-4 Å, aligned maximum atomic displacement ≤.15 Å, no bond change above .05 Å, no reference-bond angle change above 5°, no pair closer than .65 Å, and unchanged connectivity under the fixed 1.25×covalent-radius rule. Defined acrolein backbone torsion must stay within 15°; the nearly collinear vinylacetylene backbone torsion is undefined as a reliable coordinate and is not fabricated. Bond angles and best-fit plane RMS≤.10 Å provide its explicit bending/planarity guards.

These .05 Å/5°/15° locality limits reuse the original property-general trust-region convention in `stage23/scripts/s23_core.py`. They replace Phase I's permissive .30 Å bond-change guard for the new protocol, before any new outcome. Both selectors receive the same bounds. Electronic-state validity and target closure are additional requirements. A converged held geometry is not a proved unconstrained or constrained vibrational minimum; no new endpoint Hessian is part of this study.
