# Coordinate physicality audit — the nonbonded C1···C3 actuator

Sources: frozen `phase2/ACTUATOR_CONSTRAINT_DEFINITIONS.md`, `phase3/runs/acrolein_d1_3_*/constraints.txt`, the realized endpoints, `data/INTERNAL_COORDINATE_CHANGES.csv`, `data/MODEL_ONLY_CANDIDATES.csv`.

## 1. Definition (VERIFIED)

- C1···C3 is the Euclidean distance between the terminal vinyl carbon C1 and the carbonyl carbon C3 (reference 2.4513 Å, frozen clamp values 2.39374 / 2.50880 Å).
- In the model, its Wilson row has unit vectors ±e₁₃ on C1 and C3 only. In the experiment it was imposed as a geomeTRIC `$set distance 1 3 <value>` constraint during a full neutral optimization. Only that scalar was held, and all 17 other internal directions relaxed.
- No angle, torsion, plane or other distance was fixed. Planarity and locality were post hoc acceptance gates, and all passed.

## 2. What actually moved (VERIFIED, +25 meV endpoint; −25 meV mirror-image)

| Coordinate | Change | Coordinate | Change |
|---|---:|---|---:|
| ∠C1–C2–C3 | **+3.28°** | r(C2–C3) | +0.0148 Å |
| ∠C3–C2–H8 | −1.85° | r(C1=C2) | +0.0065 Å |
| ∠C1–C2–H8 | −1.43° | ∠C2–C3–O4 | −0.68° |
| ∠C2–C1–H7 | −0.49° | ∠C2–C3–H5 | +0.43° |
| C1···O4 | +0.0395 Å | r(C3=O4) | <0.003 Å |

Maximum aligned atomic displacement is 0.068 Å. The motion is spread over all heavy atoms and over H8 on C2. The predicted displacement matches the realized one (K-cosine 0.997).

**Bonded-coordinate decomposition (VERIFIED, first-order law-of-cosines Jacobian at R0).** With r₁₂ = 1.341 Å, r₂₃ = 1.475 Å and θ = 120.97°, the partial derivatives are ∂d/∂θ = 0.692 Å rad⁻¹, ∂d/∂r₁₂ = 0.857 and ∂d/∂r₂₃ = 0.883. The realized changes give contributions to Δd(C1···C3):

| Source | Contribution | Share |
|---|---:|---:|
| bend, +3.28° | +0.0396 Å | 68% |
| C2–C3 stretch, +0.0148 Å | +0.0130 Å | 22% |
| C1=C2 stretch, +0.0065 Å | +0.0056 Å | 10% |
| Sum (first order) | 0.0583 Å | |
| Actual Δd | 0.0575 Å | |

The C1···C3 clamp is therefore realized as a predominantly in-plane C–C–C bend (about two-thirds), coupled to C2–C3 and C1=C2 stretching and the C2–H8 wag. It is a *collective* bend–stretch coordinate, not a simple bond.

## 3. Is there an equivalent bonded coordinate?

| Bonded candidate (Phase-I screen, model only) | Retention | Gradient score | Harmonic E for 25 meV | Clamp | K-cosine to C1···C3 response |
|---|---:|---:|---:|---|---:|
| angle(C1,C2,C3) | 0.153 | 0.336 | 0.513 kcal/mol | ±4.81° | 0.80 |
| distance(C2,C3) (gradient choice) | 0.167 | 0.356 | 0.471 | ±0.038 Å | 0.42 |
| distance(C1,C3) (ISR choice) | 0.210 | 0.295 | 0.373 | ±0.058 Å | 1 |

The bonded angle clamp ∠C1C2C3 is the closest bonded analogue (K-cosine 0.80). But it is a *different* intervention:
- clamping the angle alone needs 4.8° and 37% more strain;
- it ranks below C2–C3 for ISR and third overall, so in a bonds-plus-angles universe ISR would still choose C2–C3.

The C1···C3 distance does better because it lets the molecule choose the cheapest mixture of bending and stretching. A distance clamp is effectively a pre-optimized collective coordinate. **No QM validation of the angle clamp exists.** Its IP linearity is unknown, and it cannot be inferred from the C1···C3 result.

## 4. Physical realizability (assessment)

- **Mathematically legitimate:** yes. It is a smooth internal coordinate, and the constrained geometry is well defined, converged and locally feasible (bond changes ≤0.015 Å, angle changes ≤3.3°, planarity preserved).
- **Chemically interpretable:** partially, as an enforced in-plane chain bend.
- **Experimentally controllable:** **not supported by any evidence in this project.** No chemical substitution, tether, ring constraint, force probe or environment that imposes this distance has been identified, computed or demonstrated. A mathematical distance clamp is not an actuator in the laboratory sense. The same applies to the C2–C3 clamp, but a bond-length change is at least conventionally associated with substitution or strain effects.
- The archived Stage-25 "actuator" demonstrations used a ring bond angle (triazine) and a C=C bond (acrylonitrile). They are bonded coordinates, and both selectors agreed on them.

## 5. Dependence of the ISR advantage on nonbonded coordinates (VERIFIED)

| Universe | Acrolein ISR / gradient choice | Acrolein outcome | Overall D_S |
|---|---|---|---:|
| Frozen panel (2 bonded + 2 nonbonded) | C1···C3 / C2–C3 | ISR 2/2, gradient 0/2 | +0.50 |
| Bonded distances only (predeclared) | C2–C3 / C2–C3 | both 0/2 | 0.00 |
| Phase-I heavy distances + heavy angles | C1···C3 / C2–C3 | as frozen | +0.50 |
| Bonded heavy distances + heavy angles (no nonbonded) | C2–C3 / C2–C3 (retention 0.167 > angle 0.153) | both fail (C2–C3 validated) | 0.00 |
| All-atom bonded including H angles (Phase II) | H-containing angles preferred | no QM | unknown |

**The acrolein advantage exists only when a nonbonded distance is admissible.** Under every bonded-only universe examined, both selectors make the same choice. In vinylacetylene the disagreement (C1=C2 vs C2–C3) is bonded and survives, but it produced no primary difference.

## 6. Consequences for future design

- A bonded-only universe (bonds, valence angles, proper torsions) must be primary for any claim of practical actuator selection. Nonbonded distances belong in a predeclared sensitivity universe.
- If nonbonded distances are admitted, they must be reported as collective coordinates, with their bonded decomposition, and never described as implementable actuators without separate evidence.
