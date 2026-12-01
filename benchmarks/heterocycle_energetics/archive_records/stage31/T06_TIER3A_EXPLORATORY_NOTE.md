# Stage 31 — T06 Tier-3a: basis-level strain discrepancy and exploratory decomposition

Written 2026-10-23 (zero QM), before any Release-3 QM.

**Sources.**
- `run/release2/RELEASE2_RESULTS.json`;
- units `run/pilot/units/T2N_T06` and `run/release2/units/CFN_T06_s1`.

**Classification — frozen and unchanged.**
- The T06 Tier-3a decomposition is **INDETERMINATE** (`RELEASE2_EXECUTION.md` §7; frozen `decomp.consistency`).
- The frozen strain floor (−u_num = −0.05 kJ/mol) is not modified.
- T06 is **not** counted as an H_A (prediction-agreement) success, and it enters no gate, count or verdict.
- Its frozen Tier-3a verdict, NOT_E1 (FAIL) from V1 (ρ 0.286 < 0.5), stands independently of the decomposition.

## 1. The failing check

`cf_neutral_strain_nonneg` requires E(CF neutral) − E(relaxed neutral) ≥ −u_num at L_E. Every other consistency check holds: clamps held, positive clamp costs, and one conformer family per site.

| Quantity | CFN_T06_s1 (clamped at c0 = 118.415°) | T2N_T06 (relaxed, 119.148°) | Difference (kJ/mol) |
|---|---|---|---|
| E, L_geo (B3LYP-D3(BJ)/def2-SVP, the optimisation level) | −511.2601035234 Eh | −511.2601521091 Eh | **+0.128** (positive strain, as expected) |
| E, L_E (B3LYP-D3(BJ)/aug-cc-pVDZ single point on the L_geo geometry) | −511.7005738743 Eh | −511.7005476015 Eh | **−0.069** (below the −0.05 floor) |
| Conformer label | 6@2:syn-1\|8@4:syn-5\|10@5:syn-4 | the same | — |

## 2. Basis

- **The two structures are the same conformer**, 0.733° apart on the actuator angle.
- **At the optimisation level the clamp costs a positive +0.128 kJ/mol.** A harmonic estimate gives k ≈ 0.48 kJ mol⁻¹ deg⁻² for the neutral ring angle.
- **At the larger basis, the clamped geometry is 0.069 kJ/mol lower** than the def2-SVP minimum. This means the aug-cc-pVDZ minimum along this coordinate lies slightly toward c0, or the two single points differ by basis-set effects of a few hundredths of a kJ/mol. Either way, it is a level mismatch inherent to evaluating L_E energies on L_geo geometries at sub-degree displacements. It is not a distinct minimum and not an SCF problem: both units are L_geo-stable, and the L_E gaps are normal.
- **The same check passed with positive L_E strains** wherever the displacement was larger: T01 +1.95 (3.14°), T02 +0.30 (1.36°), T03 +0.56 (1.85°). Q06 also passed, at +0.061 for 0.0063 Å.
- **No PBE0 value is available for the relaxed neutral.** T2N carries no L_M, so the PBE0 strain cannot be formed.
- **The CF-neutral energy does not enter A, C or R.** The decomposition uses only cation energies, so the failed check gates the classification but does not change the numbers below.

## 3. Exploratory decomposition (reported separately; not a formal result)

Parent frame; kJ/mol at L_E.

| Quantity | T06 (exploratory) | Frozen pre-QM prediction |
|---|---|---|
| N (Tier 2) | −15.46 | −14.42 (additive) |
| A_pred (s_B·Δc, certification neutral) | −3.89 | −3.96 |
| A (B3LYP) / A (PBE0) | −3.77 / −3.78 | — |
| A − A_pred | +0.12 (−3.0 %) | — |
| C / R / rest | −15.33 / +3.65 / −11.69 | rest −10.46 |
| γ = A/N | 0.244 | 0.275 |
| Frozen AGREE band | −4.89 to −2.89 | — |

**Informal reading.**
- The chemistry control behaves as designed. Its target-meeting N comes mostly from fixed-actuator chemistry (C), which is the OMe through-space effect. The geometric term is small, and numerically close to its ISR prediction.
- This reading is exploratory only. It does not alter the INDETERMINATE classification, the Group-1 H_A tally (3/3, T01–T03), or any criterion.

**Limitation noted for review.** The check compares L_E energies on L_geo geometries, so it can fail by a few hundredths of a kJ/mol at small clamp displacements for reasons unrelated to chemistry. Any change to that rule would need a separate, prospectively dated amendment. None is made or proposed here.
