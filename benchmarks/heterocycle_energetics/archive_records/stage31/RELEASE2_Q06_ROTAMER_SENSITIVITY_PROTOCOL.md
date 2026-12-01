# Stage 31 — Q06 anti-methoxy rotamer sensitivity: preregistered protocol (NOT approved, NOT run)

Written 2026-10-22, before any Release-2 QM and before any Q06 Tier-3a result existed. It is hash-frozen in `freeze/FREEZE_SHA256_R2.json`. The unit specs and cost bounds are in `run/release2/Q06_SENSITIVITY_SPEC.json`.

**Status.**
- Prepared only. No calculation in this document may run without your separate approval and a separate budget.
- The Release-2 driver has no path to these units (test S2).
- It does **not** replace, modify or re-label the frozen Q06 result.

## 1. Relation to the frozen analysis

| | Frozen Q06 (primary; Release 1 + Release 2) | Q06-SENS (this protocol; sensitivity only) |
|---|---|---|
| Neutral seeds for cations | syn-OMe only (T1_Q06_s1). The anti rotamer T1_Q06_s2 lies +18.58 kJ/mol (L_geo), outside the frozen 10 kJ/mol window | adds the anti-OMe seed T1_Q06_s2 (an existing Release-1 unit; no new Tier-1 QM) |
| Kept neutral, Δc, ρ, A_pred | T1_Q06_s1; Δc +0.0063 Å, ρ 0.145, A_pred −0.91 | unchanged (s1 is the global neutral minimum) |
| Counts, H_A tallies, specificity reading, outcome tables | yes | **never**. Reported in a separate, labelled table |
| Status in the report | primary, with the CONFORMER_SAMPLING_INCOMPLETE flag | "Q06-SENS (preregistered sensitivity)" |

## 2. Question

Does the frozen Q06 N (+43.56 kJ/mol) and its Tier-3a decomposition mainly measure:
- the syn-OMe rotamer penalty at the protonated N3 (methyl eclipsed with N3–H), or
- the N3-versus-N1 site basicity?

## 3. Units

**Stage S1** (always, if approved). Two cations, each seeded from T1_Q06_s2:

| uid | Site | Spec |
|---|---|---|
| T2S_Q06_N3_s2 | N3 (target) | identical to the frozen `T2_Q06_N3_s1` spec (opt_full, L_geo stability, L_E) except uid, seed and the provenance tag |
| T2S_Q06_N1_s2 | N1 (other) | the same, for `T2_Q06_N1_s1` |

**Stage S2** (conditional, decided by a rule fixed now).
- **Trigger.** For each site, the sensitivity kept cation is the lowest L_E distinct minimum over {frozen T2_Q06_<site>_s1, T2S_Q06_<site>_s2}, using the frozen `certify.distinct_minima`. S2 runs only if the anti-seeded unit is the kept cation at one or both sites.
- **Units.** The frozen `Campaign.t3c_specs` logic is applied to the sensitivity kept cations, with conformer-consistent seeding from s2:
  - SENS_CFN_Q06_s2: the neutral clamped at c0;
  - SENS_CS_Q06_<site>: at c_X = 2.73510 Å, the unchanged kept neutral;
  - SENS_CF_Q06_<site>: at c0.

  This happens only for the site(s) whose kept cation changed. A site whose kept cation is unchanged reuses its frozen Release-2 CS/CF units.
- **Location.** Everything runs in `run/q06_sens/`. Nothing is written to `run/pilot` or `run/release2`.

**Unchanged settings.** QM levels, clamps, actuator d(N1···C4), the family reference (s_B, τ = −3.218, parent δ values), the decomposition, the consistency checks and every criterion.

## 4. Predeclared readings (fixed before any S1/S2 number exists)

1. **N_sens, δ_sens and the Tier-2 class.** These use the frozen rules (τ = −3.218, σ = −1).
2. **Rotamer artefact confirmed** if both hold:
   - the kept N3H⁺ (target) cation switches to the anti family;
   - |N_sens − N_frozen| ≥ 10 kJ/mol.

   Otherwise the reading is **not confirmed**, and the frozen N stands as the best estimate under both seedings.
3. **Decomposition sensitivity** (S2 only). A_sens, C_sens, R_sens and γ_sens are reported with the frozen determinacy checks.
   - A_sens should stay close to the frozen A, because the clamp levels are unchanged.
   - Whether it does is reported as **A-stable** if |A_sens − A_frozen| ≤ max(1, 0.25|A_frozen|) (the frozen band form), otherwise **A-sensitive**.
4. **Specificity.** Q06 is a chemistry negative control.
   - Its specificity reading cannot change, because ρ = 0.145 < 0.5 is fixed by the unchanged neutral, so Q06 can never be E1-eligible.
   - The sensitivity informs the magnitudes of N, C and R only.
5. **Reporting.** Both results are always reported side by side. The more favourable one is never chosen. The frozen result remains primary in every count.

## 5. Cost and proposed budget (for separate approval)

**Bounds** use the Release-2 guard method (`release2.upper_bound`, the same constants as `GUARD_R2.json`):

| Block | Upper bound (core-h) |
|---|---|
| S1 | 0.42 per cation, 0.84 total |
| S2 | CFN 0.58; 0.42 per CS/CF unit |
| Worst case (S1 + two-site S2) | 3.09 |
| Frozen-model central | 1.61 |

**Proposed:** ceiling **4.0**, reservation threshold **3.5**, the same guard and safeguards as Release 2, and a separate ledger.
