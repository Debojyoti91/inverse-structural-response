# Stage 31 — Q06-SENS report: anti-methoxy conformer sensitivity (separately accounted diagnostic)

Written 2026-10-23, zero QM, after the run.

**Label.** Q06-SENS is a preregistered sensitivity analysis. It is **outside every Group-2 classification and count**.
- **The frozen Q06 result (Releases 1–2) is unchanged and remains primary:** N +43.56, APPARENT_OPPOSITE, NOT_E1 (FAIL), Tier-3a decomposition A −0.96 / C +46.04 / R −1.52.
- No frozen file was modified. `run/pilot` and `run/release2` are byte-identical to their snapshots.

**Protocol and rules.**
- `RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md` and `run/release2/Q06_SENSITIVITY_SPEC.json`, frozen in R2.
- Execution rules: `RELEASE3_EXECUTION.md` §6, frozen in R3.

**Data.** `run/q06_sens/Q06_SENS_RESULTS.json`, `S2_DECISION.json` and the unit records. The results file reproduces exactly from the records.

**Conformer labels.**
- syn-OMe (`6@3:syn-2`): the methyl lies toward N3, on the side of C4 next to the target site.
- anti-OMe (`6@3:syn-4`): the methyl lies toward C5.

## 1. Why S2 was triggered

**S1** ran the two preregistered cations from the anti-OMe neutral seed T1_Q06_s2. Both are DONE and state OK, with the proton on the declared N (N–H 1.023 / 1.020 Å).

| Site | Frozen unit (syn seed) | E_L_E (rel.) | S1 unit (anti seed) | E_L_E (rel.) | Lowest distinct minimum |
|---|---|---|---|---|---|
| **N3H⁺** (target) | T2_Q06_N3_s1, syn | +13.87 | T2S_Q06_N3_s2, anti | **0.00** | **anti (changed)** |
| N1H⁺ (other) | T2_Q06_N1_s1, syn | **0.00** | T2S_Q06_N1_s2, anti | +17.70 | syn (unchanged) |

**Rule** (frozen protocol §3): S2 runs for each site whose lowest distinct L_E minimum over {frozen syn unit, anti unit} is the anti-seeded unit.
- At **N3** the anti cation is 13.87 kJ/mol lower, so S2 was triggered for N3 only. The decision was recorded at 04:08:00, before any S2 launch.
- **The S2 units:** SENS_CFN_Q06_s2, SENS_CS_Q06_N3 and SENS_CF_Q06_N3. N1 reuses its frozen Release-2 CS/CF units.

## 2. Syn versus anti methoxy

| Species | anti − syn (kJ/mol) | Level |
|---|---|---|
| Neutral, relaxed (T1 units) | +18.58 | L_geo |
| Neutral, clamped at c0 (SENS_CFN vs CFN) | +16.08 / +18.74 | L_E / L_geo |
| **N3H⁺** (target, protonated next to the OMe) | **−13.87** | L_E |
| N1H⁺ (other) | +17.70 | L_E |

**The OMe rotamer preference inverts only when N3 is protonated.**
- The neutral and the N1H⁺ cation strongly prefer syn-OMe, by 16–19 kJ/mol.
- At N3H⁺, the syn methyl sits next to the new N3–H (eclipsed, as flagged in Release 1), and anti becomes 13.9 kJ/mol more stable.
- The frozen 10 kJ/mol neutral window seeded only syn, so the frozen N3H⁺ is a conformer about 13.9 kJ/mol above the best one found here.

## 3. Comparison with the frozen result

| Quantity | Frozen Q06 (primary) | Q06-SENS | Change |
|---|---|---|---|
| Kept N3H⁺ / N1H⁺ | syn / syn | **anti** / syn | — |
| δ = E(N3H⁺) − E(N1H⁺) | +43.56 | +29.69 | −13.87 |
| **N** | **+43.56** | **+29.69** | **−13.87** |
| Tier-2 class (τ = −3.218, σ = −1) | APPARENT_OPPOSITE | APPARENT_OPPOSITE | none |
| A (B3LYP) / A (PBE0) | −0.96 / −0.99 | −0.98 / −1.01 | −0.02 |
| C (fixed-actuator chemistry) | +46.04 | +32.32 | **−13.72** |
| R (relaxation) | −1.52 | −1.65 | −0.13 |
| γ = A/N | −0.022 | −0.033 | — |
| Decomposition determinate | yes | yes (all 10 consistency checks hold; clamps to < 10⁻⁵ Å; anti N3H⁺ clamp cost +2.01) | — |
| ρ, A_pred (unchanged neutral) | 0.146, −0.92 | the same | — |

**Preregistered readings** (protocol §4; thresholds unchanged):

| Reading | Rule | Result |
|---|---|---|
| Rotamer artefact | CONFIRMED if the kept N3H⁺ switches to anti **and** \|N_sens − N_frozen\| ≥ 10 | Switch: yes. \|ΔN\| = 13.87 → **CONFIRMED** |
| Decomposition | A-stable if \|A_sens − A_frozen\| ≤ max(1, 0.25\|A_frozen\|) = 1.0 | \|ΔA\| = 0.02 → **A-stable** |
| Specificity | ρ fixed by the unchanged neutral | **unchanged**: ρ 0.146 < 0.5, so Q06 cannot be E1-eligible |

## 4. Does the conformer artefact change the physical interpretation of Q06?

**It changes the magnitude, not the interpretation.**
- **The artefact is real and sizeable: 13.9 kJ/mol, 32 % of the frozen N.**
- **It sits entirely in C,** the fixed-actuator chemistry (ΔC −13.72). A, R and γ barely move. That is what a conformational effect looks like: the counterfactual cation at c0 carries the same rotamer penalty as the relaxed one, so it cancels out of A.
- **With the best conformer found at each site, N3 is still far less basic than N1.** N = +29.7 kJ/mol, still APPARENT_OPPOSITE.
  - The 4-OMe group disfavours protonation at the adjacent N3 by about 30 kJ/mol through fixed-actuator chemistry, not geometry.
  - Its geometric term is tiny (−0.98) and matches the ISR prediction (A_pred −0.92).
- **Q06's control role is unaffected.** It is a chemistry control whose net effect opposes the target and is not geometric. Its frozen classification (APPARENT_OPPOSITE; NOT_E1 from V1, V2, V3 and V4) stands under both seedings.

**Correction of an earlier interpretation** (dated here; `RELEASE1_REPORT.md` is not modified).
- Release 1 §3 stated that N(Q06) = +43.6 "mostly measures the rotamer penalty, not the site basicity". **This diagnostic does not support "mostly".**
- The rotamer penalty accounts for about 13.9 of 43.6 kJ/mol (32 %). The remaining +29.7 kJ/mol is site chemistry with the best conformer found at each site.
- The Release-1 conclusion that "every plausible correction leaves Q06 as a non-E1 control" is confirmed.

**Caveats.**
- The comparison is electronic only (L_E). The diagnostic has no Hessians and no PBE0 N. The PBE0 values cover A only.
- Only the two seeded OMe rotamer families were examined.
- None of the above enters Group-2 counts, H_A tallies or classifications.

## 5. Cost (Q06-SENS campaign only)

| Unit | Allocated core-h | Upper bound |
|---|---|---|
| T2S_Q06_N3_s2 | 0.229 | 0.420 |
| T2S_Q06_N1_s2 | 0.230 | 0.420 |
| SENS_CFN_Q06_s2 | 0.193 | 0.575 |
| SENS_CS_Q06_N3 | 0.237 | 0.420 |
| SENS_CF_Q06_N3 | 0.190 | 0.420 |
| **Total** | **1.078** (0.976 CPU) | 2.255 |

- **Against its own authorisation** (ceiling 4.0, threshold 3.5), separate from the Tier-3b budget.
- Five ledger rows that reconcile one-to-one with the unit results; no charges.
- Wall time 04:04:30–04:13:51, run after the certification campaign. AC power throughout, CPU/wall 3.60–3.67, no power waits or sleep.
