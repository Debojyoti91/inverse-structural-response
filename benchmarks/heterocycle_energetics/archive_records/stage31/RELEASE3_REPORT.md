# Stage 31 — Release 3 report: Tier-3b final certification of T01 and T02

Written 2026-10-23, zero QM; it was completed after the run without any new calculation.

**Data.**
- `run/release3/RELEASE3_RESULTS.json` (`release3.evaluate`). It reproduces exactly from the unit records.
- Unit records in `run/pilot`, `run/release2` and `run/release3`.

**Rules.** `RELEASE3_EXECUTION.md`, hash-frozen before the run (`freeze/FREEZE_SHA256_R3.json`). Every criterion is the frozen `certify.evaluate`.

**Status.** 12/12 Tier-3b units are DONE: nothing failed, retried, skipped, charged or NOT_RUN_BUDGET. No QM is running.

**Levels.**
- L_E: B3LYP-D3(BJ)/aug-cc-pVDZ // L_geo.
- L_M: PBE0-D3(BJ)/aug-cc-pVDZ // L_geo.
- L_geo: B3LYP-D3(BJ)/def2-SVP. Hessians and thermochemistry are also at L_geo.

**Frame.** Parent frame, with τ = −6.66 kJ/mol and σ = −1. All energies are in kJ/mol.

---

## 1. Verdicts

| | T01 | T02 |
|---|---|---|
| Frozen verdict | **E1 (PASS)** | **E1 (PASS)** |
| Outcome class | E1 | E1 |
| Failed / unperformed clauses | none / none | none / none |
| Units | 12 of 12 for the release; 6 of 6 per candidate | 6 of 6 |

**Both prospective hypothesis molecules pass every frozen certification clause**, V1–V7.
- This meets the protocol's primary validation condition (§4.3): a frozen-criteria E1 (PASS) in a Group-1 hypothesis molecule.
- The scope of each claim is set out in §4. For T02, it applies to the kept-conformer decomposition only.

## 2. Clause-by-clause evidence

| Clause | Requirement (frozen) | T01 | T02 |
|---|---|---|---|
| **V1** ρ | ρ ≥ 0.5 | ρ = 1.226 (Δθ +3.140°). **PASS** | ρ = 0.533 (Δθ +1.365°; the threshold is Δθ ≥ 1.281°, margin 0.084°). **PASS (thin)** |
| **V2** A vs A_pred | \|A − A_pred\| ≤ max(1, 0.25\|A_pred\|), and A RESOLVED | A −17.18 vs A_pred −16.65; band −20.81 to −12.49; A_PBE0 −17.35; u_meth 0.16. All six RESOLVED clauses true. **PASS** | A −7.59 vs A_pred −7.24; band −9.05 to −5.43; A_PBE0 −7.65; u_meth 0.06. All six true. **PASS** |
| **V3** N | N meets τ (sign and \|N\| ≥ 6.66), and N RESOLVED with N_PBE0 | N −22.91, N_PBE0 −23.69; u_meth 0.78 < \|N\|; \|N\| ≥ 3u_num = 0.15. All true. **PASS** | N −13.42, N_PBE0 −14.34; u_meth 0.92. All true. **PASS** |
| **V4** γ | sign(A) = sign(N) = σ, and A/N ≥ 0.5 | γ = 0.750 (A ≤ −11.46 required). **PASS** | γ = 0.565 (A ≤ −6.71 required; margin 0.88 kJ/mol). **PASS (thin)** |
| **V5** method | \|N − N_PBE0\| ≤ max(1, 0.25\|N\|) and \|A − A_PBE0\| ≤ max(1, 0.25\|A\|) | 0.78 ≤ 5.73; 0.16 ≤ 4.30. **PASS** | 0.92 ≤ 3.35; 0.06 ≤ 1.90. **PASS** |
| **V6** thermal | ΔΔG(298) has N's sign with \|ΔΔG\| ≥ ½\|N\|; the sign holds at 250–400 K; qRRHO(298) has the same sign; the parent reproduces | ΔΔG −22.11 / **−22.00** / −21.89 / −21.78 (250 / 298.15 / 350 / 400 K); ≥ 11.46; qRRHO −22.13; parent reproduces (< 10⁻⁴). **PASS** | −12.54 / **−12.32** / −12.07 / −11.83; ≥ 6.71; qRRHO −12.57. **PASS** |
| **V7** robustness | states OK; three verified minima; replica \|ΔE\| ≤ 0.05; lowest declared conformers | All states OK. HS neutral, N2H⁺ and N1H⁺ are VERIFIED_MINIMUM with no imaginary modes; lowest real modes 41.8 / 45.0 / 43.6 cm⁻¹. Replica ΔE = +0.0023 (13 steps, same conformer, actuator 127.9369° vs 127.9363°), so u_num = 0.05 (floor). **PASS** | All states OK. Minima verified; lowest real 32.5 / 42.9 / 36.6 cm⁻¹. Replica ΔE = −0.0010 (17 steps, same conformer), so u_num = 0.05. **PASS** |

**Thermal correction.** Gcorr(target) − Gcorr(other), minus the parent value (−0.411):

| | Cations | Net correction | ΔΔG(298) |
|---|---|---|---|
| T01 | +0.499 | **+0.91** | −22.00 from N −22.91 |
| T02 | +0.690 | **+1.10** | −12.32 from N −13.42 |

## 3. Method sensitivity (full decompositions)

| | A | C | R | N | γ |
|---|---|---|---|---|---|
| T01, B3LYP (L_E) | −17.18 | −5.53 | −0.20 | −22.91 | **0.750** |
| T01, PBE0 (L_M) | −17.35 | −5.51 | −0.83 | −23.69 | **0.732** |
| T02, B3LYP | −7.59 | −4.70 | −1.13 | −13.42 | **0.565** |
| T02, PBE0 | −7.65 | −5.22 | −1.47 | −14.34 | **0.534** |

- **PBE0 strengthens N.** It raises |N| by 0.78 (T01) and 0.92 (T02). It changes A by no more than 0.17.
- **γ is lower with PBE0** in both molecules: 0.732 and 0.534. γ_PBE0 is not itself a frozen clause; V4 uses B3LYP and V5 uses N and A agreement. For T02, γ stays above 0.5 at both levels, but only by 0.034 with PBE0.

## 4. Conformational robustness, and the limits of the certification claims

**Kept species** (frozen rule): the lowest-L_E distinct minimum per site over all seeded neutral rotamer families within 10 kJ/mol. The Hessians, PBE0 single points and replica were run on these species only, as the frozen Tier-3b set specifies.

### T01

| Species | Kept rotamer | Alternative | ΔE_L_E (L_geo) | Electronic population at 298 K |
|---|---|---|---|---|
| Neutral | s2: syn-1 (Δθ 3.140°) | s1: syn-3 (Δθ 3.325°) | +2.05 | — |
| N2H⁺ (target) | syn-1 | syn-3 | +8.42 (+8.20) | 0.968 / 0.032 |
| N1H⁺ (other) | syn-1 | syn-3 | +4.66 (+4.62) | 0.868 / 0.132 |

- **Both kept cations share the neutral's rotamer (syn-1),** and both alternatives lie ≥ 4.7 kJ/mol higher.
- **Electronic Boltzmann-weighted N = −22.64** (the kept pair gives −22.91).
- **Every conformer pairing meets τ.** N ranges from −14.49 (N2 alternative) to −27.57 (N1 alternative).
- **The claim.** T01's E1 certification describes a dominant conformer pair, about 84 % joint electronic population. Its geometric share γ = 0.750 (0.732 PBE0) has wide margins on every clause.

### T02: the population-weighted functional result versus the kept-conformer geometric decomposition

| Species | Kept rotamer | Alternative | ΔE_L_E (ΔE_L_geo) | Electronic population at 298 K (kept / alternative) |
|---|---|---|---|---|
| Neutral | s1: syn-3 (Δθ 1.366°, ρ 0.533) | s2: syn-1 (Δθ 1.684°, ρ 0.658) | +2.24 (+1.89) | 0.711 / 0.289 |
| N2H⁺ (target) | **syn-1** (seed s2) | syn-3 (seed s1) | **+0.58** (+0.15) | **0.558 / 0.442** |
| N1H⁺ (other) | syn-3 (seed s1) | syn-1 (seed s2) | +1.53 (+0.95) | 0.650 / 0.350 |

**Free energies.**
- Hessians exist for the kept species only. Gcorr(298) is 0.174550 Eh for the neutral, 0.188294 Eh for N2H⁺ syn-1 and 0.188031 Eh for N1H⁺ syn-3.
- **The alternative rotamers have no Hessian.** The frozen Tier-3b set does not include them, and no new QM was run. **Free-energy conformer populations therefore cannot be given.** The populations above are electronic (L_E) only.
- At the N2 site the two rotamers are within 0.58 kJ/mol at L_E and 0.15 kJ/mol at L_geo. That is smaller than typical rotamer differences in thermal correction, so the free-energy ordering at N2 is **not determined**.

**The functional (net) result is robust to conformer choice.**

| Pairing (N2H⁺ / N1H⁺) | N | Meets τ = −6.66 |
|---|---|---|
| syn-1 / syn-3 (kept) | **−13.42** | yes |
| syn-3 / syn-3 | −12.84 | yes |
| syn-1 / syn-1 | −14.95 | yes |
| syn-3 / syn-1 | −14.38 | yes |
| Electronic Boltzmann over distinct minima (298 K) | **−13.80** | yes |

- The kept-pair thermal value is ΔΔG(298) −12.32.
- Whichever conformer populations apply, T02's site-basicity switch meets the functional target with about a factor-2 margin.

**The geometric decomposition is a kept-conformer result.**
- A, C, R and γ = 0.565 (0.534 PBE0) were measured for the kept pair only: N2H⁺ syn-1 and N1H⁺ syn-3. Per the frozen conformer-consistency rule, each was clamped from its own seed rotamer at c_X = 119.781°, the kept syn-3 neutral's angle.
- **The two kept cations belong to different iPr rotamer families.** Their rotamer energetics (≤ 1.5 kJ/mol) therefore sit inside C and R.
- **No counterfactual block exists for the alternative N2H⁺ rotamer** (syn-3, about 44 % electronic population), nor for the alternative neutral rotamer (about 29 %, with larger Δθ). A population-averaged geometric share is therefore **not measured**, and nothing here supports a claim that γ ≥ 0.5 holds over the conformer ensemble.

**Precise limits of the T02 E1 claim.**
1. T02 satisfies all seven frozen E1 clauses **for its kept lowest-energy conformer pair**, at L_E with L_M checks and kept-species thermochemistry. That is the full extent of the certification.
2. **Margins are thin** on V1 (ρ 0.533 against 0.5) and V4 (γ 0.565 against 0.5; 0.534 at PBE0, informational).
3. **The geometric attribution (γ) is not established for the conformer ensemble.** The N2 rotamers are near-degenerate, and the alternative rotamer's decomposition, free energy and population were not computed.
4. **The functional result (N meets τ) is established for every conformer pairing**, and for the electronic population average.
5. **Scope.** Gas-phase, single-family (1,2,4-triazine) and level-specific. Conformers come only from the seeded neutral rotamer families, and the replica tested only the kept target cation.

## 5. Context from earlier releases (unchanged)

| | Result |
|---|---|
| H_A, Group 1 | SUPPORTED, 3/3 (T01, T02, T03) |
| T03 | NOT_E1: γ 0.430, E2 |
| T06 | Tier-3a INDETERMINATE, preserved. The exploratory decomposition is in `T06_TIER3A_EXPLORATORY_NOTE.md` and is not counted |
| Q06 | NOT_E1, frozen result primary; the sensitivity diagnostic is reported separately (`Q06_SENS_REPORT.md`) |

**Expansion criteria (protocol §7), as evidence only.** Nothing is launched.

| Criterion | Status |
|---|---|
| (a) ≥ 1 certified E1 in a hypothesis molecule | **met**: T01, T02 |
| (b) H_A AGREE in ≥ 2 counterfactuals, no DISAGREE majority | **met** (Group 1) |
| (c) controls behave | **met**: no control E1 |

**Group 2 (pyrimidine) adds no E1.** Cross-family generalisation is still **not demonstrated**.

## 6. Cost and operations (Tier-3b campaign only)

| Unit | Allocated core-h (T01 / T02) | Upper bound | Frozen central |
|---|---|---|---|
| PB, two per candidate | 0.097, 0.099 / 0.109, 0.101 | 0.20 each | 0.32 each |
| HS neutral | 1.303 / 1.304 | 1.46 | 1.22 |
| HS N2H⁺, N1H⁺ | 1.428, 1.429 / 1.427, 1.430 | 1.58 | 1.33 |
| RP N2H⁺ | 1.149 / 1.270 | 2.74 / 2.63 | 1.38 |
| **Block** | **5.504 / 5.641** | 7.77 / 7.65 | 5.89 / 5.89 |

**Release 3: 11.145 allocated core-h (10.496 CPU core-h)** of the 32.0 ceiling and 31.5 reservation threshold, leaving a margin of 20.4.
- 12 ledger rows, which reconcile one-to-one with the unit results; no charge rows.
- Wall time 02:40:05–04:04:22, 1.40 h on 2 lanes × 4 threads.
- CPU/wall 3.74–3.89. AC power at every unit start and end. No power waits, no sleep events, no guard stops.

**Cumulative Stage-31 prospective QM:** Release 1 65.895 + Release 2 27.244 + Release 3 11.145 = **104.284** allocated core-h. The Q06-SENS diagnostic is accounted separately (`Q06_SENS_REPORT.md`): 1.078.

## 7. Verification

| Check | Result |
|---|---|
| Before QM: `tools/preflight_r3.py pre` | **19/19 PASS** |
| Freeze chain | 99 files in 5 manifests |
| `integrity31` | PASS |
| Release-1 report | reproduced |
| Release-2 results | reproduced exactly |
| Suites: regression / dry-run / Release-2 / Release-3 | 39/39, 58/58, 42/42, 27/27 |
| After QM: `tools/preflight_r3.py post` | **PASS** (`run/release3/preflight/POST_20261023T125753.json`) |
| Freeze chain, no mismatch | yes |
| `integrity31` (Stages 0–30 unchanged) | PASS |
| `run/pilot` byte-identical to the R1 snapshot | yes |
| `run/release2` byte-identical to its snapshot | yes |
| `RELEASE3_RESULTS.json` and `Q06_SENS_RESULTS.json` re-derived from unit records | identical |

**Stopped for scientific review.** No further calculation, library extension, threshold change or campaign will start without your decision.
