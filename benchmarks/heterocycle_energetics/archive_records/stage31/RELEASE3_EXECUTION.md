# Stage 31 — Release 3 execution protocol: Tier-3b final certification of T01 and T02, and the Q06-SENS diagnostic

Written 2026-10-23 and hash-frozen (`freeze/FREEZE_SHA256_R3.json`) **before any Release-3 or Q06-SENS QM**.

**Your release.**

| Campaign | Scope | Ceiling | Reservation threshold | Record |
|---|---|---|---|---|
| Tier 3b | T01 and T02 only | 32.0 core-h | 31.5 | `run/release3/APPROVAL_R3.json` |
| Q06-SENS | separately accounted diagnostic | 4.0 core-h | 3.5 | `run/q06_sens/APPROVAL_Q06SENS.json` |

**Not authorised:** any other candidate, library expansion, ISR changes, model training, further campaigns.

**Unchanged.**
- `STAGE31_PROTOCOL.md`, the libraries, `PREDICTIONS.json`, every criterion, threshold, level, reference and site mapping.
- Every completed release:
  - `run/pilot` must match `run/release2/R1_PILOT_SNAPSHOT.json`;
  - `run/release2` is hash-snapshotted in `run/release3/R2_SNAPSHOT.json`;
  - both are re-verified after the run.
- The frozen Release-2 operational layer (`release2.BlockRunner`, `subprocess_launcher`, `ops2`), imported and not edited.
- The memory setting (48000 MB).

**New code, operational only.** `isr31/release3.py`, `tests/test_release3.py` and `tools/preflight_r3.py`.

## 1. Tier-3b units: the frozen certification set

Each block is exactly `workflow.Campaign.t3cert_specs(cid)`, evaluated on the Release-1 records.

| Unit | What | Seed record | Criterion |
|---|---|---|---|
| PB_<cid>_N2, PB_<cid>_N1 | PBE0-D3(BJ)/aug-cc-pVDZ single point (L_M) on each kept relaxed cation | kept Tier-2 cations | V3 (N_PBE0, RESOLVED), V5, full PBE0 decomposition |
| HS_<cid>_neutral, HS_<cid>_N2, HS_<cid>_N1 | L_geo Hessian and thermochemistry (frozen `p4.hessian_thermo`) | T2N and the kept cations | V6 (ΔΔG at 250 / 298.15 / 350 / 400 K, qRRHO), V7 (verified minima: no imaginary mode > 30i) |
| RP_<cid>_N2 | Replica: the kept target cation perturbed by ±0.05 Å (seed 2026103101), re-optimised, stability, L_E | kept N2 cation | V7 (\|ΔE\| ≤ 0.05 kJ/mol), u_num |

**Kept cations.**
- T01: N2 = T2_T01_N2_s1, N1 = T2_T01_N1_s1.
- T02: N2 = T2_T02_N2_s2, N1 = T2_T02_N1_s1.

**12 units in total.** Only two fields are added to each spec, both provenance: `start.from_dir` and `release = "R3-T3b"`. Test S2 checks that everything else is identical to `t3cert_specs`, and test S3 that the seed geometry is byte-identical.

**Parent quantities** (frozen, reused):
- δ_rel(parent): −11.0721 (B3LYP) and −11.5211 (PBE0);
- parent cation Hessians: `stage30/p4/run/units/HP_tzH1/2`, which reproduce Stage 27 to < 10⁻⁴ kJ/mol, so V6 uses the stored-parent primary value.

## 2. Certification rules (frozen; restated, not changed)

`certify.evaluate` on the full role set: Release 1 + Release 2 + Release 3.

| Clause | Rule |
|---|---|
| u_num | max(0.05, \|E_LE(replica) − E_LE(kept target cation)\|) |
| **V1** | ρ ≥ 0.5 (SUSTAINED) |
| **V2** | A inside max(1, 0.25\|A_pred\|) of A_pred, and A RESOLVED: \|A\| ≥ 1, \|A\| ≥ 3u_num, PBE0 same sign, \|A_PBE0\| ≥ 1, \|A − A_PBE0\| < \|A\|, all states OK |
| **V3** | N meets τ = −6.66 (sign and size), and N RESOLVED by the same rule with N_PBE0 |
| **V4** | sign(A) = sign(N) = σ, and A/N ≥ 0.5 |
| **V5** | \|N − N_PBE0\| ≤ max(1, 0.25\|N\|) and \|A − A_PBE0\| ≤ max(1, 0.25\|A\|) |
| **V6** | ΔΔG(298.15) has the sign of N and \|ΔΔG\| ≥ ½\|N\|; the sign holds at every T; qRRHO(298.15) has the same sign; the parent reproduction must hold |
| **V7** | All species states OK; the three Hessians are VERIFIED_MINIMUM; the replica is within 0.05 kJ/mol; the kept conformers are the lowest declared (fixed by the Tier-2 rule) |

**Verdict.**
- **E1 (PASS)** only if V1–V7 all PASS and all 12 units are DONE.
- **NOT_E1 (FAIL)** if any performed criterion fails.
- **E1_NOT_DETERMINABLE** otherwise, for example when a unit failed or was NOT_RUN_BUDGET.

The outcome class follows the frozen `certify.outcome_class`. **No candidate is called certified E1 unless every clause passes.** Every failing clause is reported with its numbers.

## 3. Budget, projection check and guard

**Upper bounds per unit** (`release3.guard_table3`, frozen in `run/release3/GUARD_R3.json`):

| Unit | Upper bound |
|---|---|
| PB | 1.10 × (the candidate's largest measured single point in Releases 1–2 + 60 s) × 4 threads |
| HS | 1.10 × the frozen Hessian model × the largest measured/model ratio over clean Stage-30 Hessian units |
| RP | 1.10 × (40 steps × own largest per-step time + stability + single point), from the candidate's clean Tier-2 cation units. 40 = 2.35× the measured replica median of 17 steps |

| Block | UB | Frozen-model central / high |
|---|---|---|
| T01 | 7.77 | 5.89 / 6.87 |
| T02 | 7.65 | 5.89 / 6.87 |
| **Total** | **15.41** | **11.8 / 13.7** |

**Measured analogues.**
- Stage-30 L21 cation Hessians (262 bf): 1487–1873 s, against 1712 s from the model.
- PBE0 single points on these cations ran in core in Release 2 at 93–94 s. The model assumes direct SCF, 0.32 core-h.
- RP_L21_N2: 17 steps, 1395 s.

**Projection check (your condition).** The updated projection is 11.8 central / 13.7 high, with a combined upper bound of 15.4 core-h. Even with every unit at its upper bound, both blocks fit inside the 31.5 threshold at once, so this is a reasonably bounded campaign. Under the frozen guard both blocks are admitted immediately; nothing is serialised by budget.

**Guard and accounting.** These are the frozen Release-2 rules (`RELEASE2_EXECUTION.md` §3), applied with ceiling 32.0 and stop 31.5 to `run/release3/ledger.jsonl` only:
- block admission counting outstanding and running commitments;
- unit-level reservation;
- no skipping ahead;
- the ceiling watchdog;
- interrupted, exit-without-result and terminated attempts are charged.

If work cannot fit, the affected units become NOT_RUN_BUDGET. Certification is then reported as incomplete (E1_NOT_DETERMINABLE), and neither the scope nor the criteria are changed.

## 4. Power, sleep and restart

These are the frozen Release-2 rules (`RELEASE2_EXECUTION.md` §4–5):
- the battery policy, plus no launch on battery with the lid closed;
- `caffeinate -i -m -s` for the driver and for each unit;
- the live sleep detector and corrected pmset parser;
- journal-based restart with adoption and one-time charging of interrupted attempts;
- no retry of failures.

**Avoiding sleep charges.** Launch on AC or with the lid open. Afterwards, sleep overlap is reported per unit from the corrected parse. Allocated core-h stays binding.

## 5. Reporting (predeclared)

**Per candidate and per clause**, all numbers:
- **V1** ρ;
- **V2** A, A_pred, band, A_PBE0, resolved clauses;
- **V3** N, τ, N_PBE0, u_meth, resolved clauses;
- **V4** γ;
- **V5**;
- **V6** ΔΔG(T), the primary 298 value, qRRHO, clauses;
- **V7** states, Hessian minima (lowest frequencies, imaginary modes), replica ΔE, u_num.

**Method sensitivity:**
- the full PBE0 decomposition (A, C, R, N, γ_PBE0);
- N − N_PBE0 and A − A_PBE0.

**Conformational robustness** (descriptive; never a criterion):
- per site, the distinct Tier-2 cation minima, with L_E gaps;
- the electronic Boltzmann-weighted N over distinct minima at 298.15 K (`certify.boltzmann_G`), and whether it still meets τ;
- the replica result (V7).

**Thermal corrections.** The V6 table.

## 6. Q06-SENS: execution of the preregistered diagnostic

**The protocol is already frozen.** `RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md` and `run/release2/Q06_SENSITIVITY_SPEC.json` (FREEZE_SHA256_R2), unchanged.

**What this release adds.** Execution rules and the implementation of the comparison, frozen here:

1. **Separation.**
   - Everything runs in `run/q06_sens/`, with its own `ledger.jsonl`, `JOURNAL.jsonl` and budget (4.0 / 3.5).
   - Nothing is written to `run/pilot`, `run/release2` or `run/release3`.
   - Its cost never enters the Tier-3b budget.
   - It runs **after** the Tier-3b campaign ends (sequentially, 2 lanes × 4 threads).
2. **S1.** The two units in `Q06_SENSITIVITY_SPEC.json` (`T2S_Q06_N3_s2`, `T2S_Q06_N1_s2`), with their frozen upper bounds of 0.420 core-h each.
3. **S2 rule** (`release3.q06_s2_specs`). For each site, the sensitivity kept cation is the lowest distinct L_E minimum (frozen `distinct_minima`) over {T2_Q06_<site>_s1, T2S_Q06_<site>_s2}, counting state-OK units only.
   - **S2 runs** for each site whose kept cation is the anti-seeded unit: SENS_CFN_Q06_s2 (c0), SENS_CS_Q06_<site> (c_X = 2.73510 Å) and SENS_CF_Q06_<site> (c0, seeded from SENS_CFN), all with stability and L_E plus L_M. Frozen upper bounds: 0.575 / 0.420 / 0.420.
   - **Unchanged sites** reuse their frozen Release-2 CS/CF units.
   - **CF neutral:** the frozen `t3c_specs` ordering rule.
   - **Recording:** the decision is written to `run/q06_sens/S2_DECISION.json` before any S2 launch.
   - **If S1 is incomplete,** S2 is not evaluated, and that is reported.
4. **Readings.** Protocol §4, unchanged:
   - N_sens, δ_sens, and the class with τ = −3.218;
   - **CONFIRMED** rotamer artefact if both hold: the kept N3H⁺ switches to the anti family, and |N_sens − N_frozen| ≥ 10 kJ/mol;
   - **A-stable / A-sensitive** (S2 only), using the band max(1, 0.25|A_frozen|);
   - specificity unchanged (ρ is fixed).
   - **The frozen reference values** are recomputed from the Release-2 records by `release2.evaluate`; they are identical to the stored `RELEASE2_RESULTS.json`.
5. **Reporting.** The output is `run/q06_sens/Q06_SENS_RESULTS.json`. It is labelled "outside every Group-2 classification and count" and always sits beside the frozen Q06 result, which stays primary and is never overwritten.

## 7. T06

The frozen Tier-3a INDETERMINATE classification is preserved. The basis-level strain discrepancy and the exploratory decomposition are documented in `T06_TIER3A_EXPLORATORY_NOTE.md`. T06 is never counted as an H_A success. No T06 QM is run.

## 8. Stop conditions

- **After Tier 3b,** evaluate (zero QM).
- **Then run Q06-SENS** (S1, then S2 if triggered) and evaluate it.
- **Then:**
  - post-run verification (freeze chain, integrity, `run/pilot` and `run/release2` unchanged);
  - report;
  - **stop for review.**
- **STOP_BUDGET_GUARD / STOP_CEILING_WATCHDOG** in either campaign stops that campaign, and the result is reported as incomplete.

## 9. Preflight (`tools/preflight_r3.py pre`; required by both drivers)

1. **Freeze chain** FREEZE_SHA256 → R1 → R1B2 → R2 → R3.
2. **`integrity31 verify`.**
3. **Release-1 report.** Reproduced, including the corrected sleep figures.
4. **Release-2 results.** Recomputed by `release2.evaluate` and identical to `RELEASE2_RESULTS.json`.
5. **Suites, as patched copies.** Regression and dry-run, plus Release-2 and Release-3 tests, with outputs under `run/release3/preflight/`.
6. **Snapshots.** `run/pilot` against the R2 snapshot; `run/release2` snapshot written.
7. **Machine state.** No Stage-31 process running, no swap, Low Power Mode off.

`PREFLIGHT_OK_R3.json` and `PREFLIGHT_OK_Q06SENS.json` are written only if every check passes.

## 10. Execution

- **Launch,** from `stage31/` with `PYTHONPATH` set:

  `nohup caffeinate -i -m -s sh -c '$PY -B -m isr31.release3 run; $PY -B -m isr31.release3 q06-run'`

- **Resources.** 2 lanes × 4 threads. Memory/power monitor: `tools/memmon_r3.sh run/release3`. It writes only into `run/release3/` (the Release-2 monitor is not reused, so `run/release2` stays strictly read-only).
