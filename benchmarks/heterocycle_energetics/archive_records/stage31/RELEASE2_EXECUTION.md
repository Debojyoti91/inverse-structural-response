# Stage 31 — Release 2 execution protocol: Tier 3a mechanistic validation

Written 2026-10-22 and hash-frozen (`freeze/FREEZE_SHA256_R2.json`) **before any Release-2 QM**.

**Your release.** Tier 3a only, for T01, T02, T03, T06 and Q06. The absolute ceiling is **52.0** allocated core-h and the reservation threshold is **51.5** (`run/release2/APPROVAL_R2.json`). Not authorised: Tier 3b, the Q06 anti-rotamer QM, replacing the frozen Q06 result, new scaffolds or libraries, model training, and any further release.

**Unchanged.**
- `STAGE31_PROTOCOL.md`, both libraries, `PREDICTIONS.json`, every criterion and gate.
- All Release-1 results and files: `run/pilot/` is only read. Its full SHA-256 snapshot is `run/release2/R1_PILOT_SNAPSHOT.json`, checked before and after the run.
- The frozen QM backend: `isr31/qm.py` and `units.run_unit`, called through `isr31.cli unit`.
- The memory setting adopted in Release 1 (48000 MB, `run/pilot/OPS.json`). It only decides whether ERIs are held in core.

**New in Release 2, and operational only:**
- `isr31/ops2.py`;
- `isr31/release2.py`;
- `tests/test_release2.py`;
- `tools/preflight_r2.py`, `tools/r1_sleep_correction.py`, `tools/q06_sens_spec.py` and `tools/memmon_r2.sh`.

## 1. Scope and roles

| Order | ID | Role (fixed before QM) | Tier-2 status (Release 1) |
|---|---|---|---|
| 1 | T01 | hypothesis; provisional E1 candidate | E1_CANDIDATE_UNCERTIFIED: N −22.91, ρ 1.226 |
| 2 | T02 | hypothesis; provisional E1 candidate (thin) | E1_CANDIDATE_UNCERTIFIED: N −13.42, ρ 0.533, A_pred/N 0.540 |
| 3 | T03 | hypothesis; E2 candidate, eligible for mechanistic examination | E2_CANDIDATE_UNCERTIFIED: N −23.37, ρ 0.721, A_pred/N 0.419 |
| 4 | T06 | chemistry negative control (mandatory) | E2_CANDIDATE_UNCERTIFIED: N −15.46, ρ 0.287 |
| 5 | Q06 | chemistry negative control (mandatory); frozen conformer provenance | OPPOSITE: N +43.56 ⚠ (CONFORMER_SAMPLING_INCOMPLETE) |

- The order is your listing. It is also the order of the frozen `cli.drive`: E1-eligible molecules in library order, then the controls, Group 1 before Group 2.
- No candidate is promoted to certified E1 on Tier-2 evidence. Tier 3a cannot certify E1, because V3 (PBE0 clause), V5, V6 and V7 need Tier 3b. The best verdict possible here is E1_NOT_DETERMINABLE.

## 2. Units: the frozen counterfactual block

Each candidate's block is exactly `workflow.Campaign.t3c_specs(cid)`, evaluated on the Release-1 records. Every species uses L_geo optimisation, L_geo stability, and L_E plus L_M single points.
- CFN: the neutral clamped at c_ref = c0.
- CS: the cation self-clamped at c_X, the kept neutral's actuator value.
- CF: the cation clamped at c_ref.
- Seeding follows the neutral rotamer that produced each kept cation (conformer consistency).

| Block | Units | c_X | c_ref |
|---|---|---|---|
| T01 | CFN_T01_s2, CS/CF_T01_N2, CS/CF_T01_N1 | 121.5551° | 118.4150° (∠N1–N2–C3) |
| T02 | CFN_T02_s1, CFN_T02_s2, CS/CF_T02_N2 (seed s2), CS/CF_T02_N1 (seed s1) | 119.7806° | 118.4150° |
| T03 | CFN_T03_s2, CS/CF_T03_N2, CS/CF_T03_N1 | 120.2613° | 118.4150° |
| T06 | CFN_T06_s1, CFN_T06_s2, CS/CF_T06_N2 (seed s2), CS/CF_T06_N1 (seed s1) | 119.1491° | 118.4150° |
| Q06 | CFN_Q06_s1, CS/CF_Q06_N3, CS/CF_Q06_N1 (all seed s1 = syn-OMe) | 2.73510 Å | 2.72884 Å (N1···C4) |

**27 units in total.**

**Only two fields are added to the specs, both provenance:**
- `start.from_dir` gives the path of the Release-1 seed geometry. The unit's `from_unit` is kept.
- `release = "R2-T3a"`.

The preflight and test S1 check that, with these two fields removed, every spec is identical to `t3c_specs`. Test E1 checks that the seed geometry is byte-identical to the frozen source.

**Location.** Units run in `run/release2/units/`, with their own `specs/`, `logs/`, `ledger.jsonl` and `JOURNAL.jsonl`. The decomposition reads Release-1 units from `run/pilot` and C-block units from `run/release2` (`release2.campaign_at`). The evaluation code is otherwise the frozen `Campaign` / `evidence` / `certify` / `decomp`.

## 3. Budget and the launch guard (checkpoint-safe)

**Budget.**
- Release-2 spending is the sum of `alloc_core_h` over `run/release2/ledger.jsonl` only.
- Allocated core-h = wall × threads and is binding. CPU core-h is reported separately.

**Upper bound per unit** (`release2.upper_bound`; frozen in `run/release2/GUARD_R2.json`):

UB = 1.10 × [S × t_step + t_stab + 2 × t_SP] × 4 threads

**Measured times.**
- Use the candidate's own clean Release-1 Tier-2 units of the same charge (CPU/wall ≥ 3.0): the maximum per-step time, stability time and single-point time.
- If the own units are sleep-affected (the Q06 cations) or absent, use the frozen cost model × the maximum measured/model ratio over clean same-family, same-charge Tier-2 units.
- The PBE0 single point is timed as the B3LYP one (Stage-30 C-block units: 407–410 s vs 378–409 s).

**Step bound S.**
- Cations: max(20, ⌈1.5 × the candidate's largest Tier-2 cation step count⌉).
  - The floor of 20 lies above both the Tier-2 cation median (12) and the frozen clamped p90 (15).
  - The bounds are 20 for T01 (Tier-2 maximum 12), 45 for T02 (30), 78 for T03 (52), 21 for T06 (14) and 20 for Q06 (10).
  - An overrun is still covered, because a running unit's commitment grows with its elapsed time (below), and the watchdog holds the absolute ceiling.
- Clamped neutrals: 30. The Stage-30 CF_L21_neutral took 11.

**Bounds by block:**

| Block | UB | Frozen-model central / high |
|---|---|---|
| T01 | 9.20 | 7.08 / 8.70 |
| T02 | 16.85 | 8.43 / 10.35 |
| T03 | 25.63 | 8.43 / 10.35 |
| T06 | 7.53 | 3.73 / 4.79 |
| Q06 | 2.26 | 1.17 / 1.51 |
| **Total** | **61.48** | **28.8 / 35.7** |

The Release-1 report projected 33.3 central / 49.0 high at measured rates.

**Commitments** = spent + Σ committed(running units) + Σ UB(units of admitted blocks not yet launched), where committed(u) = max(UB(u), 1.10 × the allocated core-h elapsed so far).

**Rules** (`release2.BlockRunner`):

1. **Block admission (all-or-nothing per candidate, protocol §2).**
   - The next block in the frozen order is admitted only if commitments + UB(block) ≤ 51.5.
   - If it does not fit, it waits while any unit runs or any admitted unit is outstanding.
   - If it still does not fit when nothing runs and nothing is outstanding, that block **and every later block** become NOT_RUN_BUDGET, with the reason recorded, and the release stops (STOP_BUDGET_GUARD).
   - A later block never skips ahead of an earlier one.
2. **Unit launch inside an admitted block.**
   - A unit launches only if commitments (counting its own UB once) ≤ 51.5. This catches overruns after admission.
   - If it does not fit, it waits while anything runs. Otherwise the unit, the rest of the admitted blocks and all later blocks become NOT_RUN_BUDGET, and the release stops.
3. **Ceiling watchdog.**
   - If spent + elapsed allocation of the running units reaches 52.0 − 0.10, the running units are terminated (SIGTERM, then SIGKILL after 30 s).
   - Each is charged its wall × threads, recorded as TERMINATED_CEILING, and its partial files are kept. Everything not yet run becomes NOT_RUN_BUDGET.
   - A 10 s scheduler pass at 2 × 4 threads adds about 0.02 core-h, well below the 0.10 margin.
   - This is the only termination path, and it exists only to keep the absolute ceiling. Power or lid changes never terminate a unit.
4. **Accounting of unbooked wall time** (`ops2.charge_row`; ledger rows with `kind = "charge"`). `run_unit` writes a ledger row only on completion, so these are booked by the driver:
   - an attempt found neither live nor complete at restart: INTERRUPTED_ATTEMPT, from the launch to its last file write;
   - a unit process that exits without `result.json`: EXITED_WITHOUT_RESULT. It is recorded FAILED_TECHNICAL and not retried;
   - a watchdog termination.
5. **Failures.**
   - FAILED_TECHNICAL is never retried.
   - A unit whose dependency did not end DONE becomes NOT_APPLICABLE. That candidate's decomposition is then NOT_AVAILABLE.
   - Other candidates continue.
   - Every NOT_RUN_BUDGET, NOT_APPLICABLE, FAILED_TECHNICAL and TERMINATED unit stays in the denominator and is reported.

**What the guard demands** (sequential admission, frozen order):
- T03 is admitted only if T01 + T02 cost ≤ 25.9 core-h. That is 1.67× their frozen central estimate; the Release-1 measured-rate projection is 14.7 central / 21.6 high.
- T06 is admitted only if T01–T03 cost ≤ 44.0. That is 1.84× central; the measured-rate high is 42.2.
- Q06 is admitted only if T01–T06 cost ≤ 49.2.
- In both the measured-rate central (33.3) and high (49.0) scenarios, every block is admitted.
- A block refused for budget is never skipped over. It and everything after it are reported as NOT_RUN_BUDGET, never silently dropped. This includes the controls, if T01–T03 overrun by more than about 1.8×.
- The 60-step cation floor drafted earlier would have refused the controls in the measured-rate high scenario. It was replaced by the rule above before freezing.

## 4. Power, lid and sleep safeguards (`isr31/ops2.py`)

**Launch policy.** The frozen Release-1 battery policy applies first:
- AC or ≥ 50 %: normal;
- 25–50 %: only units < 0.05 core-h;
- < 25 %: none;
- pmset unreadable: none.

Then, on battery, a launch also requires the lid to be reported **open** (`ioreg AppleClamshellState = No`):
- **Lid closed on battery: no launch.** Clamshell sleep would suspend the unit (Release 1, 15:46–16:20).
- Lid state unreadable on battery: no launch.
- Lid closed on AC: allowed, because `caffeinate -s` holds (Stage-30 P4, confirmed).

**Rules.**
- The gate only delays new launches.
- Running units are never signalled because power or the lid changed (test R5).
- A blocked unit blocks the units after it, so order is never changed.
- Each wait episode is journalled.

**Assertions.**
- The driver runs under `caffeinate -i -m -s`.
- Each unit gets its own `caffeinate -i -m -s -w <pid>`, so the assertion survives a driver crash.
- On battery, closing the lid still sleeps the machine; no assertion prevents that without `sudo pmset disablesleep`, which is not used. **On battery, please keep the lid open.**

**Live sleep detection.**
- On every pass, the driver compares the wall clock with `CLOCK_UPTIME_RAW`, which stops during sleep.
- A gap > 30 s is journalled as a sleep event, with the running units.
- Allocated core-h stays binding during sleep. This over-charges and never under-charges.

**Corrected pmset parser** (`ops2.parse_pmset` / `sleep_intervals`).
- The event type is the full text before the tab and must equal Sleep, Wake or DarkWake.
- A sleep starts at `Entering Sleep state` and ends at the next Wake/DarkWake line.
- `Entering DarkWake state` (Software Sleep on AC) is not a sleep.
- On real Release-1 lines, every recovered interval equals pmset's own "N secs" field (test P1). The frozen `cost.py` stays unchanged.
- After the run, per-unit sleep overlap is reported from the corrected parse.

## 5. Restart and checkpoint safety

- **Journal.** `run/release2/JOURNAL.jsonl` is append-only. It holds the admit, launch (with attempt and pid), end, charged, adopt, sleep, power_wait, stop and terminal events. Admissions are persistent, so a restarted driver keeps every reservation.
- **On restart, each open attempt is handled once:**
  - with `result.json`: recorded as ended;
  - with a live `isr31.cli unit <run> <uid>` process: **adopted**, reserved at its committed cost, never re-launched or signalled;
  - otherwise: charged as INTERRUPTED_ATTEMPT, exactly once. `run_unit` then moves the partial directory to `_incomplete/` and restarts the unit from its start geometry (the frozen unit-granularity resumption).
- **Completed units.** Results are never re-run or rewritten. A second `run` launches nothing (tests R1, R2, E1).

## 6. Q06

- **The frozen control runs as originally specified.** The C block is seeded from T1_Q06_s1 (syn-OMe), the seed of both kept cations. The CONFORMER_SAMPLING_INCOMPLETE limitation of Release 1 is carried into every Q06 table.
- **The decomposition may come out INDETERMINATE.** If a clamped Q06 cation leaves the kept conformer family (for example, the methyl rotating away from N3–H), the frozen consistency check makes the decomposition INDETERMINATE. That outcome is reported as it stands.
- **The sensitivity analysis is a separate document:** `RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md` and `run/release2/Q06_SENSITIVITY_SPEC.json`. It is preregistered and is neither approved nor run. The Release-2 driver has no path to its units (test S2).

## 7. Evaluation and predeclared readings (`release2.evaluate`, zero QM)

**Per molecule** (parent frame):
- A_pred: the ISR-predicted geometric contribution, s_B·Δc. Δc comes from the certification's T2N neutral, and the Tier-1 value is also listed. For Group 1, the frozen pre-QM A_pred and γ_pred are listed too.
- **A**: the measured geometric contribution, δ_s(X; c_X) − δ_s(CF; c_ref).
- **N**: the net functional shift.
- **C** (chemistry), **R** (relaxation) and rest = N − A.
- **γ = A/N**: the geometric share.
- A − A_pred, the relative error and the effective slope A/Δc.

**Uncertainty, where supported:**
- u_meth(A) = |A_B3LYP − A_PBE0|, and the method interval of γ, (A ± u_meth)/N.
- u_num: only the 0.05 kJ/mol floor. The replica that measures u_num belongs to Tier 3b.
- Clamp deviations, the clamp cost X − rel per site, the CF-neutral strain, and the conformer labels.

**Determinate.** Every frozen `decomp.consistency` check holds.

**H_A per counterfactual:**
- AGREE: `certify.agree(A, A_pred)`, the frozen V2 band max(1, 0.25|A_pred|), on a determinate decomposition.
- q2 class: `classify.stage28_q2` (AGREE / SIGN_ONLY / DISAGREE / NOT_RESOLVED), with A_resolved = `certify.resolved(A, A_PBE0, u = 0.05, states_ok)`.

**H_A per family** (protocol §4.3):

| Reading | Condition |
|---|---|
| SUPPORTED | AGREE in ≥ 2 counterfactuals |
| FALSIFIED | q2 DISAGREE in ≥ 2 |
| BOTH_CONDITIONS_MET | both conditions hold |
| NOT_ASSESSABLE | < 2 determinate counterfactuals |

- As a sensitivity, every determinate "not AGREE" is also counted as a disagreement.
- Group 1 has up to four counterfactuals: T01, T02, T03 and T06, the controls included, as §4.3 requires. Group 2 has one (Q06), so its H_A is NOT_ASSESSABLE by construction.

**Tier-3a gate** (frozen `workflow.gate_c`): CONTINUE if the decomposition is determinate and V4 passes (sign(A) = sign(N) = σ and A/N ≥ 0.5). Otherwise STOP.

**Eligible for further certification** (Tier 3b; reported, never launched). All three must hold:
- a hypothesis molecule (T01–T03);
- gate CONTINUE;
- the frozen verdict evaluated at Tier 3a is not NOT_E1 (FAIL). A performed V1, V2 or V4 failure already rules out E1.

**Controls.**
- They are never certified.
- If a control passes V4, that is reported as a specificity warning, because §4.3 counts an E1 in a negative control against the design rule.
- The frozen predictions to compare with: T06 γ_pred 0.27; for Q06, "not E1".

**Promotion.** Nothing is called E1 (PASS) in this release.

## 8. Stop conditions

- **Normal end.** The driver stops after every block has a terminal record for each unit, then evaluates (zero QM). Tier 3b is not called.
- **Early stop.** STOP_BUDGET_GUARD and STOP_CEILING_WATCHDOG stop all launches.
- **Report.** In every case, the report gives the complete counterfactual results, the agreement between prediction and measurement, the controls, the negative findings, the remaining uncertainties, the costs (allocated, CPU, wall, sleep overlap) and the candidates eligible for further certification. Then everything stops for review.

## 9. Preflight (`tools/preflight_r2.py pre`, required by the driver)

1. **Freeze chain.** Every file matches the latest manifest listing it: FREEZE_SHA256 → R1 → R1B2 → R2.
2. **Integrity.** `tools/integrity31.py verify` PASS (Stages 0–30).
3. **Release-1 report.**
   - Patched copies of `collect_r1.py` / `account_r1.py` (output redirected) reproduce `RELEASE1_REPORT.json`.
   - The corrected parser reproduces its sleep block.
   - The Markdown headline numbers are recomputed.
4. **Suites.**
   - Regression 39/39 and dry-run 58/58, run as patched copies so that the R1-B2-frozen `run/tests/*.json` are not rewritten.
   - `tests/test_release2.py`.
5. **`run/pilot` snapshot.**
6. **Machine state.** No Stage-31 process running, swap unused, Low Power Mode off.

`PREFLIGHT_OK.json` is written only if all of these pass. After the run, `tools/preflight_r2.py post` re-verifies the freeze chain, integrity and the unchanged `run/pilot`.

## 10. Execution conditions

- **Launch.** `nohup caffeinate -i -m -s $PY -B -m isr31.release2 run` from `stage31/`, with PYTHONPATH set to `stage31/`.
- **Resources.** 2 lanes × 4 threads, `ISR31_MAXMEM_MB = 48000`. The memory monitor is `tools/memmon_r2.sh`, logging to `run/release2/MEMORY_MONITOR.log`.
- **Memory.** The largest species is a T03 cation at 425 aug bf, about 38 GB peak RSS from the Release-1 benchmark. Two lanes stay below 60 % of RAM.
- **After the run.**
  - `release2 evaluate`;
  - `tools/preflight_r2.py post`;
  - archive the pmset log lines of the run;
  - write the report `RELEASE2_REPORT.md`.
