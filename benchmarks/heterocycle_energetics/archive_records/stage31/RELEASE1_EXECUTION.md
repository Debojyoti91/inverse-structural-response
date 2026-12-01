# Stage 31 — Release 1 execution amendment (written and hash-frozen before any Stage-31 QM)

2026-10-22.

**Your release:** Release 1 only. Ceiling **65.0** allocated core-h, strict reservation **64.5** (`run/pilot/APPROVAL.json`).

**Unchanged:** `STAGE31_PROTOCOL.md`, both libraries, both frozen prediction files, every criterion and every Stage-31 freeze hash except the operational code files listed below. Their pre-amendment hashes stay in `freeze/FREEZE_SHA256.json`; the new hashes are in `freeze/FREEZE_SHA256_R1.json`.

## 1. Scope and order (operationalising protocol §7)

The driver is `isr31/release1.py`. It runs only the Group-2 reference, Tier 1 and Tier 2, and never calls Tier 3.

| Step | Contents | Stops if |
|---|---|---|
| R1 | Pyrimidine ISR setup (frozen Stage-23 setup through `isr_setup_wrapper.py`; ISR target f⁻ at N3) | it fails (STOP_R1_FAILED) or does not fit the reservation |
| R2 | Actuator screen (frozen Stage-25 analysis) | no actuator |
| R3 | L_geo parent units: neutral, both relaxed cations, the clamp ladder (c₀ − Δc*, c₀, c₀ + Δc*), parent cation Hessians | — |
| R4 | Family response and the frozen reference gate | the gate fails: Group 2 stops, nothing is substituted |
| T1 | Group 2, then Group 1, each followed by its T1SP tie-break single points | — |
| T2 | Group 2 | — |
| Gate | Memory benchmark (§2) | — |
| T2 | Group 1, library order (T01 … T06) | — |

**Live-QM smoke test.** R1–R4 are the first real runs of the new wrapper and unit code. They are verified (§3) before Tier 1 starts. If any check fails, execution stops and the defect is reported.

## 2. Memory configuration (the one authorised comparison)

**Switch.** `ISR31_MAXMEM_MB` (`isr31/qm.py`) sets the frozen g0 `MAXMEM`. When it is unset, the value is the frozen 20000 MB.
- It changes only whether the aug-cc-pVDZ ERIs are held in core (PySCF rule: nbf⁴/10⁶ MB < 0.95 × max_memory) or recomputed by direct SCF.
- Functional, basis, grid, convergence thresholds and every criterion are unchanged.
- Each unit records its `maxmem_mb`.

**Comparison** (`release1.py bench`)
- The **required** calculation is the first Group-1 aug single point that runs as direct SCF under the frozen setting: a T1SP unit, or else T2N of the first Group-1 candidate.
- Its single point is executed **once more** on the identical geometry with 48000 MB, under `/usr/bin/time -l` (peak RSS), with swap usage recorded before and after.
- The benchmark unit is `BENCH_<uid>_incore`. Its cost is ledgered against the ceiling, and it runs only if it fits the reservation.

**Adoption criteria (fixed now)** — all required:

| Clause | Requirement |
|---|---|
| ran in core | yes |
| \|ΔE\| | ≤ 1 × 10⁻⁸ Eh (2.6 × 10⁻⁵ kJ/mol) |
| \|Δgap\| | ≤ 10⁻⁴ eV |
| speed-up (direct/in-core SP wall) | ≥ 1.5 |
| memory | peak RSS extrapolated as nbf⁴ to the largest Release-1 species (434 bf) ≤ 0.30 × RAM (≤ 41 GB of 137 GB), so two lanes stay ≤ 60 % of RAM |
| swap | no growth during the benchmark |

**If adopted**, `run/pilot/OPS.json` records the decision with a timestamp before any further unit launches. All later units run with 48000 MB; earlier units keep their recorded setting.
**If not adopted**, the frozen 20000 MB stays.

**Monitoring.** `tools/memmon.sh` logs swap, the free-memory percentage and the four largest Python RSS values every 30 s to `run/pilot/MEMORY_MONITOR.log` for the whole release. If swap use grows, launching is paused by hand and the event is reported.

## 3. Smoke-test checks (after R1–R4, before Tier 1)

| Check | Requirement |
|---|---|
| Geometry and mapping | The ISR input is the build start with core atoms 0–5 = N1 C2 N3 C4 C5 C6. R0 bond graph = RDKit graph. Every REF cation carries its proton on the declared N; graph preserved |
| Electronic states | Stage-23 setup checks S1–S4 (all_pass). Every REF unit is L_geo-stable with L_E gap ≥ 1 eV |
| Reference properties | The actuator is reported as found, with no assumption that it is the ring angle. Clamps are held. The parent symmetry is \|δ_rel(N3−N1)\| ≤ 0.1 kJ/mol |
| Cost accounting | The ISR setup ledger (16-core stencil) and the unit ledger are both counted in `Budget.spent()` |
| Output integrity | Every `result.json` is complete; no `.tmp` files remain |
| Restart | A second `release1.py run` launches nothing that is complete (ledger unchanged). Interrupted-unit handling was demonstrated in the dry-run suite (D4); it is not deliberately provoked on live QM |

## 4. Reporting rule

The Release-1 report keeps six things separate:
- ISR-predicted geometry;
- observed geometry;
- measured net N;
- predicted A_pred;
- (not measured in Release 1) the counterfactual A;
- (not performed) E1 certification.

Tier-2 hits are E1_CANDIDATE_UNCERTIFIED or E2_CANDIDATE_UNCERTIFIED only.

## 5. Smoke-test findings and fixes (2026-10-22, after the first live run; dated, nothing earlier rewritten)

The first live R1 run (11:32-11:35) completed the R0 optimisation and R0 state definition and then stopped with STOP_R1_FAILED.

1. **Defect (mine):** `isr_setup_wrapper.py` had no `if __name__ == "__main__":` guard. The frozen Stage-23 stencil uses a spawn-based process pool, which re-imports the main module in every worker, so each worker re-ran the setup and the pool broke (BrokenProcessPool). No stencil point was written. **Fix:** the body is moved into `main()` behind the guard. Stencil workers need only the inherited STAGE23_* environment variables, which are unchanged (verified against `s23_setup.stencil_point`).
2. **Defect (mine):** `Reference.run_isr_setup` did not pin the thread count, so the R0 phases ran on about 11-13 cores while the Stage-23 ledger allocated them at 4 threads. **Fix:** OMP/MKL/OpenBLAS are set to 4 threads for the setup process. The stencil keeps its 4 workers x 4 threads, ledgered at 16. **Accounting:** an ADJUSTMENT row in `run/pilot/ledger.jsonl` re-allocates the two R0 units at all 18 cores, so the budget is not understated.
3. **Checks that passed:**
   - R0 state checks S1-S4 all pass.
   - The automatic max-f- atom was N1, tied with N3 to 2 x 10^-7 e (symmetric parent, as expected). The protocol override to N3 (index 2) is recorded as react_atom_auto/react_atom_override.
   - f-(N3) at R0 = 0.2085.

The run resumes from the checkpoint: R0.xyz and r0_state.json exist and are not recomputed.

## 6. Scheduler defect on loss of AC power (2026-10-22, during Tier 1; dated, nothing earlier rewritten)

At 12:56 the machine switched to battery while the last Group-1 Tier-1 units (T1_T03_s1/s2) were running.

1. **Defect (mine):** when the scheduler was off AC, it waited 30 s and then left its launch loop. Once no unit was running, it treated this exactly like "dependency unmet" and **abandoned the phase**.
   - Effect: T1 of T04, T05 and T06, T1SP of Group 1 and T2 of Group 2 were not launched.
   - Nothing was marked for them: no result, no NOT_RUN_BUDGET, no ledger row.
   - The driver then reached the benchmark gate and stopped with an exception (StopIteration in `neutral_seeds`, because the T01 kept neutral was undecided).
   - No QM result was lost or altered: 22 Tier-1 units and 2 T1SP units are complete, and every one is DONE.
2. **Fix:**
   - `units.py`: an AC wait counts as progress, so the scheduler keeps waiting on battery and never abandons a phase.
   - `release1.py`: a phase must be complete (every unit has a result) before anything that depends on it is planned. Otherwise the driver stops with STOP_INCOMPLETE and the missing uids are logged.
   - New dry-run test D15 (three simulated battery checks at launch) verifies the AC waits are recorded and every unit still runs. The suite is now 37/37; regression is 39/39.
3. **Sleep:** pmset shows a DarkWake ('Software Sleep') from 12:19:51 to 12:54:15 while on AC under `caffeinate`. Every unit in that window ran at CPU/wall 3.78–3.81 of 4 threads, so computation was not suspended. The sleep overlap per unit is reported in the Release-1 report.

The run resumes from checkpoint. Order, candidates, criteria and budget are unchanged.

## 7. Operational scheduler amendment: battery-aware launch policy (2026-10-22, your instruction; dated, nothing earlier rewritten)

You asked that Release 1 no longer require continuous AC power. This replaces the AC-only launch requirement of the Release-1 approval with the policy below. It changes only **when a new unit may start**.

**Unchanged:** chemical identities, QM parameters, acceptance criteria, the execution order, the candidate list, budget and strict reservation, restart/immutability guarantees, the integrity checker, and every completed result.

**Policy** (`isr31/units.py: launch_permitted`; constants frozen here)

| Power state | New launches |
|---|---|
| AC | normal |
| Battery ≥ 50 % | normal |
| Battery 25–50 % | only inexpensive units (projected < 0.05 allocated core-h); expensive launches pause |
| Battery < 25 % | none |
| pmset unreadable | none (wait) |

**Rules**
- Running units are never signalled, stopped or killed because the power state changes. The scheduler has no kill path (test D17).
- A unit that cannot launch blocks the units after it, so a power wait never reorders the frozen execution order and never skips a unit.
- Launching resumes automatically once the policy allows it: battery back to ≥ 50 %, or AC restored. The check runs every 30 s.
- The driver's own launches (ISR setup, memory benchmark) use the same policy (`release1.wait_power`).
- Each wait episode is recorded in `PLAN.json → power_waits`: state, reason, units running at the start of the wait, and duration.
- Each unit records `power_start` and `power_end` in its result and ledger row. The memory benchmark records the power state of both of its runs.
- macOS Low Power Mode is off (`powermode 0`).

**Sleep**
- On battery, `caffeinate -i -m` still prevents idle sleep. `-s` applies only on AC, and closing the lid on battery sleeps the machine.
- A unit suspended by sleep resumes on wake. Its allocated core-h (wall × threads) stays binding: this over-charges and never under-charges.
- The overlap with pmset sleep intervals is reported per unit in the Release-1 report.

**Tests:** dry-run suite 52/52, regression 39/39. The section-6 test D15 is replaced by:

| Test | Covers |
|---|---|
| D15 | the policy table and live pmset parsing |
| D16 | AC → battery 70 % → 40 % → 20 % → 55 % across a whole mock G1 flow: waits recorded, no launch below the floor, nothing abandoned or marked, flow completes |
| D17 | power drops to 10 % while units run: they are never signalled and finish; later launches wait for ≥ 50 % |
| D18 | interruption during a low-battery wait: nothing marked; the restart repeats no unit, leaves completed results byte-identical, and completes |
| D19 | pmset sleep-interval parsing and the overlap with a unit |

**Mutation check:** restoring the section-6 defect (a wait abandons the phase) makes D16, D17 and D18 fail. Code was restored and hash-verified, and the suites were re-run.

## 8. Budget amendment R1-B2 and the Tier-2 G1 launch guard (2026-10-22, your approval; recorded separately from the scientific freeze)

**Approval:** the absolute ceiling rises from 65.0 to **77.0** allocated core-h, and the strict reservation threshold from 64.5 to **76.5**. The record is `run/pilot/BUDGET_R1B2.json`. `APPROVAL.json` is unchanged.

**Justification:** to complete the prospectively frozen Release-1 cohort, including the T06 chemistry control. Group-1 cations, measured during this release, need 11–37 optimisation steps; the frozen model assumed 11 (central) and 17 (high).

**Unchanged:** libraries, execution order, ISR predictions, QM parameters, acceptance criteria, matched references, negative controls, and every completed result. No molecule or calculation is added.

**Guard** (`release1.guard_fns`, `Scheduler(committed=..., guard_stop=True)`; Tier-2 G1 only)

*Upper bound UB(unit)* = 1.10 × [steps_max × t_step(nbf_svp) × r_step + t_stab(nbf_svp) × r_stab + t_SP,in-core(nbf_aug) × r_sp] × 4 threads.
- The component times come from the frozen cost model.
- Each ratio r is the **maximum** measured/model ratio over the completed Group-1 Tier-2 units run at 48000 MB (16 calibration units, listed in the JSON).
- steps_max is the largest measured Group-1 cation step count (37); for neutrals it is twice the largest neutral count (4).
- **T06 cations** use the Q06 (4-OMe pyrimidine) slow-SCF ratios instead: stability ×10.75, single point ×30.09. T06 is the methoxy analogue, so its SCF may be equally hard.
- The constants were frozen at amendment time and are not refitted during the run.

*Committed cost of a running unit* = max(UB, 1.10 × allocated core-h elapsed so far).

*Launch rule:* spent + Σ committed(running) + UB(unit) ≤ 76.5.
- If a unit does not fit while other units run, it waits, because those units usually finish below their committed cost.
- If it still does not fit once nothing is running, it and every later queued unit are recorded as NOT_RUN_BUDGET (with the reason). Launches stop, the units stay in the denominator, and the release stops for review (STOP_BUDGET_GUARD).

**Running calculations are never terminated.**
- The previous driver was stopped between launches. Its two running units (T2_T03_N1_s1/s2) continued as orphans under their own `caffeinate -w`.
- The new driver **adopts** live unit processes: they are reserved at their committed cost, never re-launched and never signalled. This is new in `units.py` (`live_unit_pid`, `PidHandle`).

**Tests** (dry-run 58/58, regression 39/39):

| Test | Covers |
|---|---|
| D20 | waiting while running, then guard stop and marking; launching after running units finish |
| D21 | committed cost blocks a concurrent launch |
| D22 | adoption of a detached live unit without a re-launch |

A mutation check that removes the wait rule fails D21. Code was restored and hash-verified.

**Accounting:** allocated core-h (wall × threads) stays binding, with CPU core-h and wall reported separately, as before.
