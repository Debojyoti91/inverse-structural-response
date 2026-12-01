# Execution plan — awaiting exact human authorization

**This is a future plan, not an execution record.** The controlling scientific files are Phase-II `PROSPECTIVE_PROTOCOL_FROZEN.md`, `FROZEN_STUDY.json`, `FROZEN_PREDICTIONS.csv` and `FROZEN_UNIT_PLAN.csv`. The new `QM_JOB_MATRIX.csv` and `inputs/*.json` are exact operational projections of those files. No scientific setting may be changed after outcomes appear.

## Frozen selectors and candidates

The following ranks apply identically to both signs. Every delivery uses the same archived-H/g clamp calibration; the distinction is selection, not different electronic validation or different coordinate normalization.

| Molecule | ISR/compliance A=D, best to worst | Normalized-gradient B, best to worst | Frozen chemistry C |
|---|---|---|---|
| Acrolein | C1···C3; C2–C3; C1···O4; C3=O4 | C2–C3; C1···C3; C3=O4; C1···O4 | C3=O4 |
| Vinylacetylene | C1=C2; C2–C3; C3≡C4; C1···C3 | C2–C3; C1=C2; C3≡C4; C1···C3 | C3≡C4 |

Chemistry's other candidates are UNRANKED, not an invented total ordering. Its already frozen alternative selects carbonyl for acrolein and alkene for vinylacetylene. A/D are mathematically equivalent and reuse the same outcome; no extra D unit or claim of beating D is allowed. The lower-information gradient/chemistry selectors receive the common H/g calibration here, so this panel cannot establish cold-start computational savings. Nonlinear electronic-target optimization is outside the frozen matrix and must not be added as a new job.

ISR and gradient disagree on both molecules by design. The primary full candidate universe includes both acrolein nonbonded controls. Secondary bond-only sensitivity retains its two evaluated bonds; both selectors choose C2–C3 and tie. No candidate is removed based on QM outcome.

## Exact unit order

All targets are changes from the archived IP; reference and replica roles do not create extra target samples. Full-precision settings, energies and costs are in `QM_JOB_MATRIX.csv`. A “unit” bundles several electronic solves.

| Order | Unit ID | Role | Target change (eV) |
|---:|---|---|---:|
| 1 | REF_acrolein | Reference | 0 |
| 2 | REF_vinylacetylene | Reference | 0 |
| 3 | acrolein_d1_3_m | ISR/D | −.025 |
| 4 | acrolein_d1_3_p | ISR/D | +.025 |
| 5 | vinylacetylene_d1_2_m | ISR/D | −.025 |
| 6 | vinylacetylene_d1_2_p | ISR/D | +.025 |
| 7 | acrolein_d2_3_m | Gradient | −.025 |
| 8 | acrolein_d2_3_p | Gradient | +.025 |
| 9 | vinylacetylene_d2_3_m | Gradient | −.025 |
| 10 | vinylacetylene_d2_3_p | Gradient | +.025 |
| 11 | acrolein_d3_4_m | Chemistry | −.025 |
| 12 | acrolein_d3_4_p | Chemistry | +.025 |
| 13 | vinylacetylene_d3_4_m | Chemistry | −.025 |
| 14 | vinylacetylene_d3_4_p | Chemistry | +.025 |
| 15 | acrolein_d1_4_m | Control | −.025 |
| 16 | acrolein_d1_4_p | Control | +.025 |
| 17 | vinylacetylene_d1_3_m | Control | −.025 |
| 18 | vinylacetylene_d1_3_p | Control | +.025 |
| 19 | acrolein_d1_3_p_REPLICA | ISR replica | +.025 |
| 20 | acrolein_d2_3_p_REPLICA | Gradient replica | +.025 |
| 21 | vinylacetylene_d1_2_p_REPLICA | ISR replica | +.025 |
| 22 | vinylacetylene_d2_3_p_REPLICA | Gradient replica | +.025 |

Accounting: 2×2×4=16 candidate units, 2 references, 4 balanced A/B positive-target replicas =22. There are two molecular clusters and four correlated molecule/sign cells, not22 independent chemical samples.

## Future launch sequence

1. Receive the exact phrase specified in `EXECUTION_AUTHORIZATION.md`. Until then stop; no authorization JSON is issued.
2. Verify `PREPARATION_MANIFEST_SHA256.json` and the592 source/29 artifact hashes. If a critical mismatch appears, stop. Recheck historical hashes with `check_integrity.py` if execution is delayed or external changes are suspected; its output stays in Phase III. No frozen checker that writes into old stages is invoked.
3. Record the actual human approval with `authorize_pilot.py --phrase 'AUTHORIZE STAGE 32 PHASE III 22-UNIT QM PILOT'`, only after the user supplies it. This seals approval to the Phase-II and preparation manifests,22 units and the declared allocation limits.
4. Use `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B stage32_isr_comparative_benchmark/phase3/execute_pilot.py --execute`. The default invocation without `--execute` only displays the plan. One lane/four threads is used, within the frozen maximum of two lanes. No package installation, D1 execution, new derivative stencil or electronic Hessian is needed.
5. Run the two R0 reference checks, then the frozen unit order. A failed reference blocks that molecular block. Two infrastructure failures pause the campaign. A target miss, feasibility failure or scientific nonconvergence does not selectively suppress the opposing selector's next case. No early stop for apparent success.
6. After authorized work, from the project root call `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B stage32_isr_comparative_benchmark/phase3/evaluate_adapter.py stage32_isr_comparative_benchmark/phase3/runs/records.json --output stage32_isr_comparative_benchmark/phase3/evaluation/RUN_001.json`. This calls the unchanged frozen `evaluate(..., verify_logs=True)` and adds only the predeclared bond-only secondary analysis. No real outcome is evaluated now.

## Per-unit scientific sequence

Reference: fixed R0, two neutral guesses (minao and atom) and three cation starts (minao, HOMO-hole, MOM HOMO−1), all recorded. Require the frozen root, energy/IP reproduction, same-root repeat agreement, alternate-hole gap and stability criteria. No cation geometry optimization or reference reoptimization. This uses five planned property SCFs; internal atomic guess work is counted as actually performed rather than hidden behind a nominal count.

Candidate/replica: start from identical R0, neutral scalar-distance-constrained optimization, max80 steps with native frozen criteria. Main initial neutral SCF guess is minao; a balanced replica starts with atom. At the exact optimized geometry, evaluate vertical IP through neutral/cation pairs at half-path, endpoint and fresh endpoint: six property solves. Store orbitals and actual continuity/stability diagnostics. The half-path is `(R0+R_endpoint)/2` and is not a target-polishing opportunity. No new target, relaxed cation, alternate winning root or best-of-replicas substitution.

The producer stores configuration, symbols, exact geometries, energies, source/input hashes, raw neutral/cation logs, orbital NPZ files, PySCF checkpoints, actual primitive-SCF event counts, native optimizer metrics, stability results and process CPU seconds. The controller records wall×4/3600 allocation and hashes outputs. Invalid, nonconverged and timed-out work is retained with costs.

## Checkpointing, restart and duplication

Each unit has an exclusive directory and durable status. SCF-call starts are fsynced before a solve; point/orbital and optimization checkpoints are saved incrementally. The controller holds an OS file lock. Re-invoking the approved controller verifies and skips every terminal unit, including failures; it does not rerun it. A partially interrupted directory lacking its final record halts automatic restart for review; no free repeat is authorized. Campaign restart between completed units is supported. Restarting or rescuing a partially completed scientific unit is not included in the22-unit approval.

The two-technical-failure pause cannot be cleared by deleting failure records. Review and explicit further instructions are required. Completed output hashes are checked before reuse. Source directories and frozen records are never scratch locations. The worker checks human authorization and a controller-parent lease before importing PySCF. All worker temporary files are confined to its Phase-III run directory. Initial input metadata retains its frozen `execution_authorized=False` flag; the separate human approval supplies execution permission without editing that immutable metadata.

## Analysis after authorized execution

The unchanged primary endpoint is feasible target attainment within .002 eV for the first planned selected intervention. D_S=(ISR successes−gradient successes)/4, with both molecular counts shown. Both methods succeeding is a primary tie. Missing or discordant required QC produces INCONCLUSIVE inference, with the four-selection denominators retained.

Secondary energy comparisons require both selections to meet the common target/feasibility/state criteria. Use the frozen replica-derived resolution rule and actual-target normalization diagnostic, never favorable energy from a missed target. Preserve failures, censored oracle regret and all timing. Do not average replicas or rerank candidates. Report paired descriptive results for two selected molecules, target-sign sensitivity, full versus bond-only acrolein selection, chemistry sensitivity and A/D identity. The four geometry replicas cover positive targets; negative endpoints receive the same half/fresh electronic checks but no additional geometry replica. No extra units are inferred from that limitation. After all authorized jobs, generate the user-requested result tables, audits and figures under Phase III; none is fabricated during preparation. Do not update the manuscript.
