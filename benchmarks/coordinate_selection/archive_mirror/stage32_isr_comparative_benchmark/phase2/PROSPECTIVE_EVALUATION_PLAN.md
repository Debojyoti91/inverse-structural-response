# Prospective evaluation plan and record contract

Evaluator: `stage32_isr_comparative_benchmark/phase2/analysis/evaluate_results.py`. Machine study: `stage32_isr_comparative_benchmark/phase2/FROZEN_STUDY.json`. The evaluator reads JSON records and raw text logs and performs arithmetic/geometry checks. It has no SCF, optimizer, QM subprocess or job-launch capability.

## Future record contract

Supply a JSON list, one record per attempted unit with its exact frozen `unit_id`. Missing units remain NOT_RUN; duplicate/unknown IDs are rejected. Every attempted record includes `status`, measured `wall_s`, integer `threads=4`, and integer `n_scf`. Failed attempts retain these costs and their reason. Successful DONE records additionally provide:

| Field | Required meaning |
|---|---|
| `configuration` | Exact equality to `FROZEN_STUDY.json:configuration`; includes functional/basis/grid/convergence, neutral/cation methods, charges and spins |
| `symbols` | Exact original atom order |
| `points.endpoint` | Coordinates in Å, `neutral_E_Eh`, `cation_E_Eh`, and electronic `state` diagnostics |
| `points.half`, `points.fresh` | Same structure for candidate/replica units; half is (R0+endpoint)/2, fresh is identical endpoint geometry |
| Point raw provenance | `neutral_log`, `cation_log` as exact project-relative paths; their `neutral_sha256`, `cation_sha256` |
| Point `state` | Boolean neutral/cation convergence; numeric S²; numeric neutral/cation occupied overlaps; numeric hole overlap; integer `hole_from_homo=0` |
| `stability` | Boolean `neutral_internal_stable`, `neutral_external_stable`, `cation_internal_stable` |
| `optimization` | For candidates/replicas: `converged`, integer `steps`, measured final absolute energy/projected-gradient/displacement metrics named exactly as the frozen `convergence_*` criteria |
| Reference-specific diagnostics | `cation_state_gap_eV`, `neutral_repeat_energy_difference_Eh`, `cation_same_root_energy_difference_Eh`, with raw underlying state-search/guess records preserved |

Point fields use `geometry_A`, `neutral_E_Eh`, `cation_E_Eh`, and nested `state`. Overlap field names are `neutral_occupied_overlap`, `cation_occupied_overlap`, `hole_overlap`; spin is `S2_cation`. The producer must calculate these from the declared connected state comparisons, not invent “pass” flags. The stored reference branch and alternate-root search outcomes must remain auditable. The evaluator enforces reported state/optimizer diagnostics; it does not reconstruct wavefunctions from scalar log text. Their scientific provenance therefore still requires the future QM adapter and raw-record audit.

The actual raw neutral and cation logs must show converged SCF energies agreeing with the record within 1e-8 hartree and identical atom-indexed geometry within 1e-8 Å. Log hashes must match. A cation-relaxed geometry is rejected rather than silently converted to an adiabatic result. Energies must be total method energies with the frozen dispersion route. Real QM records cannot use the test-only bypass of raw-log verification exposed to the Python unit tests; the command-line evaluator always verifies logs.

Minimum completed SCF-call counts are five for a fresh reference and six independent property calls for a candidate/replica, in addition to recorded optimizer calls. Counts must record actual solves, including failed/restarted work, rather than infer exactly one call per optimizer iteration. Stability iterations and their cost belong to the allocation even when they are not separate SCF energy solves.

## Evaluation sequence

1. Verify every frozen source/artifact SHA-256 against the source manifest. Reject changed scientific inputs or evaluator code.
2. Validate IDs, configurations, costs, raw-log hashes, neutral/cation energies and geometry agreement. Invalid or technically incomplete records are not certified successes.
3. Apply reference, electronic-state, clamp, connectivity, alignment/locality and optimizer criteria. Recompute IP, deformation energy, signed target error and predicted-energy error from energies and frozen references.
4. Score first planned candidate results. Keep target misses, infeasibility and nonconvergence in all frozen denominators. Do not average with or replace by replicas.
5. Evaluate the four balanced replicas and common reference quality. Consistent documented scientific failures remain negative evidence; missing/discordant results make comparative inference inconclusive.
6. Compute primary paired target-success differences, molecular/sign counts and identical A/D outcome maps.
7. Compute secondary energy contrasts only for two successful selections. Compute complete-set regret only when the evaluated candidate oracle is resolved; otherwise mark it censored. Report energy-resolution and attained-target diagnostic conflicts.
8. Sum every unit's spent allocation and primitive calls. Missing costs make campaign totals lower bounds and prevent a complete efficiency claim. Label deployment replay as excluding historical derivatives and benchmark-only replica/oracle expense.

## Tests and future invocation

The frozen synthetic tests exercise primary ties despite lower energy, missed targets with favorable energy, missing controls, failed convergence/cost retention, reference drift, duplicate units, wrong charge/method/hole/spin definitions, common replica failures, reproducible negative outcomes, and rejection of neutral/cation geometry mismatch from hashed raw logs. Synthetic energies and pass flags are fabricated to test code only; they never enter retrospective or prospective scientific evidence counts.

After separately authorized QM and result preparation, the analysis-only command is:

```sh
/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B stage32_isr_comparative_benchmark/phase2/analysis/evaluate_results.py PATH_TO_QM_RECORDS.json --output stage32_isr_comparative_benchmark/phase2/evaluations/UNIQUE_NAME.json
```

The evaluator requires a new output filename under `phase2/evaluations/` and refuses overwriting. This is not a QM launch command and is not executed on prospective data in Phase II. No such data are created or simulated as research outcomes. The input-record hash, frozen study identity, unit outcomes and limited inferential scope are included in its output.
