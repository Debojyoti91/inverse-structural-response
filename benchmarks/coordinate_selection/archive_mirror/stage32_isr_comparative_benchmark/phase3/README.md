# Stage 32 Phase III — prepared, not authorized

**Preflight and execution preparation only. Zero new QM calculations.** Do not launch electronic-structure work until the user supplies exactly:

`AUTHORIZE STAGE 32 PHASE III 22-UNIT QM PILOT`

The prompt requesting preparation does not grant that authorization. No `HUMAN_AUTHORIZATION.json`, run directory, prospective result or claimed experimental success has been created.

The authoritative scientific records remain [the Phase-II protocol](../phase2/PROSPECTIVE_PROTOCOL_FROZEN.md), [machine study](../phase2/FROZEN_STUDY.json), [predictions](../phase2/FROZEN_PREDICTIONS.csv) and [22-unit plan](../phase2/FROZEN_UNIT_PLAN.csv). Phase III copies their numerical inputs into 22 separate configurations without changing a ranking, target, coordinate or acceptance rule. Phase I's older 20-unit proposal is preserved.

| Preparation artifact | Purpose |
|---|---|
| [PREFLIGHT_VALIDATION.md](PREFLIGHT_VALIDATION.md) | Scientific, numerical and operational checks; limitations |
| [PROTOCOL_INTEGRITY_REPORT.md](PROTOCOL_INTEGRITY_REPORT.md) | Recorded source hashes, historical integrity and provenance scope |
| [EXECUTION_PLAN.md](EXECUTION_PLAN.md) | Exact future execution sequence, failures and restart rules |
| [QM_JOB_MATRIX.csv](QM_JOB_MATRIX.csv) | Exact 22 units, clamp settings, predictions and per-unit budgets |
| [COMPUTATIONAL_BUDGET_CONTROL.md](COMPUTATIONAL_BUDGET_CONTROL.md) | Allocation accounting, reservations and aborts |
| [EXECUTION_AUTHORIZATION.md](EXECUTION_AUTHORIZATION.md) | Mandatory human gate; authorization currently absent |
| [ADAPTATION_LOG.md](ADAPTATION_LOG.md) | Copied functions, operational changes and evaluator wrapper |
| [INTEGRITY_CHECK.json](INTEGRITY_CHECK.json) | Machine-readable historical hash results |
| [PREPARATION_VALIDATION.json](PREPARATION_VALIDATION.json) | Original evaluator tests and operational tests |
| [ENVIRONMENT.json](ENVIRONMENT.json) | Existing interpreter and package versions |
| [ADAPTER_SOURCE_SHA256.json](ADAPTER_SOURCE_SHA256.json) | Original helper and inspected installed-API hashes |
| [PRIOR_OUTCOME_SEARCH.json](PRIOR_OUTCOME_SEARCH.json) | Scoped check for already completed prospective outcomes |
| [BOND_ONLY_SENSITIVITY.json](BOND_ONLY_SENSITIVITY.json) | Acrolein secondary, bond-only tie, declared before QM |
| [PREPARATION_MANIFEST_SHA256.json](PREPARATION_MANIFEST_SHA256.json) | Seal of this preparation; no execution approval |

`inputs/` contains the 22 exact configurations. Execution code is `authorize_pilot.py`, `execute_pilot.py`, `qm_worker.py`, `qm_helpers.py`, `optimizer_observer.py` and `pilot_common.py`. `evaluate_adapter.py` applies the unchanged frozen evaluator after future authorized work. All scripts and outputs remain under this directory.

The question is whether compliance-informed selection improves feasible vertical-IP target attainment when it disagrees with the normalized gradient selector. Conventional constrained compliance is exactly the same quadratic response as ISR. A lower harmonic energy is established mathematics; it is not a prospective result. Two molecules provide a bounded, deliberately enriched proof of concept, with no general statistical-superiority or total-cost claim.

Preparation checks do not include a QM smoke test. Runtime root reproduction, geometry relaxation, numerical reproducibility and target attainment remain unmeasured. The approved reference checks and balanced replicas will test them if execution is authorized. The Nature manuscript and historical files are untouched.
