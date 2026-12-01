# Stage 32 Phase III — finalization (independent audit of the completed QM experiment)

**Status: complete. No QM was launched in this finalization.** The 22 authorized QM units were executed by an earlier session (2026-10-27 01:18–02:03 UTC, 2.9534 allocated core-h). This directory adds an independent audit, the remaining analysis, corrected figures, and reports. Phase I, Phase II, all `phase3` execution outputs, earlier Codex reports and figures, Stage 0–31 data and the manuscript are preserved unchanged and verified by hash.

> Note: `phase3/README.md` still describes the pre-authorization state. It is part of the sealed preparation manifest and was intentionally not edited. This file is the current entry point.

## Headline

Under the unchanged frozen evaluator: **ISR/compliance 4/4 vs normalized gradient 2/4 primary successes, D_S = +0.50 (`ISR_HIGHER_PRIMARY_SUCCESS`).**

- The advantage comes entirely from acrolein (gradient C2–C3 misses by −4.18/−4.28 meV against the 2 meV tolerance). Vinylacetylene is a tie.
- The predeclared bond-only universe gives D_S = 0.
- ISR selections are identical to conventional compliance.
- The secondary energy advantage in vinylacetylene is resolved but tiny (−0.031/−0.024 kcal/mol).
- No cost advantage is established.

Descriptive result on a two-molecule, disagreement-enriched panel. See `FINAL_STAGE32_SCIENTIFIC_REPORT.md`.

## Contents

| File | Content |
|---|---|
| `FINAL_STAGE32_SCIENTIFIC_REPORT.md` | Final report: verified results, interpretation and speculation kept separate |
| `EXECUTION_AND_PROVENANCE_AUDIT.md` | 18-point execution audit, timeline, provenance disclosures |
| `FROZEN_EVALUATOR_AUDIT.md` | Evaluator identity, rules, tests, `export_results.py` edit audit, reporting defects |
| `PRIMARY_ENDPOINT_RESULTS.md` / `PRIMARY_PAIRED_COMPARISON.csv` | Frozen primary endpoint, paired table |
| `SECONDARY_ENDPOINT_RESULTS.md` / `ENERGY_COMPARISON.csv` | Target error, energy, regret, chemistry, sign, reproducibility |
| `CANDIDATE_SET_SENSITIVITY.md` | Bond-only sensitivity; exploratory tolerance and recentering checks |
| `REFERENCE_AND_REPLICA_ANALYSIS.md` | Fresh references and replicas |
| `COMPUTATIONAL_COST_AUDIT.md` | Campaign cost, replay and historical-input accounting |
| `PHYSICAL_INTERPRETATION.md` | Exploratory odd/even and curvature decomposition |
| `SCIENTIFIC_CLAIM_AUDIT.md` | Claim-by-claim verdicts with numbers, sources, uncertainty, limitations |
| `LIMITATIONS.md` | Limitations |
| `NATURE_MANUSCRIPT_IMPLICATIONS.md` | Advisory only; manuscript untouched |
| `FIGURE_CAPTIONS.md` | Captions for `figures/FIGURE_1–5` (PDF + PNG + source CSV) |
| `COMPLETE_QM_RESULTS.csv` | All 22 units, every requested field plus source paths |
| `REPRODUCIBILITY.md` | Commands; what was re-derived |
| `MANIFEST_SHA256.json` | Hashes of this package and of all pre-existing Phase-III files; QC results |
| `data/` | Machine outputs: execution audit, independent recomputation, analysis summary, replica, reference, cost, mechanism, tolerance tables, frozen-test log |
| `evaluation/FROZEN_EVALUATOR_RERUN.json` | Re-run of the unchanged frozen evaluator, identical to `phase3/evaluation/RUN_001.json` |
| `scripts/` | `audit_execution.py`, `analyze_results.py`, `make_figures.py`, `qc_finalization.py` |

Evidence labels: **VERIFIED** (recomputed from raw logs or stored arrays), **SOURCE-REPORTED** (in-run record, not recomputed; only the PySCF stability flags and the Stage-28 cost ledger), **EXPLORATORY** (post hoc; never alters the primary endpoint).
