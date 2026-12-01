# Frozen evaluator audit

**Verdict: the frozen evaluator was used, is unchanged, applies the frozen rules correctly, and its output is reproduced exactly.** The one reporting script edited late by Codex (`export_results.py`) changed presentation only. Reporting defects found in the Codex outputs are listed in §5 and are corrected only in this finalization directory. Originals are preserved.

## 1. Identity and re-execution

| Check | Result |
|---|---|
| `phase2/analysis/evaluate_results.py` sha256 | `502eac96…ecc5a1`, equal to the hash in the frozen manifest `phase2/SOURCE_DATA_MANIFEST_SHA256.json` |
| Adapter `phase3/evaluate_adapter.py` | Unchanged since the preparation seal. It loads the frozen module by path, calls `evaluate(study, records, verify_logs=True)`, and adds only the predeclared acrolein bond-only block and provenance |
| Re-run of the frozen evaluator by this audit | `finalization/evaluation/FROZEN_EVALUATOR_RERUN.json`. It is identical to `phase3/evaluation/RUN_001.json` apart from the adapter timestamp, and the records hash `509b4f73…` is identical |
| Frozen synthetic tests (12) | **12/12 pass.** They were run in a hash-identical scratch mirror so the frozen `phase2/analysis/` directory was not touched (the test creates a temporary directory beside itself). Output: `data/FROZEN_EVALUATOR_TESTS.txt` |
| Independent recomputation (separate code) | Same success/failure and same failure-reason list for 22/22 units. IP, signed error and deformation agree to ≤2.3e-11 eV and ≤3.0e-10 kcal/mol |

## 2. Rules applied, checked against the code

| Frozen requirement | Implementation in `evaluate_results.py` | Status |
|---|---|---|
| Targets ±0.025 eV relative to the **archived** reference IP | `error = ip − model['reference_IP_eV'] − target` (l.199). The fresh reference only verifies and does not recenter | Correct. Fresh − archived IP = −6e-12 / −9e-12 eV, so recentering would change no outcome (checked) |
| \|error\| ≤ 0.002 eV | `abs(error) <= criteria['target_tolerance_eV']` with 0.002 from `FROZEN_STUDY.json` | Correct, unchanged |
| Feasibility: clamp 1e-4 Å, displacement 0.15 Å, bond 0.05 Å, angle 5°, torsion 15°, pair 0.65 Å, plane 0.10 Å, connectivity | `geometry_failures` | Correct. Independent recomputation gives identical pass/fail |
| State: converged, S² ≤ 0.80, HOMO hole, overlaps ≥0.95/0.90, stability, fresh root | `state_failures`, stability loop, `FRESH_ROOT_MISMATCH` | Correct. All units pass |
| Optimizer within 80 steps, five convergence metrics | l.183–188 | Correct |
| Raw-log verification (hash, energy ±1e-8, geometry ±1e-8) | `point_values(..., verify_logs=True)` | Executed on all 62 neutral/cation pairs |
| Score only the first planned selection, with no fallback | `methods[...]` sums `by_candidate[...]` for the frozen role only | Correct. Replicas are never scored as selections |
| ISR and compliance share outcomes, no double counting | `selectors = {ISR: ISR, COMPLIANCE: ISR}`. D_S uses ISR vs GRADIENT only | Correct |
| D_S = molecule-weighted mean of paired differences | `success_fraction(ISR) − success_fraction(GRADIENT)`. With 2×2 cells of equal weight this equals ½Σ_m ½Σ_t ΔS | Correct (independently: +0.50) |
| Ties | A cell difference of 0 counts as 0, and the verdict uses a strict `> 0` | Correct |
| Inconclusive when data are missing or QC fails | Verdict requires `primary_complete and quality` | Both True here, so the verdict was resolvable |
| Replica QC (IP 2e-4 eV, E 0.005 kcal/mol, RMSD 0.002 Å) | `summarize` replica block. A consistent target miss counts as `REPRODUCIBLE_TARGET_OR_FEASIBILITY_FAILURE` | Correct. 4/4 pass |
| Energy comparison only when both selected states succeed | `paired = first['success'] and second['success']` | Correct. Acrolein cells are not compared |
| Resolution max(0.005, 2×max A/B replica spread in molecule) | l.291–292 | Correct. Spreads are ≤8.2e-10 kcal/mol, so the resolution is 0.005 kcal/mol |
| E/ΔIP² normalization conflict check | l.286–300 | Correct. No conflict in either eligible cell |
| Regret against the best verified feasible candidate, undefined for a failed selection | l.281–303 | Correct |

## 3. Fairness and integrity questions

| Question | Answer | Evidence |
|---|---|---|
| Thresholds changed after QM? | **No** | `FROZEN_STUDY.json` and the evaluator hashes are unchanged. The adapter and inputs carry the same criteria |
| Methods reranked? | **No** | Independent re-ranking from `FROZEN_PREDICTIONS.csv` retention and gradient scores reproduces the frozen orders exactly (`data/ANALYSIS_SUMMARY.json:frozen_rankings`) |
| Candidates replaced? | **No** | 16/16 candidate IDs executed exactly as frozen |
| Failed targets excluded? | **No** | All 6 candidate misses are in the denominators |
| Equivalent treatment? | **Yes** | Identical optimizer, calibration, settings, verification path and criteria for every candidate. Same per-unit code path |
| All candidates evaluated? | **Yes** | 16/16 complete. The oracle is complete in all 4 cells |
| Missing values remain missing? | **Yes** | No values are missing. Regret for failed selections is null, not 0 |
| Infeasible states counted as success? | **No** | None infeasible. The only failure mode is `TARGET_MISS` |
| Ties handled correctly? | **Yes** | Vinylacetylene cells are ties (both succeed). The bond-only acrolein cells are identical-choice ties (both fail) |

Rule-design note (not a defect): the frozen rule defines the vinylacetylene energy resolution from replicas that differ only in the optimizer's initial SCF guess. Those replicas reproduce at ~1e-9 kcal/mol, so the resolution falls to the 0.005 kcal/mol floor. That floor is a numerical-resolution rule. It does not estimate method or physical uncertainty (see `LIMITATIONS.md`).

## 4. Audit of the late `export_results.py` edit

Codex created `export_results.py` at 01:22 UTC, while the campaign was running, and patched it at 01:35, 01:45 and 01:52 UTC and finally at 02:02:36 UTC, 35 s before the final unit finished and shortly before its usage limit. I reconstructed each patch from the Codex session log (`~/.codex/sessions/2026/10/26/rollout-…01a17a6d….jsonl`, read only):

| Time (UTC) | Change | Scientific effect |
|---|---|---|
| 01:35 | Added `molecular_differences` and `positive_in_both`, plus a text sentence that the effect is not reproduced in both molecules | None. Arithmetic on evaluator counts; text only |
| 01:45 | Added a paragraph recalling the Phase-I CCO 8/9 vs ISR 7/9 evidence | None. Text |
| 01:52 | Reworded the authorization/no-new-derivatives sentence | None. Text |
| **02:02** | Added the `error_meV` helper and two columns (ISR and gradient absolute error, meV) to the Markdown table in `TARGET_ATTAINMENT_ANALYSIS.md` | **None. Presentation only.** It reads `absolute_target_error_eV` from the evaluator output and multiplies by 1000. I checked the printed values (0.096028, 4.181766, 0.527102, 4.279161, 0.008359, 0.246480, 0.000365, 0.238221 meV) against the evaluator |

`export_results.py` reads only `evaluation/RUN_001.json` and `runs/records.json`. It recomputes no success flag, error or energy. Its only arithmetic is integer differences of success flags and sums of wall×threads/3600. **It cannot alter a scientific outcome.** It was not modified by this audit.

## 5. Reporting-layer defects found in the Codex outputs (corrected copies here)

| Codex output | Defect | Severity | Correction |
|---|---|---|---|
| `PAIRED_SELECTION_COMPARISON.csv` | Column `primary_inference` repeats the pooled verdict `ISR_HIGHER_PRIMARY_SUCCESS` on every row, including the two vinylacetylene rows, where the cell outcome is a tie | Misleading if read per row | `PRIMARY_PAIRED_COMPARISON.csv` has a cell-level `outcome` and `favours` column |
| `FINAL_STAGE32_SCIENTIFIC_AUDIT.md` | `"replica": {"success": 3}` means target attainment of replica units (the C2–C3 acrolein replica reproduces the miss), not replica QC. Replica QC is 4/4 pass | Ambiguous | Stated explicitly in `REFERENCE_AND_REPLICA_ANALYSIS.md` |
| Several Codex reports | Boilerplate about incomplete or partial data ("A partial campaign's cost cannot be compared…", "when primary/QC data are incomplete") although data are complete | Confusing, no numeric error | Superseded by the finalization reports |
| `figures/FIGURE_1…`, `FIGURE_2…` | Legend label "Isr" (title-case bug). No key for the success/failure symbol. Absolute error hides the sign structure that explains the misses. Fig. 2 panels use different, non-zero-based y-axes | Presentation | Re-drawn as finalization Figs. 1–3 (signed errors, symbol key, zero-based energy axes) |
| `figures/FIGURE_3…` | The replica bar uses the gradient-method orange, colliding with the method colour code | Presentation | Finalization Fig. 5 |
| `phase3/README.md` | Stale ("not authorized") | Navigation | Left untouched because it is sealed. `finalization/README.md` supersedes it |
| `REPRODUCIBILITY.md` | Refers to a nonexistent `MANIFEST_SHA256.json` | Provenance gap | `finalization/MANIFEST_SHA256.json` |

All plotted values in the three Codex figures match the evaluator output (checked against `figures/FIGURE_TARGET_ENERGY_SOURCE.csv` and `FIGURE_EXECUTION_SOURCE.csv`). No numerical value in any Codex table was found to be wrong.
