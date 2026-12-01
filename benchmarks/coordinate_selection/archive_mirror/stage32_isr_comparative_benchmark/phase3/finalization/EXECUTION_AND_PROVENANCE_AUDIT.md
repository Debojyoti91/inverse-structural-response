# Execution and provenance audit — Stage 32 Phase III

Audit date: 2026-10-26 (local) / 2026-10-27 UTC. Auditor: independent finalization pass (Claude), separate from the Codex execution session.
**No QM was launched by this audit.** No SCF, optimizer, gradient, Hessian or stability calculation was run. `authorize_pilot.py`, `execute_pilot.py` and `qm_worker.py` were not invoked.

Method: `scripts/audit_execution.py` re-parses every raw PySCF log and recomputes every scalar with code that does not import the frozen evaluator. It rebuilds AO overlap matrices (one-electron integrals only, no SCF) to re-derive S², hole identity and occupied/hole overlaps from the stored orbital arrays, and re-hashes all recorded outputs and all frozen or historical manifests. Machine output: `data/EXECUTION_AUDIT.json` and `data/INDEPENDENT_UNIT_RECOMPUTATION.json`.

**Overall: all execution checks PASS (`all_execution_checks_pass = true`). No integrity failure was found.**

## The 18 required checks

| # | Check | Result | Evidence |
|---|---|---|---|
| 1 | Exactly 22 approved units executed | **PASS** | `runs/records.json` has 22 unique IDs, equal to the 22 IDs in `FROZEN_STUDY.json:units`, in the frozen order. There are exactly 22 run directories and no `PAUSED.json`. |
| 2 | Every unit has a final status | **PASS** | All 22 have `record.json`/`status.json` = `DONE` and worker return code 0. The frozen evaluator outcomes are 15 SUCCESS and 7 FAIL (all `TARGET_MISS`). |
| 3 | No unapproved QM | **PASS** | No `.out` or `.chk` file exists in Stage 32 outside `phase3/runs/<22 units>`. The Codex session log shows exactly one `execute_pilot.py --execute` invocation (started 01:18:49 UTC, ended 02:03:11 UTC). No Stage-32 QM process is running now. |
| 4 | Correct molecular system | **PASS** | Every record's atom list and order equal `FROZEN_STUDY.json:models`. Every per-unit input's `model` block equals the frozen model. |
| 5 | Correct reference geometry | **PASS** | Frozen R0 = `stage28/.../system.npz:r0` = `phase2/references/*.xyz` (max difference 0.0 Å). Every optimization's first SCF geometry equals R0 to ≤1e-8 Å. The reference units ran at R0 to ≤1e-8 Å. |
| 6 | Correct target and actuator | **PASS** | Each input's `prediction` equals its `FROZEN_PREDICTIONS.csv` row string-for-string. `constraints.txt` holds the frozen atom pair and clamp value (difference ≤1e-12 Å). The achieved clamp error is ≤8.8e-6 Å against the 1e-4 Å limit. |
| 7 | Consistent fixed-geometry vertical ΔSCF IP | **PASS** | For all 62 neutral/cation pairs (16×3 candidate points, 4×3 replica points, 2 references), both raw logs carry the same `[INPUT]` geometry to ≤1e-8 Å. IP = E(cation) − E(neutral) at that geometry. There is no cation relaxation. |
| 8 | B3LYP-D3(BJ)/aug-cc-pVDZ | **PASS** | Every property log (first molecular SCF block) shows `XC functionals = b3lyp`, `version=d3bj`, `basis = aug-cc-pvdz`, grid level 5, conv_tol 1e-10, conv_tol_grad 1e-7 and max_cycles 200. The constrained-optimizer logs were checked the same way (see `REPRODUCIBILITY.md`, QC). PySCF 2.14.0 and geomeTRIC are in the sealed environment (`phase3/ENVIRONMENT.json`). |
| 9 | Charge and multiplicity | **PASS** | Neutral: RKS, charge 0, 2S=0, 30 (acrolein) / 28 (vinylacetylene) electrons. Cation: UKS, charge +1, 2S=1, 29 / 27 electrons. All taken from the logs. |
| 10 | SCF convergence | **PASS** | All 289 recorded SCF calls returned `converged=true`. Each property log has exactly one molecular `converged SCF energy` line and no "SCF not converged". All 16+4 constrained optimizations converged in 4–9 steps (limit 80). Final grms ≤7.2e-5 and gmax ≤1.29e-4 Eh/bohr (limits 1.5e-4 / 2.5e-4); the energy and displacement criteria were also met. |
| 11 | Numerical precision | **PASS** | Fresh-guess vs continued endpoint: \|ΔE\| ≤2.0e-12 Eh, \|ΔIP\| ≤8.1e-11 eV (limits 1e-6 Eh, 2e-4 eV). Reference reproduction: \|ΔE\| ≤7.7e-13 Eh, \|ΔIP\| ≤9.3e-12 eV. The smallest decisive margin in the primary endpoint is 2.18 meV (acrolein gradient miss vs the 2 meV limit), about 10⁷ times the numerical noise. |
| 12 | Energies parsed correctly | **PASS** | The record energies equal the raw-log energies to ≤1e-8 Eh and the stored `.npz` energies. The independent recomputation of IP, signed error and deformation agrees with the frozen evaluator to ≤2.3e-11 eV and ≤3.0e-10 kcal/mol for all 22 units. |
| 13 | Failures retained | **PASS** | All 7 target misses (6 candidates + 1 replica) are retained with full logs, orbitals and traces. Nothing was deleted or rerun. |
| 14 | Replicas treated as numerical checks | **PASS** | The frozen evaluator scores only first planned candidate units. Replicas enter only the QC gate and the energy-resolution threshold (see `REFERENCE_AND_REPLICA_ANALYSIS.md`). |
| 15 | Allocated core-hours | **PASS** | Σ wall_s×4/3600 = **2.9533606944922206** core-h, identical to `runs/campaign_cost.json`, `RESULT_EXPORT_PROVENANCE.json` and the evaluator. Process CPU = 2.707 core-h. Serial wall time = 0.738 h. |
| 16 | Frozen and historical data unchanged | **PASS** | Re-hashed: Phase-II source data 592/592, frozen artifacts 29/29, Phase-I deliverables 25/25, Phase-III preparation seal 51/51, Stage 0–29 baseline 288,114/288,114, Stage-30 snapshot 799/799, Stage-31 release freezes 99/99. The original Nature manuscript (`~/Downloads/Inverse Structural Response — … — 2026-10-23.docx`, sha256 6e7be4e5…dc34d) and the revised copy (8a24426b…79e6bd) are unchanged. |
| 17 | Input/output hashes consistent | **PASS** | All 748 per-unit output hashes in `runs/*/OUTPUT_MANIFEST_SHA256.json` match, and no unlisted output files exist. Log hashes in the records match. Input hashes match the preparation seal. The authorization binds the Phase-II manifest (07d08674…) and preparation manifest (4254d8bc…), both unchanged. |
| 18 | No unintended duplication | **PASS** | Records are unique and run directories unique. Replica units are the four planned duplicates, and the replica inputs differ only in the optimizer's initial SCF guess (`atom` vs `minao`, verified in `optimization.out`). |

## Electronic-state diagnostics, re-derived from stored orbitals (no SCF)

For every half, endpoint and fresh point (and both references) I recomputed cation ⟨S²⟩, the ionized-orbital index relative to the neutral HOMO, and the minimum occupied-subspace overlaps and hole overlap against the preceding point, using the stored MO coefficients and freshly built AO overlap integrals. The largest difference from the recorded diagnostics is 7.1e-15. Ranges across the 16 candidate units: S²(cation) 0.758–0.765 (limit 0.80), hole always the HOMO, minimum occupied overlap 0.972 (limit 0.95), minimum hole overlap 0.998 (limit 0.90). The stability flags (neutral internal/external, cation internal) are **SOURCE-REPORTED** from the in-run PySCF stability analysis. They were not recomputed, because that would require new electronic-response calculations.

## Timeline

| Event | UTC |
|---|---|
| Phase-II freeze | see `phase2/SOURCE_DATA_MANIFEST_SHA256.json` |
| Phase-III preparation seal | 2026-10-27T01:03:00 |
| Human authorization record | 2026-10-27T01:18:49.32 |
| First unit start (REF_acrolein) | 2026-10-27T01:18:49.68 |
| Last unit completion (vinylacetylene_d2_3_p_REPLICA) | 2026-10-27T02:03:11.39 |
| Frozen evaluation `evaluation/RUN_001.json` | 2026-10-27T02:04:47 |

Units ran strictly serially (each start after the previous completion), one lane at 4 threads.

## Provenance findings that need disclosure (none alters a result)

1. **Interim unblinded looks during execution.** The Codex session ran the frozen evaluator on partial records four times while the campaign was still running (01:25, 01:32, 01:39 and 01:57 UTC). It saw the ISR successes and the acrolein gradient misses. It then edited reporting text in `export_results.py` (01:35, 01:45, 01:52, 02:02 UTC) and wrote `explore_model_residuals.py` (01:31 UTC). The controller was a single uninterrupted invocation with a frozen unit order. No unit, threshold, rank, target or evaluator line changed, and there was no early stop. The protocol forbids early stopping for apparent success but does not forbid interim looks. The looks are disclosed here because they make the reporting-layer text and the exploratory residual analysis **post hoc**, not prospective.
2. **`phase3/README.md` is stale.** It still says "prepared, not authorized … no run directory". It is part of the sealed preparation manifest, so it was deliberately left unchanged. `finalization/README.md` is the current navigation file.
3. **A promised manifest was never written.** `phase3/REPRODUCIBILITY.md` refers to a `MANIFEST_SHA256.json` that "seals final Phase-III outputs". That file was never created (Codex stopped first). `finalization/MANIFEST_SHA256.json` now seals the finalization outputs and records the hashes of all pre-existing Phase-III outputs as found.
4. **SCF-event count (289) vs nominal plan (130 property SCFs).** 289 = 130 property SCFs + 150 SCFs inside the 20 constrained optimizations + 9 spherically averaged atomic-HF solves for C/O. PySCF performs the atomic solves for `atom` initial guesses (reference neutral repeats and replica optimizers), and the patched kernel counts them. This is measured, not an anomaly.
5. **Integrity checks run by Codex were reproduced, not assumed.** `verify_execution.py` (`all_checks_pass = true`) and `check_integrity.py` (`all_named_hashes_match = true`) were confirmed independently by `audit_execution.py`, with stricter coverage: raw-log settings, geometry identity, orbital-derived state checks and the manuscript hash. Neither Codex script was rerun, because both write new files into the `phase3/` root.
