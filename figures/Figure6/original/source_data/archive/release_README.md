# ISR – KSI release: Wu–Boxer external benchmark and KSI claim audit

This is the publication material for the KSI parts of the ISR manuscript. Scientific development is frozen; this release only consolidates completed results.

| Folder | Content | Status |
|---|---|---|
| `validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark/` | first-order benchmark (top level) and second-order benchmark (`second_order/`): code, inputs, protocols, amendments, frozen predictions, raw evaluations, MK charges, geometries, SCF logs and densities, reports | **completed** |
| `manuscript/` | main-text paragraph, SI Section S20, limitations, claim audit, exact revisions, verified references, consolidated table and figure (with the script that rebuilds them) | ready for manuscript |
| `original_ksi_audit/` | claim audit of the original KSI section plus a SHA-256 index of the 16 evidence records it relies on (in the original working tree) | audit only; no new calculations |
| `incomplete/KSI_ISR_Minimum_Energy_Validation/` | paused minimum-energy extension: protocol, scripts, tested solvers, optimizer checkpoint | **incomplete; not evidence** |

## Results and verdicts (nothing hidden)

| Benchmark | Verdict | Basis |
|---|---|---|
| First order (linear) | **FAIL** | k = 78.50 ± 1.99 MV/cm/Å agrees within 3% with the published slope at a matched distance, but linear ΔF exceeds own DFT by 16% and 33% |
| Second order, literal pre-specified numerical gate | **NOT BENCHMARKABLE** | the DFT grid level-5 significance test failed on a 0.004% effect (Δk₂ = −0.008 ± 0.0024) |
| Second order, amendment-3 equivalence gate (post hoc, written before endpoints) | **PASS WITH QUALIFICATIONS** | second-order ΔF within +0.7% and −3.3% of own DFT; the reference differs from published (2.552 vs 2.48 Å; −64.7 vs −74.5 MV/cm) |

**Failures and amendments kept in the record:**
- first-order density criterion not met (fallback to 40 points/Å² applied);
- acetic-acid saddle superseded (`validated/.../raw/superseded_acetic_saddle/`);
- 10⁻¹² Eh SCF check unconverged (`second_order/raw/tightref_sp0_000_scf_1e-12_UNCONVERGED_200cycles.log`);
- about 15 min of evaluations lost when a run was stopped (amendment 1);
- integration-grid gate recast (amendment 3);
- earlier pipeline code archived (`second_order/raw/so_evaluate_v1_as_launched.py`).

This is an external **computational** benchmark. **No experimental validation is claimed.**

## Reproduce

**Environment:** Python 3.11, PySCF 2.14.0, NumPy 2.4.6, SciPy 1.17.1, geomeTRIC 1.1.1, Matplotlib 3.11.2 (macOS arm64, 18 threads). Set `WB_THREADS` to choose the thread count.

**Fast checks** (seconds; no quantum chemistry):
```sh
cd manuscript && python build_wu_boxer_table_and_figure.py   # rebuilds table + figure from released raw data
shasum -a 256 -c ../MANIFEST_SHA256.txt                        # integrity of every released file
```

**Full recomputation** (hours), run in `validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark/scripts/`.

First order:
1. `01_fragments.py`
2. `02_build.py`
3. `03_hopt.py A` and `03_hopt.py B`, then `03b_select_reference.py`
4. `04_evaluate.py grid`
5. `05_select_grid.py`
6. `04_evaluate.py fd 0.010 -0.010 0.005 -0.005`
7. `06_freeze_predictions.py`
8. `04_evaluate.py endpoint 0.10 0.20`
9. `07_report.py`

Second order, in `second_order/scripts/`:
1. `so_evaluate.py study <s> 40:30 [20:10 80:10]` for each stencil point
2. `so_stage1_decision.py`
3. `so_evaluate.py level5 <s> 40:5 --level 5`
4. `so_evaluate.py tightgrad 0 40:5 --tol 1e-10 --gtol 1e-8`
5. `so_freeze.py`
6. `so_evaluate.py endpoint <s> 40:30`
7. `so_report.py`

Evaluations are checkpointed and resume without recomputation. Use `caffeinate -i -s` on macOS. Measured cost: about 34 s per MK fit at 40 points/Å² and about 1–3 min per SCF.

**Not redistributed:** the publisher PDFs (see `validated/.../sources/SOURCES.md` for DOIs and SHA-256).

## Provenance

- First-order predictions frozen 2026-11-29T07:51Z, SHA-256 `ba0bac2d…`.
- Second-order predictions frozen 2026-11-29T21:09:30Z, SHA-256 `5e06576a…`.
- Endpoint records post-date both freezes, and the endpoint scripts refuse to run without the frozen file.
- All protocols are in their benchmark folders (`PRESPECIFIED_PROTOCOL.json`, `second_order/SECOND_ORDER_PROTOCOL*.json`).
