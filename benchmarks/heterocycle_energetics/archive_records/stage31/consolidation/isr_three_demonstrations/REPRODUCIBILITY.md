# Reproducibility

Written 2026-10-26. Applies to Phase 1 and Phase 2 of `stage31/consolidation/isr_three_demonstrations/`.

## 1. Guarantees

| Item | State |
|---|---|
| New quantum-chemical calculations | **none** (no SCF, optimisation, Hessian, stencil or Multiwfn run) |
| Files written outside this directory | **none**. `analysis/common.py` refuses any write outside it. A filesystem search for files modified during the session outside this directory returned 0 |
| Archived inputs read | **217** files; SHA-256 recorded in `MANIFEST_SHA256.json` and re-checked at the end of `run_all.sh`. All unchanged: **True** |
| Determinism | a full re-run of `run_all.sh` reproduced every CSV and JSON output byte-for-byte. PDF/PNG figures embed creation metadata, so they are compared visually, not by hash |
| Predeclaration | `POLE_RULE_PREDECLARATION.md` is read-only, SHA-256 `aebc5f5df0040eae46befa0b74f3a569a1237c4840443c30e813f94ebb3d003a`, checked by `analysis/a3_pole_rule_stage17.py` before it runs |

## 2. Environment

- Python: `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python` (3.11), always with `-B` (no bytecode written).
- numpy 2.4.6, scipy 1.17.1, matplotlib 3.11.2.
- geomeTRIC 1.1.1 is imported only by the archived Stage-25 code; it is not needed here.
- PySCF is not imported by the analysis; its constants are copied. Project constants: 1 Eh = 27.211386245988 eV; 1 bohr = 0.52917721092 Å; 627.509474 kcal mol⁻¹ Eh⁻¹.
- Mass convention of the archived normal modes: integer nominal masses (PySCF `atom_mass_list()` default). NᵀMN = I to ≤ 2×10⁻¹⁵ for both molecules.

## 3. How to reproduce

```
cd stage31/consolidation/isr_three_demonstrations
./run_all.sh
```

Order: `evidence_checks.py` (Phase 1) → `a1_case1.py` → `a2_case2.py` → `a3_case3.py` → `a3_pole_rule_stage17.py` → `update_ledger.py` → `fig1_case1.py`, `fig2_case2.py`, `fig3_case3.py` → `make_manifest.py`. Total CPU time is under one minute.

## 4. Conventions that matter for re-use

1. **Coordinates.** Q are mass-weighted normal-mode amplitudes (bohr amu^½); x[Å] = r0[Å] + (N·Q)[bohr] × 0.52917721092. K is diagonal in Eh bohr⁻² amu⁻¹.
2. **Orbital energies.** ω and f⁻ are recomputed from stored final-SCF quantities: fingerprint α HOMO/LUMO, raw 8-decimal Multiwfn Hirshfeld lines and the final `converged SCF energy` line. They are never taken from SCF iteration logs, where the logged LUMO is DIIS-extrapolated.
3. **Displacement metrics.** Eckart-frame |N·Q| (this work) and unweighted-Kabsch-aligned displacement (Stage-23 `structure_metrics`) differ slightly; both are reported.
4. **Energy ratios.**
   - Stage-23 ratio: [E(continued SCF at the predicted structure) − E(R0)] / (Δ²/2κ).
   - Stage-25 certification ratio: E_QM / (½qᵀKq of the Eckart-projected QM-relaxed structure).
   - Stage-25 pre-QM ratio: E_QM / (ΔE_ISR/r).
5. **Pole metrics.** These are the `stage12_common.safety_metrics` definitions: pole margin min|1 − λΛᵢ|, cond(K − λW) from singular values, ‖q₂‖/‖q₁‖ in mass-weighted mode coordinates.

## 5. Key archived sources (SHA-256; the full list of 217 is in `MANIFEST_SHA256.json`)

| File | SHA-256 |
|---|---|
| `stage23/setup/triazine124/system.npz` | `4115f01a0f7e90948d135cd5f5ef02e2d8f75721123d1152df533525cc499e3d` |
| `stage23/setup/triazine124/system.json` | `504cdc0322f135ede17e9002b11954f6b9f92829c123b43b54c8118b4f16900d` |
| `stage23/freeze/FREEZE_SHA256.json` | `f73bbcb64b0bd5e589d6d2b85a36acf3b7dc3f7057afe79ae28b3e5f177a5a37` |
| `stage23/run/challenges/triazine124_scalar_p/challenge.json` | `d3d31c1d16b35449b681a0c2003d0504068a192077caf69ddcee2e3709e080ea` |
| `stage23/run/challenges/triazine124_scalar_m/challenge.json` | `38d3f11b00960711be3ec387d9d3981260ac760cd5d7e7e40b5f502d276b8813` |
| `stage23/setup/triazine124/r0_qm/mwfn_r0/N.wfn.multiwfn_stdout.log` | `c0a40d062478db890408542d13ce21bb6daecd6bb9a233e96624bdcbe9d40646` |
| `stage23/setup/triazine124/r0_qm/mwfn_r0/N-1.wfn.multiwfn_stdout.log` | `272858d3a7318ae0d195e72a0024dd24ce8067586059351d20564c932b97cc02` |
| `stage23/run/challenges/triazine124_scalar_p/isr1/qm/s1.00_mwfn/N.wfn.multiwfn_stdout.log` | `83d150329fd2ca55a0a62f7aaea5508b1e4839666cebec1b493a0d318e5e4d00` |
| `stage23/run/challenges/triazine124_scalar_p/isr1/qm/s1.00_mwfn/N-1.wfn.multiwfn_stdout.log` | `b2ad96d3720ecd1c67e76c41bf9d01fe56d776220cd96f7dae30d5d6207d7612` |
| `stage23/run/challenges/triazine124_scalar_m/isr1/qm/s1.00_mwfn/N.wfn.multiwfn_stdout.log` | `8dad85c58cb1398bb19bd9a4fe1976ff8209456d8cf9fdf9d06987e4150ec490` |
| `stage23/run/challenges/triazine124_scalar_m/isr1/qm/s1.00_mwfn/N-1.wfn.multiwfn_stdout.log` | `60843143ef9b88353ef70d812886d0e366d337f7b9af0794324d278d57dc8ccd` |
| `stage23/setup/triazine124/r0_qm/n0.out` | `df7b891f984fe9dadde38d2a06373346cab218dd4a08b485a9e9456459d89e1d` |
| `stage23/run/challenges/triazine124_scalar_p/isr1/qm/s1.00_N.out` | `255860feb0ba458dc5da705b175b0d3503ada6de80f30371a5a8cd30b2f951ba` |
| `stage23/run/challenges/triazine124_scalar_m/isr1/qm/s1.00_N.out` | `1b397b4b609f77286328bf7a2181c884cdb1e7cbcc408672318a00d24dba9afa` |
| `stage23/run/CHALLENGES.csv` | `f26c7381ad4963d65bb84caa82ce0011dc8aa4ddc93a0ba63ab80edae06538fe` |
| `stage25/run/ACTUATOR_SCREEN.json` | `8f4a1c72a0832fc539c5d6db243bfae8d35d28c0311fe101ef4c0b15732987bf` |
| `stage25/run/demo/triazine124_p_full/demo.json` | `fba7c2a553fd386a9730b0d4255b89d7475a8dfc7227551418aa1a2405de9129` |
| `stage25/run/demo/triazine124_m_full/demo.json` | `160b5ba48b7e78678751e6a302a14723c4157887d78d630172e1a8e06a372312` |
| `stage25/run/demo/triazine124_p_isr_value/demo.json` | `efc1766a12e8431846d7d2add5951e9c7560b22ecfb36f9dffb18bfcd0180ec4` |
| `stage28/selection/SELECTION.json` | `4cf83aaebd345d86863bfb4ddba0aceac69dcb1e53a42b262060e31df9f6df51` |
| `stage10/screening/methylaminyl/stage1/K_modes.npy` | `d1fec00a2865b233482562fb9b612ed448391ae9b1a0dca5ce27a5cdbc695620` |
| `stage10/screening/methylaminyl/stage1/b_omega_modes.npy` | `fc300a1d469734220a9b58ab14c4b99e0be6bd6c299b74bf5e643861a69dfe58` |
| `stage10/screening/methylaminyl/stage1/normal_modes.npy` | `69bdcfad24129d46f7e6183d65122a44cbba34650cf99389318bc149392d5db3` |
| `stage11/methylaminyl/W_omega_modes.npy` | `c42e9840638ca5856eecba740a4da9726a305e2a6cc7f58b8e3fdd834e6ea20c` |
| `stage11/methylaminyl/W_omega_modes_0.006.npy` | `085a90df07338413d90d59e5b5a219cb703897c1e01bd044b5e45dc4b7055a61` |
| `stage11/methylaminyl/targets/linear_m005.json` | `0248833c75642c4160065c6fda4a36f0fce641714a495222f47f042ec0bb01d1` |
| `stage11/methylaminyl/targets/linear_p005.json` | `24f22ed99ae3a249d405210e02e6c4eafc058d341ef4f5db14515eb0d34e8757` |
| `stage11/methylaminyl/targets/quadratic_m005.json` | `7bee68b14c331b7933614e047723d42ae2bf82ce08e1e35765f1ae4fd01e195f` |
| `stage11/methylaminyl/targets/quadratic_p005.json` | `e76b21a5d9a3f87a547b4833bec77ada5a446a64b66b62d817044e7a091f1188` |
| `stage12/model/stationary_roots.json` | `435c8a9c35f5807008b1c8fee56b0f180829f47172fc8790bd2b94494f5ded98` |
| `stage12/nonlinear_benchmark.json` | `8b05e86d3c4240dae26345188221bf0d162b3290c62ae561a8153059e6a27e4b` |
| `stage13/STAGE13_PREDECLARED_PROTOCOL.md` | `e604cbceaf488b8c8606ca7bcdc2d88fbe536eea049d62841d3bdc312aae0f7b` |
| `stage13/guard_outcomes.csv` | `f5aa732cef9ae4c965e0473a7dee733c65a499fe186b025ec3839154b6e81572` |
| `stage17/G5/path_table.csv` | `492646e403137c2a60c539a18550613fef6f2d33b3f635e45cc4ab1ba17bc8ce` |
| `scripts/stage12_common.py` | `a66e6297f833d141624abba74027e641d2a0ef8d0e47a67246d8bd4604ef6f4d` |

## 6. Directory index

| Path | Content |
|---|---|
| `FINAL_THREE_CASE_SCIENTIFIC_AUDIT.md` | final audit and answers |
| `CASE1_RESULTS.md`, `CASE2_RESULTS.md`, `CASE3_RESULTS.md` | per-case results |
| `CASE1_NUMERICAL_DATA.csv`, `CASE2_NUMERICAL_DATA.csv`, `CASE3_NUMERICAL_DATA.csv` | quantity, value, unit, source, record, method, status, limitation |
| `MODE_CHARACTER_ANALYSIS.md` | PED-based assignment of all 21 triazine modes |
| `POLE_RULE_PREDECLARATION.md` (read-only), `POLE_RULE_VALIDATION.md` | frozen-rule test on Stage 17 |
| `COMPARATIVE_INTERPRETATION.md`, `FIGURE_CAPTIONS.md` | synthesis; captions with verification summaries |
| `ERRATUM_PHASE1.md` | correction of the Phase-1 "2/4" statement |
| `EVIDENCE_LEDGER.csv` | Phase-1 columns unchanged + `phase2_status`, `phase2_note`, and P2-* rows |
| `figures/` | Figure 1–3, PDF (vector) and PNG (600 dpi) |
| `source_data/` | every number plotted |
| `results/` | machine-readable results with input hashes; `mode_characters.csv` |
| `analysis/` | all scripts |
| Phase-1 files | `CASE_SELECTION.md`, `GAP_ASSESSMENT.md`, `ANALYSIS_PLAN.md`, `CANDIDATE_INVENTORY.csv`, `evidence_checks.py`, `EVIDENCE_CHECKS.json` |
