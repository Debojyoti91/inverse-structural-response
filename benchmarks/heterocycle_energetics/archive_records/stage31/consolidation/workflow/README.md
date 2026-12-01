# ISR-CDFT reproducible workflow (existing validated implementations only)

This package documents how to run the validated ISR-CDFT pipeline on a new system, and makes the evidence reproducible. It contains **no new mathematics**: every equation is evaluated by the frozen Stage 23 / 25 / 27 / 30 functions, called through `stage31/isr31`.

**Standing rules** (from the project, binding for any new run):
- write the criteria and freeze them by hash **before** any QM;
- never edit, rerun or overwrite a completed stage;
- resume interrupted units, never restart them;
- report failures as outcomes, never replace a molecule;
- keep allocated core-h (wall × threads) binding.

## 1. Environments

| Role | Interpreter | Lock file |
|---|---|---|
| QM and analysis | `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python` (Python 3.11.17, PySCF 2.14.0, geomeTRIC 1.1.1, NumPy 2.4.6, SciPy 1.17.1) | `env/rl_cdftrsp_conda_export.txt` |
| Tier 0 (graphs, conformer starts) | `/Users/ddas/opt/stage30_rdkit/bin/python` (RDKit 2024.09.6) | `env/stage30_rdkit_conda_export.txt` |
| Hirshfeld f⁻ (ISR target in the reference) | Multiwfn 2026.7.15 at `~/opt/multiwfn/src/build/multiwfn` (built from github digital-chemistry-laboratory/multiwfn-mac-build; set `OMP_STACKSIZE`) | build notes: `stage18/18C/OPTION1_REPORT.md` |

Reference machine: Apple M5 Max, 18 cores, 128 GB. Use `ISR31_MAXMEM_MB=48000`. Run 2 lanes × 4 threads. Keep AC power, the lid open and `caffeinate -i -m -s`.

## 2. Equation ↔ code map

| Quantity | Equation | Code (frozen) |
|---|---|---|
| R0, K (Hessian), J (property gradient) | FD of analytic gradients / property at ±0.003 Å | `stage23/scripts/s23_setup.py` (via `isr31/isr_setup_wrapper.py`) |
| ISR-1 | Q = K⁻¹Jᵀ(JK⁻¹Jᵀ)⁻¹Δ; ΔE = ½QᵀKQ | `stage23/scripts/s23_engine.py`; radicals: Stage-15 freeze §2, `scripts/` |
| ISR-2 / reduced ISR-2 | KKT of min ½QᵀKQ s.t. J_kQ + ½QᵀW_kQ = Δ_k (scalar radical form (K − λW)Q = λb), solved by homotopy from ISR-1; reduced form in a 3-D subspace | `stage22/scripts/fa_core.py`, Stage-24 algebra (`stage28/phaseB/s28b.py` reimplementation; never import `stage24/s24.py`) |
| Actuator retention, Δc* | r = cos²_{K⁻¹}(J, ∇c); minimum-strain clamp change | `stage25/s25_actuator.analyse` via `isr31/isr.actuator_screen` |
| s_B, Δδ⁺, τ | central difference of the clamp ladder; τ = ½Δδ⁺ | `isr31/isr.family_response` |
| A_pred, ρ | s_B·Δc; Δc/Δc* | `isr31/isr.predict` |
| N = A + C + R | same-composition counterfactual clamps | `isr31/decomp.py` |
| V1–V7, E1/E2 | Stage-30 benchmark §3, P4 Amendment-3 readings, σ-generalised | `isr31/certify.py`, `classify.py`, `evidence.py` |
| QM levels | L_geo B3LYP-D3(BJ)/def2-SVP; L_E B3LYP-D3(BJ)/aug-cc-pVDZ; L_M PBE0-D3(BJ)/aug-cc-pVDZ | `stage30/g0/code/g0.py` (verbatim Stage 27) |
| Thermochemistry | RRHO 250–400 K; qRRHO | `stage30/p4/code/p4.py` |

## 3. Applying the pipeline to a new six-membered azine family

1. **Define the family.** Copy `templates/family_TEMPLATE.json` and set the core labels, the two sites and the target/other site. Leave every number unset (status `PENDING_REFERENCE`): constants are never transferred between families.
2. **Write the library** (`library/<group>/library.csv`, atom-mapped SMILES with the core as map numbers 1–6, roles, negative controls). Write the frozen predictions (`PREDICTIONS.json`) and the criteria. Freeze everything by SHA-256 **before** any QM (pattern: `stage31/freeze/FREEZE_SHA256.json`).
3. **Register the family for the process:**
   ```python
   import sys; sys.path.insert(0, "stage31/consolidation/workflow"); import family_config as FC
   FC.register(FC.load("path/to/newfamily.json"))
   ```
4. **Tier 0** (RDKit env): `python -B -m isr31.cli build <group>`.
5. **Approval file**, then the family reference R1–R4 (`isr31/reference.py`): ISR setup, actuator screen, clamp ladder, parent Hessians, reference gate. **If the gate fails, the family stops.**
6. **Tiers 1–2** (`isr31.workflow.Campaign`, driven as in `isr31/release1.py`). Then **Tier 3a** (counterfactual block, gate) and **Tier 3b** (PBE0, Hessians, replica) as in `release2.py` / `release3.py`. Each is released separately, with a guard and a ceiling.
7. **Reports** are zero-QM and re-derive every number from the unit records.

Limits (see `../SOFTWARE_READINESS.md` §3): six-ring core; protonation at ring atoms; closed-shell; two sites; elements H C N O F Si S Cl in the cost model.

## 4. Commands that exist today (run from `stage31/`, `PYTHONPATH=$PWD`, `python -B`)

| Purpose | Command |
|---|---|
| Release 1 (reference + Tiers 1–2) | `-m isr31.release1 run \| bench \| status` |
| Release 2 (Tier 3a) | `-m isr31.release2 run \| status \| plan \| evaluate` |
| Release 3 (Tier 3b) and Q06-SENS | `-m isr31.release3 run \| status \| evaluate \| q06-run \| q06-evaluate` |
| Preflight / post-run checks | `tools/preflight_r2.py pre\|post`, `tools/preflight_r3.py pre\|post` (run each in its own shell command: the process check self-matches a shell whose command line contains `isr31.release`) |
| Integrity of Stages 0–30 | `tools/integrity31.py verify` (writes under `run/integrity/` only) |
| Family JSON self-test (zero QM) | `consolidation/workflow/family_config.py selftest` |
| Evidence index (zero QM) | `consolidation/workflow/build_evidence_index.py` |

**Do not re-run** `tests/test_regression.py` or `tests/test_pipeline_dryrun.py` inside the project: they overwrite hash-frozen outputs in `run/tests/`. Copy the package to a scratch directory first.

## 5. Radical (L1) workflow

- Tier 1 (R0, K, b, κ_ω): `scripts/run_stage16_tier1.py tier1 --joblist <csv> --index i`, or the SLURM array in `stage16/prospective/cluster/`. Then `stage16p_qc.py`.
- W tensors, ISR-2, the event layer and nonlinear fallback: Stage 11–17 drivers, as documented in their protocols. Cost: W needs 4M² single points; practical to about 9 atoms on this workstation.

## 6. Known gotchas (collected from stage reports)

- PySCF per-cycle log lines print the DIIS-extrapolated LUMO, not the final one. Never rebuild η/ω from logs.
- Multiwfn `CDFT.txt` rounds charges to 4 decimals; parse the raw 8-decimal "Hirshfeld charge of atom" lines.
- Without `psutil`, `lib.current_memory()` returns 0. In-core vs direct SCF depends only on `max_memory` (nbf⁴ bytes ≤ max_memory). Never extrapolate a cost fit across that boundary.
- Spawn-based pools re-import `__main__`; guard every driver.
- Importing `stage18b_worker` installs a write guard. Importing `fa_core` redirects Stage 20–22 run paths (call `FA.set_run`). `s24.py` rebinds `X.STOP_ALLOC`. `s23_core` reads `STAGE23_SETUP_ROOT` at import, so use a fresh process.
- `ps | grep "[x]name"` still matches the calling shell when the name appears elsewhere in its command line.
- `caffeinate -s` does not prevent clamshell sleep on battery. Check `pmset -g log` with `isr31/ops2.parse_pmset`; the frozen `cost.SLEEP_RE` collapses sleep intervals.
- Boltzmann averages must first deduplicate converged-identical conformers (`io.same_structure`).
- A verifier that writes must never be re-run after its stage closes; use read-only checks.

## 7. Evidence index

`EVIDENCE_INDEX.json` / `.csv` list the 51 result files behind every manuscript claim and figure, with SHA-256 hashes. Re-run `build_evidence_index.py` and diff to confirm nothing cited has changed.
