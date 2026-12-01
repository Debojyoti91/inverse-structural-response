# Analysis plan: zero-QM post-processing for the three demonstrations

Written 2026-10-26. **Nothing in this plan has been run.** The only computation done so far is the evidence check in `evidence_checks.py`.

Every step below:
- is zero QM;
- reads archived files only;
- writes only into `stage31/consolidation/isr_three_demonstrations/`.

## 0. Ground rules

1. **Interpreter and output.** Use `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B` (no `__pycache__` writes). Each step is its own script `aN_*.py` and writes its own `aN_*.json` / `.csv`. Record the SHA-256 of every input read, as `evidence_checks.py` does.
2. **Imports to avoid.** Do not import modules with side effects:
   - `stage18b_worker` installs a write guard;
   - `fa_core` and `s24.py` rebind RUN paths;
   - frozen stage verifiers and `tests/test_regression.py` / `test_pipeline_dryrun.py` write into frozen directories.

   Re-implement any small formula instead.
3. **Orbital energies.** Never rebuild orbital energies from PySCF iteration logs: the logged LUMO is the DIIS-extrapolated value. Use result JSON, `.orbitals.npz` or checkpoints.
4. **Units.** K in Eh/(amu·bohr²) (diagonal, mass-weighted normal modes). b/J in property/(√amu·bohr). x_bohr = N @ Q. 1 Eh = 27.211386245988 eV = 627.509474 kcal/mol; 1 bohr = 0.529177210903 Å.
5. **Pre-declared readings.** Any classification or reading rule (only §3.4 needs one) is written to `PREDECLARATIONS.md` with a timestamp **before** the script that computes it is run. No threshold is tuned afterwards.
6. **Energies on separate axes.** Positive harmonic deformation energies (½QᵀKQ, Δ²/2κ) and signed reaction-energy differences (Stage 27 Δδ, Stage 31 A/C/R) are never plotted on one axis or added.

---

## 1. Case 1 — does ISR work? (1,2,4-triazine; supporting hydroxymethyl)

| Step | Calculation | Inputs | Output | Acceptance check |
|---|---|---|---|---|
| a1.1 | SHA-256 of `stage23/STAGE23_CRITERIA.md` and the other frozen files vs `stage23/freeze/FREEZE_SHA256.json`; list mtimes of the freeze, `setup/triazine124/system.json` and both `challenge.json` | stage23 | `a1_provenance.json` | all hashes match; freeze < setup < challenge |
| a1.2 | Re-parse the endpoint Hirshfeld charges (raw 8-decimal "Hirshfeld charge of atom" lines) for N and N−1 at R0 and both endpoints; recompute f⁻(N2) = q(N−1) − q(N), Δf⁻, closure. Collect the per-check certification values (root check ΔE, stability, hole overlap, ⟨S²⟩, occupied overlaps) | `stage23/run/challenges/triazine124_scalar_{p,m}/isr1/*`, `stage23/setup/triazine124/r0_*` | `a1_endpoints.csv` | Δf⁻ equals `achieved_delta.fminus` to ≤ 1×10⁻⁸ e; every check value inside its frozen limit |
| a1.3 | Extract the Stage-28 f⁻ scalar records (1,2,3-triazine, 1,2,5-thiadiazole): target, predicted, QM, closure, energy ratio, PBE0 value | `stage28/report/STAGE28_RESULTS.json`, `stage28/phaseB/` records | `a1_replicates.csv` | values equal the report §3.5 table |
| a1.4 | Bromomethyl (prospective radical alternative): recompute κ, Q₁, ISR-2 KKT residual and model Δω from stored K, b, W; read QM closures | `stage10/screening/bromomethyl/stage1/`, `stage11/bromomethyl/` | `a1_bromomethyl.json` | KKT residual < 10⁻¹²; model Δω = target to 10⁻¹⁰ eV |
| a1.5 | **ISR's own prediction of the ISR-1 miss** (hydroxymethyl; descriptive). With q₁(Δ) = (Δ/κ)K⁻¹b, predicted second-order miss m₂(Δ) = ½ q₁ᵀ W q₁ ∝ Δ². Compare with the QM ISR-1 closure at the six sweep targets; report the ratio and the residual (third and higher order) | `stage4/{K,b,W}`, `stage6/target_sweep_results.csv` | `a1_isr1_miss.csv` | descriptive only; no pass/fail. Report the sign agreement and the ratio at each target |
| a1.6 | Figure-1 data. (a) per-sign table for the triazine: target, prediction, QM, closure/band, ΔE_harm vs ΔE_QM. (b) hydroxymethyl sweep: \|closure\| vs Δ for ISR-1/ISR-2 with the 2 meV band and the a1.5 curve. (c) the C1-D replicates as points | outputs above, `EVIDENCE_CHECKS.json` | `fig1_*.csv` | each row carries its ledger status |

## 2. Case 2 — what does ISR teach? (1,2,4-triazine)

| Step | Calculation | Inputs | Output | Acceptance check |
|---|---|---|---|---|
| a2.1 | Mode-resolved compliance table for all 21 modes: ν_i, K_i, J_i, c_i = J_i²/K_i, c_i/κ, cumulative share, Q_i (ISR-1, +0.010 e), E_i = ½K_iQ_i², E_i/ΔE | `stage23/setup/triazine124/system.npz` | `a2_modes.csv` | Σc_i = κ to 10⁻¹²; E_i/ΔE = c_i/κ |
| a2.2 | Mode parity under the molecular plane: fit the plane to R0, reflect each mass-weighted mode vector, parity = sign of its overlap with the reflected vector. Confirm that the zero-coupling set = parity −1 | `system.npz` (r0, N, masses) | column in `a2_modes.csv` | the 6 zero-coupling modes are exactly the 6 parity −1 modes |
| a2.3 | **Mode characters.** Define internal coordinates: 6 ring bonds, 6 ring angles, 3 C–H bonds, 6 H in-plane bend angles, and out-of-plane dihedrals. Wilson B by central differences (ε = 10⁻⁵ Å). For each mode k, Δs = B·(N_k in Å). Report the top internal-coordinate contributions per unit Q and a normalised in-plane fraction table for modes 3, 18, 10, 9, 11, 4 | `system.npz` | `a2_mode_characters.csv` | B-matrix check: B·(rigid translation) ≈ 0 to 10⁻⁸ |
| a2.4 | **Retention recompute.** For every coordinate c in the a2.3 set: u_c = Nᵀ B_cᵀ (mode-space gradient of c); r_c = (u_cᵀK⁻¹J)² / [(u_cᵀK⁻¹u_c)(JᵀK⁻¹J)]; Δc_ISR1 = u_c·Q₁; Δc* = Δc_ISR1/r_c; ΔE_act = ΔE_ISR/r_c; force f_c = Δc*/(u_cᵀK⁻¹u_c) | `system.npz`, `stage25/run/ACTUATOR_SCREEN.json` | `a2_retention.csv` | ∠N1–N2–C3: r = 0.79558, Δc_ISR1 = 0.035567 rad, force 0.02709 Eh/rad, all to ≤ 10⁻⁵ relative; the ranking of the screen's top 8 is reproduced |
| a2.5 | Read the certification energy-ratio code in `stage25/s25_qm.py` and state its denominator. Report both the pre-QM ratio (0.987 / 1.013) and the certification ratio (0.995 / 1.004) with definitions | `stage25/s25_qm.py`, `PHYSICAL_CONTROL_RESULTS.json` | `a2_energy_ratio_definition.md` | the denominator reproduces 0.99457 / 1.00424 from stored values |
| a2.6 | Atom-resolved maps: (i) per-atom f⁻ gradient vectors from `gcart_fminus` (norm, in-plane direction); (ii) ISR-1 displacement field x = N Q₁ in Å; (iii) the actuator-route displacement from `best_single_setting.Q_full_target`; overlap cos between (ii) and (iii) in the K metric | `system.npz`, `ACTUATOR_SCREEN.json` | `a2_atom_fields.csv` | Σ_atoms gradient ≈ 0 (translation invariance 3.6×10⁻⁴ as recorded); K-metric cos² equals r |
| a2.7 | Cross-talk table: J_IP·Q₁ (±), QM IP (±), odd part, even part; and, if a W_IP or IP curvature record exists for the triazine (check the Stage-23/24 coupled records), compare the even part with ½Q₁ᵀW_IPQ₁ | `challenge.json` (±), `system.npz`; stage23/24 coupled records | `a2_crosstalk.csv` | odd part vs J_IP·Q₁ difference reported; no threshold |
| a2.8 | Contrast panel (hydroxymethyl): the same a2.1 table (9 modes) + parity/character of modes 2 and 9 by the a2.3 method; ISR-1/ISR-2 QM/harmonic energy ratios across the sweep | `stage1/*`, `stage4/*`, `stage6/*` | `a2_hydroxymethyl_contrast.csv` | Σc_i = κ; mode-9 character dominated by the O–H bond if the O–H assignment is correct |
| a2.9 | Figure-2 data: (a) compliance bar chart (c_i/κ vs ν_i, out-of-plane modes marked zero); (b) displacement arrows on the ring; (c) retention ranking of coordinates; (d) energy ladder: ΔE_ISR 0.302 → ΔE_act 0.380 (pred) vs QM 0.302 / 0.375 / 0.385 kcal/mol; (e) IP odd/even split | a2.1–a2.7 | `fig2_*.csv` | each element carries its ledger status |

## 3. Case 3 — when should we trust ISR? (methylaminyl; Stage-17 recurrence)

| Step | Calculation | Inputs | Output | Acceptance check |
|---|---|---|---|---|
| a3.1 | Provenance: mtime of `stage10/next_full_validation_cohort.csv` vs the first Stage-11 methylaminyl W point and the target files; read `stage11/frozen_stage10_input_sha256.json` and verify hashes | stage10, stage11 | `a3_provenance.json` | cohort < first W point < targets; hashes match |
| a3.2 | Mirror parity of all 12 tuning modes (W v = Λ K v, vᵀKv = 1): mirror plane from R0 (approximate Cs), reflect each mode vector, parity = overlap sign. Torsion weight of each tuning mode | `stage10/screening/methylaminyl/stage1/{K_modes,b_omega_modes,normal_modes}.npy`, `R0.xyz`; `stage11/methylaminyl/W_omega_modes.npy` | `a3_spectrum.csv` | reproduces Stage-12 §1 table (Λ to 10⁻⁴; parity ±1 for the two nearest poles; κ share 0.00063 / 0.00020) |
| a3.3 | Stationary roots of F(λ) = bᵀq(λ) + ½q(λ)ᵀWq(λ) − Δ, q(λ) = λ(K − λW)⁻¹b, in the spectral form. Bracket every interval between consecutive poles 1/Λ_i on a dense log grid; refine with Brent; classify each root by the inertia of K − λW. Compare with `stage12/model/stationary_roots.json` | as a3.2; `stage12/model/*.json` | `a3_roots.csv` | 6 real roots per sign at the Stage-12 λ values (≤ 10⁻⁶); the Stage-11 root has the lowest surrogate energy |
| a3.4 | **Out-of-sample sensitivity of the frozen Stage-13 guard on Stage 17.** For each of the 16 Stage-17 paths, take the full-space ISR-2 candidate record and apply the frozen rule: UNSAFE if pole margin < 0.1, or condition number > 1000, or \|q₂\|/\|q₁\| > 1.5. Cross-tabulate against the Stage-17 ISR-2 outcome (certified vs closure/locality/pole failure; the electronic-event path is reported separately). Also tabulate `poles_between_zero_and_lambda` descriptively. **Reading rule (to be written into `PREDECLARATIONS.md` before running):** sensitivity = UNSAFE among ISR-2 non-certified response failures; specificity = SAFE among ISR-2 accepted; the result is reported whatever it is; no new threshold is proposed from it | `stage17/run/radicals/*/candidates.json`, `stage17/G5/path_table.csv`, `stage13/STAGE13_PREDECLARED_PROTOCOL.md` | `a3_guard_stage17.csv` | metrics read from the record agree with path_table pole margins (≤ 10⁻⁶) |
| a3.5 | Pool separation table (Stage-12 §4) recomputed for the 10 Stage-7/11 radicals: margin, σ_min, cond, \|q₂\|/\|q₁\|, \|2nd/1st\|, κ share of the nearest pole, and the raw QM closure | stage7/stage11 per-radical arrays and targets; `stage12/model/pole_safety_metrics_all10.json` | `a3_pool.csv` | matches the stored metrics to 10⁻⁶ |
| a3.6 | Energy panel: harmonic ΔE (ISR-1, ISR-2), QM ΔE at the ISR-1 / ISR-2 endpoints, nonlinear minimum, for both signs. Plus the torsion angle of each structure (H–C–N–H mean dihedral) from the stored geometries | `stage11/methylaminyl/targets/*`, `Rstar_*.xyz`, `stage12/benchmark/result_*.json` | `a3_energy.csv` | QM values equal `EVIDENCE_CHECKS.json`; dihedral of the benchmark = 60.36° / 0.47° |
| a3.7 | Figure-3 data: (a) closure bars ISR-1 vs ISR-2 (both signs, band); (b) F(λ) with poles, roots and λ_lin; (c) torsion amplitude of q(λ) vs λ; (d) energy panel; (e) structure overlay R0 / ISR-1 / ISR-2 / benchmark; (f) Stage-17 recurrence and guard panel (a3.4) | a3.2–a3.6 | `fig3_*.csv` | each element carries its ledger status |

---

## 4. Manuscript-ready tables to assemble (after §1–3)

| Table | Content | Status labels |
|---|---|---|
| T-C1 | Triazine ±: target, Q summary (rms, max atom, Δ∠N1N2C3), Δf⁻ predicted / QM, closure, ΔE harmonic / QM, IP drift; hydroxymethyl +0.05 ISR-1 / ISR-2 row; Stage-28 replicate rows | per cell |
| T-C2 | 21-mode compliance + character table; top-8 retention table; actuator predictions vs QM | per cell |
| T-C3 | Methylaminyl ±: ISR-1 / ISR-2 closures, λ, margin, cond, inflation, torsion share, energies (harm / QM / benchmark), event status; Stage-17 recurrence rows with guard labels | per cell |
| T-Eq | Equivalence statement: ISR-1 ≡ first exact-Hessian SQP step; ISR-2 ≡ second-order surrogate KKT; retention/actuator ≡ inverted compliance; comparison CCO 8/9 vs ISR 7/9 | VERIFIED / SOURCE-REPORTED |

## 5. Order and effort

1. a1.1, a3.1 (provenance) → a2.1, a2.2, a2.4 (core Case-2 numbers) → a2.3, a2.6 (interpretation) → a3.2, a3.3, a3.5 → write `PREDECLARATIONS.md` → a3.4 → remaining figure-data steps → tables.
2. All steps are pure numpy/json. Expected CPU time is minutes. No PySCF import is needed except, optionally, `pyscf.data` constants. Multiwfn is not re-run (a1.2 only re-parses its stored output).
3. After completion, update `EVIDENCE_LEDGER.csv` status fields: SOURCE-REPORTED → VERIFIED where reproduced. Any contradiction becomes FAIL and is reported, not corrected in the source stage.

## 6. Explicitly out of scope

- Any SCF, optimisation, Hessian, W stencil, PBE0 single point or Multiwfn run. Optional QM is listed in `GAP_ASSESSMENT.md` and needs the user's approval.
- Running Stage-31 D1 or T02-ENS.
- Re-running any frozen stage script, test or integrity verifier that writes.
- Manuscript text.
