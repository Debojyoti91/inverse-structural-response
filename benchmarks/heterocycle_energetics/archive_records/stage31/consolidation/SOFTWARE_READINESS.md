# ISR-CDFT — software-readiness assessment and PySCF cost analysis (Part B)

Written 2026-10-23. **Zero QM; no frozen file edited; no frozen tool re-run.**
- The Stage-31 test suites were **not** re-executed: `tests/test_regression.py:174` and `tests/test_pipeline_dryrun.py` write `run/tests/REGRESSION.json` / `DRYRUN.json`, which are hash-frozen (R1-B2), so a re-run would break the freeze chain. Their last recorded results are quoted instead: regression 39/39, dry-run 58/58, Release-2 42/42, Release-3 27/27.
- `tools/integrity31.py` was **not** re-run either (it writes under `run/integrity/`). Hashes were checked with a separate read-only script (§6.2).

Line references are to the files as they stand (all matching their latest freeze).

---

## 1. Architecture as it exists

```
Layer L1  radical ISR-CDFT (Stages 0-17)        scripts/*.py (130 files), stage11-17 drivers
          isr_state_branch.PySCFQMBackend, run_stage16_tier1.py (resumable Tier-1 unit + SLURM array),
          W stencils / nonlinear fallback (run_stage13_fallback.Surface), event layer, spectator rule
Layer L2  property-general ISR (Stages 20-25, 28)
          stage20/scripts/eta_core.py -> stage21 joint_core -> stage22 fa_core (ISR-2 homotopy)
          stage23/scripts/s23_core.py (QM engine, Multiwfn Hirshfeld), s23_setup.py (R0 + Hessian/J stencils),
          s23_engine.py (validators, ISR-1/2, CCO), stage24/s24.py (reduced ISR-2), stage25/s25_actuator.py
Layer L3  composition design (Stages 27, 30, 31)
          stage27/s27.py protocol functions -> copied verbatim into stage30/g0/code/g0.py (mol_rks, optimise, single_point,
          stability_lgeo) ; stage30/p4/code/p4.py (hessian_thermo, qrrho_dG)
          stage31/isr31/: config, chem (RDKit, Tier 0), qm (FrozenBackend + MockBackend), units (atomic unit runner, ledger,
          scheduler), cost, isr (adapters to s25 / ladder), reference (new family R1-R4), decomp, certify, classify, evidence,
          workflow (Tier 1/2/3 specs + gates), arms (replay), cli, release1/2/3 (campaign drivers), ops2 (pmset / lid gate)
```

**How a new family is processed today (Stage-31 G2 path, proven once on pyrimidine):** Tier 0 build (RDKit env) → `reference.py` R1 (frozen Stage-23 setup via `isr_setup_wrapper.py`) → R2 (frozen Stage-25 actuator screen) → R3 clamp ladder and parent Hessians → R4 response and reference gate → Tier 1 → Tier 2 → Tier 3a → Tier 3b, each unit atomic, ledgered and budget-guarded.

---

## 2. Readiness by component

Ratings: **READY** (usable on a new system with configuration only) · **CONFIG+** (usable after small, local edits or runtime registration) · **RESEARCH** (works, but each new use needs stage-specific code) · **NOT READY** (new code needed).

| Component | Rating | Why |
|---|---|---|
| Unit runner, atomic results, append-only ledger, resume, failure isolation (`units.py`) | **READY** | Proven over 152 Stage-31 units with zero data loss; generic in the spec dictionary |
| Budget guard and strict reservation (`cost.py`, release drivers) | **CONFIG+** | Generic, but the cost model is fitted to Stage-30 azines (H, C, N, O, F, Si, S, Cl only, `cost.py:22-23`) |
| Decomposition N = A + C + R (`decomp.py`) | **READY** | Generic in δ, frame and actuator kind; identity checked to 10⁻⁹ |
| Certification V1–V7 (`certify.py`, `classify.py`) | **READY** | Generic in σ = sign(Δδ⁺); for the triazine it reduces exactly to the Stage-30 form |
| Family definition (`config.Family`) | **CONFIG+** | A dataclass, but families are registered by editing `config.py:68-85`, `chem.py:25-26` and `cli.py:23-24`. The JSON layer in `workflow/family_config.py` removes the edits (runtime registration; self-test reproduces both frozen families exactly) |
| New-family reference (`reference.py`) | **CONFIG+** | Generic R1–R4, but `reference.py:41` decides parent symmetry by `name == "pyrimidine"` |
| Tier 0 build (`chem.py`) | **CONFIG+** | Six-atom ring core mapped 1..6 is hard-coded (`chem.py:31, 50, 53, 58, 136-140`); separate RDKit env |
| QM backend (`qm.py` → `g0.py`) | **CONFIG+** | Closed-shell RKS only (`stage30/g0/code/g0.py:57`); def2-SVP / aug-cc-pVDZ / B3LYP / PBE0 fixed by the frozen protocol |
| Protonation species construction (`units.attach_h`) | **CONFIG+** | Proton placed on the external bisector of a **six-ring** atom (`units.py:32-37`) |
| Conformer handling | **RESEARCH** | Rotor labels and starts are generic for ring substituents (`units.py:58`), but the 10 kJ/mol neutral window demonstrably misses cation-relevant rotamers (Q06), and kept-conformer pairing can mix rotamer families (T02). No cation-side conformer search |
| Campaign drivers (`release1/2/3.py`) | **RESEARCH** | Candidate order, eligible sets and families are constants (`release2.py:30-32`, `release1.py:27`) |
| Arms replay (`arms.py`) | **CONFIG+** | Generic replay; the CHEM prior and features are triazine-specific and were not frozen before the Stage-31 data (post hoc caveat in Release 1) |
| ISR setup for closed shells (`s23_setup.py`) | **CONFIG+** | Works through the wrapper's runtime redirection; module globals `B_SET`/`C_SET`/`APP_OF` (`s23_core.py:45`) and import-time environment variables (`s23_core.py:28-29`) |
| Hirshfeld f⁻ | **CONFIG+** | Needs Multiwfn at `~/opt/multiwfn` (`stage18/18C/scripts/mwfn_run.py:10`); raw 8-decimal charges must be parsed (Stage-23 gotcha) |
| Radical Tier 1 (R0, K, b, κ_ω) | **READY** | `scripts/run_stage16_tier1.py tier1 --joblist ... --index i` plus a SLURM array script; proven to 24 atoms |
| Radical W tensors, ISR-2, event layer, nonlinear fallback | **RESEARCH** | Validated, but spread over Stage 11–17 drivers with hash-frozen helpers (`stage14_common.py`) and spawn-pool constraints |
| Property-general ISR-1/ISR-2/reduced ISR-2 for a new property | **RESEARCH** | Property layer (value, gradient, closure swap) exists per application in `eta_core.py` / `s23_core.py`; a new descriptor needs a new property adapter |
| **Composition design for a different functional property** (not site protonation) | **NOT READY** | `workflow.py` builds neutral + site-protonated cations and defines δ as their energy difference. The decomposition and certification are generic in δ, but species construction, Tier-2 classes and thermochemistry are protonation-specific |

**Overall.** The pipeline is modular enough to run **another six-membered azine family with a protonation-selectivity target**: it was proven once, on pyrimidine, with zero changes to the mathematics. It is **not** ready for a different property class, ring size, open-shell species or multi-site/charged targets without new adapter code. None of those adapters would touch the ISR equations, which sit in the frozen Stage 23/25 functions.

---

## 3. Remaining hard-coded molecular assumptions

| # | Assumption | Location | Consequence | Minimal remedy (not applied) |
|---|---|---|---|---|
| H1 | Six-atom ring core, atoms 0–5 | `chem.py:31,50,53,58,136`; `units.py:35,58`; `io.py:99` | Five-membered heterocycles, fused bicyclic cores and acyclic sites cannot be processed | Core size from the family definition |
| H2 | Protonation at a ring atom along the external angle bisector | `units.py:32-37` | No exocyclic or sp³ sites, no deprotonation, no metal binding | Pluggable "functional species builder" |
| H3 | Closed-shell RKS throughout L3 | `g0.py:57`, `qm.py` | Radicals, triplets and broken-symmetry states excluded (L1 has UKS) | UKS route in the backend, with the Stage-9 state checks |
| H4 | Two sites; δ = target − other | `config.Family`, `workflow.t2_outcome` | Three-way selectivity is reported only descriptively | List of site pairs |
| H5 | Element tables limited to H, C, N, O, F, Si, S, Cl | `cost.py:22-23`; MockBackend radii | Br, P, B, metals break the cost model (KeyError) | Basis-function count from PySCF |
| H6 | Parent symmetry check by family name | `reference.py:41` | A new symmetric parent would skip the symmetry QC | Flag in the family JSON |
| H7 | Release drivers fix candidates, families and order | `release1.py:27`, `release2.py:30-32`, `release3.py` | Each new campaign needs a new driver | Campaign specification file |
| H8 | ISR target = +0.010 e in f⁻ at the target site (application C) | `isr_setup_wrapper.py`, `s23_setup` | Δc* and τ inherit this convention | Make the descriptor and its magnitude explicit configuration (they are conventions, §4 of the audit) |
| H9 | Neutral rotamer window 10 kJ/mol; Tier-1 tie-break 3 kJ/mol | `workflow.py` (`NEUTRAL_FAMILY_WINDOW_KJ`), `config.CONFORMER_LE_MARGIN_KJ` | Q06 failure mode | Cation-side rotamer seeding |
| H10 | Largest species basis-set size | `release1.py:27` (`LARGEST_AUG_NBF = 434`) | Memory guard specific to Release 1 | Compute from the library |

## 4. Configuration requirements for a new run

| Item | Today | Needed for a portable package |
|---|---|---|
| Interpreters | absolute paths `config.py:16-17` (`/opt/homebrew/.../rl_cdftrsp`, `/Users/ddas/opt/stage30_rdkit`) | environment variables with these as defaults |
| QM environment | conda `rl_cdftrsp`: Python 3.11.17, PySCF 2.14.0, geomeTRIC 1.1.1, NumPy 2.4.6, SciPy 1.17.1, pyscf-dispersion | lock file exported: `workflow/env/rl_cdftrsp_conda_export.txt` |
| Tier-0 environment | RDKit 2024.09.6, isolated prefix | `workflow/env/stage30_rdkit_conda_export.txt` |
| Multiwfn | 2026.7.15 macOS build at `~/opt/multiwfn` (built from source; `OMP_STACKSIZE` required) | path variable plus build recipe (`stage18/18C/OPTION1_REPORT.md`) |
| Memory | `ISR31_MAXMEM_MB=48000` adopted (in-core ERIs to ~470 aug bf) | per-machine setting; in-core boundary nbf⁴ bytes ≤ max_memory |
| Threads / lanes | 4 threads × 2 lanes (`config.py:21`) | per-machine setting |
| Approval files | `run/pilot/APPROVAL.json`, `APPROVAL_R2.json`, `APPROVAL_R3.json` | keep: they are the pre-registration gate |
| Working directory | run from `stage31/` with `PYTHONPATH=$PWD` and `python -B` | keep |
| Upstream frozen code | `stage23/scripts`, `stage25`, `stage30/g0/code`, `stage30/p4/code` on `sys.path` at run time | vendor as a hashed, read-only package |

## 5. Documentation and portability gaps

**Documentation.**
- `stage31/README.md` documents only Release-1 commands. The Release-2/3 drivers, preflight tools, `ops2.py` and the Q06-SENS path are documented only inside the release protocols.
- There is no single document mapping L1/L2/L3 code to the equations of the theory freeze. `workflow/README.md` in this package provides that map.
- Gotchas exist only in stage reports and in my memory notes. Examples: the PySCF per-cycle log prints a DIIS-extrapolated LUMO; Multiwfn CDFT.txt rounds charges to 4 decimals; `ps | grep` self-matches; importing `stage18b_worker` installs a write guard; importing `fa_core` redirects Stage 20–22 run paths. They are collected in `workflow/README.md` §6.
- No API docstrings for adding a family or a property beyond module headers.

**Portability.**
- macOS-specific operations: `pmset` sleep accounting (`cost.py:151`, `ops2.py:67`), `caffeinate`, the lid gate. On Linux/HPC these must become no-ops; allocated wall time stays binding.
- PySCF on this machine lacks `psutil`, so `lib.current_memory()` returns 0. The in-core/direct decision therefore depends only on `max_memory`, which can behave differently on another machine.
- Spawn-based process pools (Stage-23 stencil, Stage-13 fallback) require `if __name__ == "__main__"` guards. Their modules must not be edited during a run.
- **Import-time global state.** Several frozen modules read environment variables or rebind globals at import: `s23_core` reads `STAGE23_SETUP_ROOT`; `s24` rebinds `X.STOP_ALLOC`; `fa_core` redirects paths. Composition must happen in fresh processes, as `isr.actuator_screen` already enforces.
- Test suites write into hash-frozen paths (`tests/test_regression.py:174`). They should write to a scratch directory.
- `cost.py` `SLEEP_RE` parser defect (`cost.py:148`): matches "Wake Requests", collapsing sleep intervals. The corrected parser is `ops2.parse_pmset`; the frozen one is reporting-only.
- 26 GB project with results interleaved with code. A publication package needs a curated subset (§7).

---

## 6. Reproducible workflow package (prepared here, using existing implementations only)

Location: `stage31/consolidation/workflow/`. Nothing in it changes a frozen equation, criterion or QM setting.

| File | Purpose | Status |
|---|---|---|
| `README.md` | End-to-end recipe (new family → reference → Tiers 0–3b), equation ↔ code map, command list for every release driver, gotchas | written |
| `family_config.py` | Family as one JSON file, registered at run time in the three frozen registries. `export` writes the two frozen families; `selftest` verifies that JSON → Family equals the frozen/measured definitions | **selftest PASS** (124triazine FROZEN, pyrimidine REFERENCE_MEASURED; byte-equal dataclasses) |
| `families/124triazine.json`, `families/pyrimidine.json` | Exported definitions (constants are the frozen/measured ones) | written |
| `templates/family_TEMPLATE.json` | New-family template: every number unset, status PENDING_REFERENCE (no transfer between families) | parses |
| `env/rl_cdftrsp_conda_export.txt`, `env/stage30_rdkit_conda_export.txt` | Exact package lists of both environments | exported read-only |
| `build_evidence_index.py` → `EVIDENCE_INDEX.json/.csv` | SHA-256, size and mtime of the 51 result files that carry each manuscript claim and figure | 51/51 present |

### 6.2 Integrity of the frozen Stage-31 state (read-only check today)

- Scientific freeze: 63/69 files match. The 6 differences are operational files re-frozen in R1/R1-B2.
- Latest manifests: R1-B2 8/8, R2 15/15, R3 10/10 match.
- This package adds files only under `stage31/consolidation/`. `run/`, `freeze/`, `isr31/`, `library/`, `reference/` and Stages 0–30 were not written.

---

## 7. Actual PySCF computational cost

### 7.1 Where the time goes (Stage 31, 152 completed units, measured `timing_s`)

| Phase | Wall share | Notes |
|---|---|---|
| L_geo geometry optimisation (def2-SVP, geomeTRIC) | **57.2 %** | median 27 s per step (3–290 s); median 11 steps (relaxed cations), 16 (Tier-1 neutrals from RDKit starts), 11 (clamped); T03 cations up to 52 |
| **L_geo stability analysis** (internal + RKS→UKS external) | **24.0 %** | median 7.6 optimisation-step equivalents per unit; 33 % of the wall of every `opt_full` unit. **0 instabilities in 242 recorded checks (Stages 27–31)** |
| Hessians (def2-SVP, thermochemistry) | 8.4 % | median 1,209 s each; 8 units |
| aug-cc-pVDZ B3LYP single points | 7.9 % | 98 SPs, 174–425 bf, all in-core at 48 GB; median 60 s |
| aug-cc-pVDZ PBE0 single points | 2.6 % | |
| Untimed overhead | 2.7 % | |

### 7.2 Cost per scientific product (allocated core-h; wall × threads is binding)

| Product | Cost |
|---|---|
| Certified E1 molecule through Tier 3b | **T01 16.9; T02 21.4** (Tier 1 1.4–2.0; Tier 2 4.8–6.2; Tier 3a 5.1–7.7; Tier 3b 5.5–5.6) |
| E2 / not eligible after Tier 3a | T03 22.7 (cations took 20–52 steps) |
| Tier 1 + 2 only | 0.9–8.2 per candidate (pyrimidines 0.9–3.6; triazines 6.5–8.2) |
| Family reference (new family) | pyrimidine 4.24 (Stage-23 setup 2.71 incl. a 0.55 accounting adjustment; ladder and Hessians 1.53); triazine historical 3.43 |
| Stage-31 campaign | 104.284 (R1 65.895, R2 27.244, R3 11.145) + Q06-SENS 1.078 |
| Sleep-charged allocation | 3.23 core-h in Release 1 (lid closed on battery); 0 in Releases 2–3 |

### 7.3 Historical cost ledger (allocated core-h unless stated)

| Stages | Cost | Main item |
|---|---|---|
| 0–15 | not uniformly ledgered | W stencils: Stage 13 ~40 one-thread core-h (4,860 SPs); Stage 14 172.1 (10,908 SPs); nonlinear fallback 1,100–1,400 evaluations per path |
| 16 (Tier-1 atlas) | ~1,242 | prospective 0–9: 14.1; 10–29: 97.2; Wave 1: 176.0; Wave 2: 951.2; local 3.5 |
| 17 | 339.6 (P2: 124.7 CPU) | radical W + nonlinear QM, 8 radicals |
| 18B, 18C, 19 | 11.4, 1.0, 0.04 | TD3 closed loop (separate question) |
| 20, 21, 22 | 1.7, 0.6, 4.1 | η, joint, finite amplitude |
| 23, 24, 25 | 11.8, 1.6, 3.0 | cross-application, reduced ISR-2, actuators/CCO |
| 26, 27, 28 | 6.0, 7.3, 31.4 | scaffold, basicity ladder, independent cohort |
| 30 | 67.5 (G0 4.4; P2 24.3; P4 38.8) | development design |
| 31 | 105.4 | prospective design |

The radical response construction (W ∝ 4M² single points; Tier 1 ∝ n_bf^3.2–3.3) dominates the historical total. The composition-design layer is about two orders of magnitude cheaper per molecule.

### 7.4 Safe optimisation opportunities for future experiments (none applied)

Categories:
- **S0**: operational; numerically identical results.
- **S1**: identical within SCF/optimiser convergence; needs a pre-registered regression on stored units before use.
- **M**: changes the method numerics; never for frozen or certification-level results, possibly for screening tiers with a validation step.

| # | Opportunity | Cat. | Evidence / expected effect | Risk / condition |
|---|---|---|---|---|
| O1 | Keep `ISR31_MAXMEM_MB=48000` (or larger) as the default for aug-cc-pVDZ SPs | S0 | Measured 3.27× SP speed-up, ΔE 5×10⁻¹³ Eh (Release-1 benchmark). Never extrapolate across the in-core/direct boundary (direct SCF measured 3.2× the in-core fit) | Memory: peak RSS 37 GB per unit, 61 GB for two lanes |
| O2 | AC power, lid open, `caffeinate -i -m -s`, lid-aware launch gate | S0 | Release 1 lost 3.23 core-h to sleep; Stage 30 P2 lost ~6.9 and 15 Hessians to the budget rule | none |
| O3 | Run L_geo stability only on species that enter a verdict (kept cations, clamped Tier-3 species, certified neutrals), not on non-kept Tier-2 seeds | S0 for retained species | Non-kept seeds used 3,829 s of 21,428 s stability (18 % of stability, ~4 % of total wall) | Protocol amendment; a non-kept seed is never used in a verdict |
| O4 | Tiered stability: internal check first, external RKS→UKS only if the gap is < 4 eV or the internal check flags | S1 | Stability is 24 % of wall; 0/242 failures; all L_E gaps 3.96–6.08 eV | Changes a certification check; would need explicit approval and a pre-registered rule. Keep full checks for certified species |
| O5 | Project the converged def2-SVP density into aug-cc-pVDZ as the SP initial guess (`scf.addons.project_dm_nr2nr`) | S1 | Fewer SCF cycles; SPs are ~10 % of wall, so the gain is a few per cent at most (unmeasured) | Final energies must agree to ≤ 10⁻⁸ Eh on a regression set |
| O6 | Start clamped cations (CS_*) from the relaxed kept cation of the same rotamer family instead of from the neutral seed with an attached proton | S1 | Optimisation is 57 % of wall; CS units need a median 11 steps although only the actuator moves by ≤ 3° (unmeasured gain) | Must land in the same conformer family (the existing check catches a change); benchmark first |
| O7 | Pass the L_geo neutral Hessian (or a model Hessian) to geomeTRIC for cations | S1 | Fewer steps on floppy substituents (T03 needed 20–52) | Same minimum within tolerance |
| O8 | Cation-side rotamer seeding (rotate each substituent rotor in the cation, not only in neutrals within 10 kJ/mol) | correctness, not speed | Q06: the missed rotamer was 13.9 kJ/mol lower; T02 ensemble γ unmeasured | Adds Tier-2 units (~0.2–1 core-h per seed); improves validity |
| O9 | Reduced ISR-2 (3-D subspace) instead of full W for closed shells | validated | 1/24–1/46 of full-W cost (Stage 24) | Only when the conditioning check passes |
| O10 | Analytic RKS Hessian (plus FD for D3) in place of FD-of-gradients Hessian in the ISR setup | M (numerical route) | Setup is ~2.7 core-h per family | Must match stored FD Hessians; new validation needed |
| O11 | RI-J / COSX, coarser grids, smaller basis for Tier-1 screening | M | 2–5× typical | Perturbations of 10⁻⁵–10⁻⁴ Eh (0.03–0.3 kJ/mol) are comparable to u_num and to the T06 level-mismatch failure; screening only, never for certification |

**Recommendation.** O1–O3 and O8 can be adopted for any future pre-registered experiment. O4–O7 need a benchmark on stored geometries first (a few core-h), declared before use. O10–O11 must not touch certification-level quantities.

---

## 8. What a publication-grade release would need (proposal; not executed)

1. **Vendored core.** Copy the frozen functions (s23 setup/engine, s25 actuator, g0, p4 thermo, isr31) into one package with a hash manifest equal to the current files. No code change; imports by package path instead of `sys.path` edits.
2. **Configuration layer** through environment variables plus family and campaign JSON files (prototype: `family_config.py`).
3. **Platform layer:** `pmset` / `caffeinate` / lid gate behind an interface; no-op on Linux.
4. **Tests that write to scratch only**; a tiny real-QM smoke test (water/pyridine, < 0.05 core-h) for new installations.
5. **Data release:** for every certified or reported molecule, the geometries (xyz), unit `result.json` files, ledgers, frozen protocols and freeze manifests, indexed by `EVIDENCE_INDEX.json`. Raw stencil archives (Stages 13–17, ~20 GB) go to a separate long-term archive.
6. **Container or conda-lock** for Linux reproduction, and a Multiwfn build note.
