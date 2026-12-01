# Autonomous KSI–ISR production

Launch or resume from this directory with:

```sh
<CONDA>/base/envs/rl_cdftrsp/bin/python launch.py
```

The launcher starts `nohup caffeinate` in a new session. The supervisor executes the entire sequential pipeline without Codex. It resumes validated stages and geometry-keyed SCF/gradient checkpoints after runtime interruption, allows up to three runtime restarts, and stops on scientific or input-compatibility failures. Advisory locks prevent duplicate supervisors and calculations.

Inspect progress without initiating calculations:

```sh
<CONDA>/base/envs/rl_cdftrsp/bin/python status.py
```

`logs/pipeline.log`, `logs/events.jsonl`, and each `points/*/*/scf.out` retain detailed numerical progress and convergence. `NUMERICAL_PROTOCOL.json` records gates before displaced-geometry results. All original files are fingerprinted by `input_sha256.json` and read only. The failed original orbital-response archive is not used in scientific downstream contractions.

A `STOP` file requests a controlled supervisor stop; remove it before an explicit resume. A scientific failure has exit code 20 and is not blindly retried. Every returned expensive SCF or probe response is saved before its independent acceptance check. Completion is established by `state.json`, not by this README or the existence of preliminary report files.

Stages: preflight → Hessian analysis → probe CPKS/analytical field gradient → field finite differences → scalar/Hessian-vector/step validation and any validated derivative correction → compliance/residue analysis → independent ISR quantum targets → achieved-field-matched controls and reduced-space constrained optimization → final figures/reports/manifests.

The nonlinear quantum constrained control is explicitly two dimensional. It does not establish the optimum of a fully nonlinear 147-coordinate optimization. Full-dimensional harmonic constrained optimization is separately required to reproduce the ISR harmonic optimum.

Independent read-only checkpoint algebra and provenance cross-check (does not initiate QM):

```sh
<CONDA>/base/envs/rl_cdftrsp/bin/python verify_outputs.py
```

After final completion, add `--check-output-manifest` to verify the deliverable manifest. During production the output manifest is a snapshot and active point logs can change. The original input-file manifest remains immutable throughout. Final reporting requires the independent audit to pass.

## User-selected reduced workflow

The active selection is now `REDUCED_PROTOCOL.json`. `status.py` dispatches to the reduced status tool; `launch.py` dispatches to the reduced launcher. The supervisor uses filesystem notifications to finish the current useful checkpoint before taking over the shared calculation locks. No duplicate QM worker is launched.

Preliminary analytical compliance/modes/residue-frozen results are in `results/preliminary_compliance.json` and `tables/preliminary_*`. These remain scientifically UNVERIFIED pending essential validation. The only production HVP directions are ISR and eig0–2, with all original criteria. Original component/step field checks plus the ISR direction are essential. Full numerical reconstructions, extensive directions, controls, ±20 targets and figure generation are disabled/deferred. Only ±5/±10 targets run after essential gates pass. Original diagnostics and reports remain historical records. Reduced reporting uses `KSI_ISR_REDUCED_REPORT.md`; full manuscript validation remains UNVERIFIED.
