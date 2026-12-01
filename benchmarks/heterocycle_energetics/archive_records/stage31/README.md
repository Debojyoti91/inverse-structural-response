# Stage 31 — streamlined ISR-CDFT design pipeline

The scientific protocol is in `STAGE31_PROTOCOL.md`.

**Environments:** `rl_cdftrsp` for QM and analysis; `/Users/ddas/opt/stage30_rdkit` for Tier 0 only. Run everything from `stage31/` with `python -B`.

## Commands

**Tests (zero QM)**
```
PY=/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python
$PY -B tests/test_regression.py        # historical reproduction from saved data -> run/tests/REGRESSION.json (39 checks)
$PY -B tests/test_pipeline_dryrun.py   # mechanics on the mock backend         -> run/tests/DRYRUN.json (35 checks)
$PY -B -m isr31.cli dryrun             # whole pilot logic on the mock backend, scratch dir
```

**Preparation and projection (zero QM)**
```
$PY -B -m isr31.cli build G1|G2        # Tier 0 in the RDKit env -> library/<group>/build/BUILD_REPORT.json
$PY -B -m isr31.cli project            # measured-rate projection -> run/PILOT_PROJECTION.json
```

**Execution (QM; only after your release)**
```
# write run/pilot/APPROVAL.json: {"ceiling": ..., "stop": ..., "groups": ["G2","G1"], "approved": "<date>"}
nohup caffeinate -i -m -s $PY -B -m isr31.cli drive G2 > run/pilot/drive_G2.log 2>&1 &
$PY -B -m isr31.cli report G1|G2       # zero-QM summary -> run/pilot/<group>_REPORT.json
$PY -B tools/integrity31.py verify     # read-only check of Stages 0-30
```

## Layout

| Path | Contents |
|---|---|
| `isr31/` | The pipeline package (see protocol §1) |
| `library/group1`, `library/group2` | `library.csv`, `PREDICTIONS.json` (frozen) and `build/` (Tier-0 outputs) |
| `library/REALIZABILITY.json` | PubChem evidence; non-gating |
| `reference/pyrimidine/` | Written by the Group-2 reference run: ISR setup, `ACTUATOR.json`, `REFERENCE.json` |
| `run/pilot/` | Units, specs, ledger, `PLAN.json`, reports. Partial units go to `run/pilot/_incomplete/` |
| `EXCLUSIONS.json` | Frozen-file fields excluded from scientific output, with reasons |
| `freeze/FREEZE_SHA256.json` | Hashes of everything above, taken before any Stage-31 QM |

## Guarantees

- Completed units are never re-run or rewritten. `result.json` is written atomically.
- Interrupted units are preserved and restarted.
- Failures are recorded and not retried.
- Historical QM is reused, not repeated.
- Allocated core-h (wall × threads) is binding, with strict reservation. CPU core-h and sleep overlap are reported separately.
