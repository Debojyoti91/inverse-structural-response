# D1 — independent quantum-response coordinate counterfactual (prepared, frozen, NOT RUN)

Status 2026-10-23: protocol, predictions, analysis rules, unit list and tests are **hash-frozen** in `freeze/FREEZE_SHA256_D1.json` (21 files + 35 upstream inputs). Tests pass 62/62 and the preflight passed. **No D1 QM has been run.** The driver refuses to run without `run/APPROVAL_D1.json`.

| File | Content |
|---|---|
| `D1_PROTOCOL.md` | frozen protocol: question, parents, coordinates, units, endpoints E1–E4, decision rules, checks, stop conditions, reporting |
| `D1_MATCHED_METHOD_MATRIX.md` | information access; algebraic identity of the ISR and conventional compliance predictions; outcome meanings |
| `D1_PREDICTION_LEDGER.md` (+ `run/PREDICTIONS_D1.json`) | every pre-registered number |
| `D1_COST_ESTIMATE.json` | 50 units; central 6.8, conservative upper bound 17.3 alloc core-h; recommended ceiling 18.0 / stop 17.5 |
| `APPROVAL_D1.template.json` | the authorisation file to copy to `run/APPROVAL_D1.json` |
| `code/` | d1_predict (zero-QM predictions), d1_specs, d1_desc_unit (descriptor-arm QM unit), d1_run (driver), d1_analyse (decision rules), d1_tests, d1_preflight, d1_freeze |

Run, after approval (from `stage31/`):

    PY=/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python
    PYTHONPATH=$PWD $PY -B consolidation/d1/code/d1_run.py preflight
    nohup caffeinate -i -m -s env PYTHONPATH=$PWD ISR31_MAXMEM_MB=48000 $PY -B consolidation/d1/code/d1_run.py run > consolidation/d1/run/driver.log 2>&1 &
    PYTHONPATH=$PWD $PY -B consolidation/d1/code/d1_run.py status
    PYTHONPATH=$PWD $PY -B consolidation/d1/code/d1_run.py evaluate
