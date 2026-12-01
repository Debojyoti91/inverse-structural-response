"""Write the D1 freeze manifest (zero QM). Refuses to overwrite an existing manifest: later changes need a dated amendment manifest.

  rl_cdftrsp python -B d1_freeze.py"""
import hashlib
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import d1_common as C  # noqa: E402

DOCS = ["D1_PROTOCOL.md", "D1_MATCHED_METHOD_MATRIX.md", "D1_PREDICTION_LEDGER.md", "D1_COST_ESTIMATE.json", "APPROVAL_D1.template.json"]
CODE = ["code/d1_common.py", "code/d1_predict.py", "code/d1_specs.py", "code/d1_desc_unit.py", "code/d1_run.py", "code/d1_analyse.py",
        "code/d1_tests.py", "code/d1_preflight.py", "code/d1_freeze.py"]
RUNF = ["run/PREDICTIONS_D1.json", "run/SPECS_D1.json", "run/harmonic_triazine124.json", "run/harmonic_pyrimidine.json",
        "run/power_scan_triazine124.json", "run/power_scan_pyrimidine.json", "run/TESTS_D1.json"]
INPUTS = ["stage23/setup/triazine124/system.json", "stage23/setup/triazine124/system.npz", "stage23/setup/triazine124/R0.xyz",
          "stage31/reference/pyrimidine/isr_setup/pyrimidine/system.json", "stage31/reference/pyrimidine/isr_setup/pyrimidine/system.npz",
          "stage31/reference/pyrimidine/isr_setup/pyrimidine/R0.xyz", "stage31/reference/pyrimidine/ACTUATOR.json", "stage31/reference/pyrimidine/REFERENCE.json",
          "stage25/run/ACTUATOR_SCREEN.json", "stage25/run/demo/triazine124_p_full/demo.json", "stage25/s25_actuator.py", "stage25/s25_qm.py",
          "stage23/scripts/s23_core.py", "stage23/scripts/s23_engine.py", "stage27/run/sp/tz/opt.xyz", "stage31/run/pilot/units/REF_neutral/opt.xyz",
          "stage31/isr31/units.py", "stage31/isr31/qm.py", "stage31/isr31/cli.py", "stage31/isr31/ops2.py", "stage31/isr31/cost.py", "stage31/isr31/io.py",
          "stage30/g0/code/g0.py"]
INPUTS += [f"stage27/run/sp/{u}/result.json" for u in ("tzmH1", "tzmH2", "tzsH1", "tzsH2", "tzpH1", "tzpH2")]
INPUTS += [f"stage31/run/pilot/units/REF_{s}_{g}/result.json" for s in ("N1", "N3") for g in ("minus", "zero", "plus")]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


if __name__ == "__main__":
    out = C.D1 / "freeze" / "FREEZE_SHA256_D1.json"
    if out.exists():
        sys.exit("REFUSED: freeze manifest exists; write a dated amendment manifest instead")
    files = {str((C.D1 / f).relative_to(C.ROOT)): sha(C.D1 / f) for f in DOCS + CODE + RUNF}
    inputs = {f: sha(C.ROOT / f) for f in INPUTS}
    C.wj(out, {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "note": "D1 freeze before any D1 QM: protocol, predictions, analysis rules, unit list, tests; "
               "inputs = upstream records and frozen code the predictions and units depend on (read-only)", "files": files, "inputs": inputs})
    print(f"frozen {len(files)} files + {len(inputs)} inputs -> {out}")
