"""Zero-QM dry run of the complete pilot logic on the mock backend, in a scratch directory (nothing under stage31/run or reference/ is touched).
Used by `python -B -m isr31.cli dryrun` and by tests/test_pipeline_dryrun.py."""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

from . import config as K
from .io import wj
from .qm import MockBackend

APPROVAL = {"ceiling": 1000.0, "stop": 999.0, "groups": ["G1", "G2"], "note": "dry run"}


def stub_isr(ref, actuator=False, atoms=(1, 2, 3)):
    """Stand-in for the Stage-23 setup + Stage-25 screen: writes a mock system marker and ACTUATOR.json (angle at the target N3)."""
    (ref.dir / "isr_setup" / ref.name).mkdir(parents=True, exist_ok=True)
    (ref.dir / "isr_setup" / ref.name / "system.json").write_text(json.dumps({"mock": True}))
    wj(ref.dir / "ACTUATOR.json", {"actuator_label": "Angle(C2-N3-C4)", "actuator_atoms": list(atoms), "actuator_kind": "angle", "retention": 0.70,
                                   "dc_star": 2.0, "mock": True})
    return 0


def run(group, scratch, backend=None, approval=APPROVAL):
    from . import cli
    K.REF = Path(scratch) / "reference"
    be = backend or (MockBackend(actuator=(1, 2, 3)) if group == "G2" else MockBackend())
    return cli.drive(group, mode="inline", backend=be, run_dir=Path(scratch) / "pilot", ac_check=False, approval=approval, isr_setup_fn=stub_isr)


def main():
    with tempfile.TemporaryDirectory() as t:
        out = {g: run(g, t) for g in ("G1", "G2")}
        from . import cli
        rep = {g: cli.report(g, Path(t) / "pilot", mode="inline") for g in ("G1", "G2")}
        summary = {g: {c: (v.get("tier2", {}).get("class"), (v.get("certification") or {}).get("outcome_class")) for c, v in r["candidates"].items()}
                   for g, r in rep.items()}
        print(json.dumps({"drive": out, "summary": summary}, indent=1, default=str)[:6000])
