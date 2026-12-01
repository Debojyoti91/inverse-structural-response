"""Reproducibility manifest: SHA-256 of every archived input read by the Phase-1/2 analysis (with a re-check that each
is unchanged now), of every script, and of every output in the demonstration directory. Writes MANIFEST_SHA256.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402


def main():
    inputs = {}
    for f in sorted((C.DEMO / "results").glob("*.json")) + [C.DEMO / "EVIDENCE_CHECKS.json"]:
        d = json.load(open(f))
        for k, v in d.get("inputs_sha256", {}).items():
            if k.startswith("stage31/consolidation/isr_three_demonstrations/"):
                continue
            inputs.setdefault(k, v)
    unchanged = {k: C.sha(C.ROOT / k) == v for k, v in inputs.items()}
    outputs = {}
    for p in sorted(C.DEMO.rglob("*")):
        if p.is_file() and p.name != "MANIFEST_SHA256.json" and "__pycache__" not in p.parts:
            outputs[str(p.relative_to(C.DEMO))] = C.sha(p)
    man = {"written": __import__("datetime").datetime.now().isoformat(timespec="seconds"),
           "n_archived_inputs": len(inputs), "all_archived_inputs_unchanged": all(unchanged.values()),
           "changed_inputs": [k for k, v in unchanged.items() if not v],
           "predeclaration_sha256": C.sha(C.DEMO / "POLE_RULE_PREDECLARATION.md"),
           "archived_inputs_sha256": inputs, "outputs_sha256": outputs}
    C.wjson(C.DEMO / "MANIFEST_SHA256.json", man)
    print("inputs", len(inputs), "unchanged", man["all_archived_inputs_unchanged"], "outputs", len(outputs))


if __name__ == "__main__":
    main()
