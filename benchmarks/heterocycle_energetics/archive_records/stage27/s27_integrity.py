"""Stage 27 integrity (zero QM). `create`: hash every file under stage26/ and decision_post26/ into freeze/STAGE26_SNAPSHOT_SHA256.json (once, before any
Stage-27 QM). `verify`: check Stages 0-22 / 23 / 24 / 25 / 26 against their snapshots; writes run/INTEGRITY.json."""
import hashlib, json, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

S27 = Path(__file__).resolve().parent
ROOT = S27.parent
SNAP26 = S27 / "freeze/STAGE26_SNAPSHOT_SHA256.json"
SNAPS = (("stages_0_22", ROOT / "stage23/STAGES_0_22_SNAPSHOT_SHA256.json"), ("stage23", ROOT / "stage24/STAGE23_SNAPSHOT_SHA256.json"),
         ("stage24", ROOT / "stage25/run/STAGE24_SNAPSHOT_SHA256.json"), ("stage25", ROOT / "stage26/freeze/STAGE25_SNAPSHOT_SHA256.json"),
         ("stage26_and_decision", SNAP26))


def h(p):
    if not p.exists():
        return None
    d = hashlib.sha256()
    with p.open("rb") as fh:
        for c in iter(lambda: fh.read(1 << 22), b""):
            d.update(c)
    return d.hexdigest()


def hash_map(rel):
    with ThreadPoolExecutor(8) as ex:
        return dict(zip(rel, ex.map(lambda f: h(ROOT / f), rel)))


if __name__ == "__main__":
    if sys.argv[1] == "create":
        assert not SNAP26.exists(), "snapshot exists; never overwritten"
        rel = sorted(str(p.relative_to(ROOT)) for d in ("stage26", "decision_post26") for p in (ROOT / d).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
        SNAP26.write_text(json.dumps({"scope": "every file under stage26/ and decision_post26/ (__pycache__ excluded)", "sha256": hash_map(rel)}, indent=1))
        print(len(rel), "files hashed")
    else:
        res = {}
        for label, snap in SNAPS:
            ref = json.loads(snap.read_text())["sha256"]
            now = hash_map(list(ref))
            bad = [f for f in ref if now[f] != ref[f]]
            res[label] = {"n_files": len(ref), "changed_or_missing": bad[:20], "pass": not bad}
        (S27 / "run/INTEGRITY.json").write_text(json.dumps(res, indent=1))
        print(json.dumps(res))
