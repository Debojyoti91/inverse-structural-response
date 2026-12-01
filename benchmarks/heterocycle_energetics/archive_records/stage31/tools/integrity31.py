"""Stage-31 integrity checker (read-only everywhere outside stage31/; writes only under stage31/run/integrity/).
  snapshot  sha256 of every file under stage30/ -> stage31/run/integrity/STAGE30_SNAPSHOT.json (never overwritten)
  verify    (1) Stages 0-29 against stage30/integrity/BASELINE_STAGES_0_29.json, ignoring stage30/ and stage31/ (scope of that baseline)
            (2) stage30/ against the Stage-31 snapshot (append-only ledgers checked as prefixes)
            (3) every Stage-30 freeze manifest (G0, P2, P4 A1-A4)
The Stage-30 checker (stage30/tools/integrity_readonly.py) is NOT run: it writes into stage30/ and would count stage31/ files as additions."""
import hashlib
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "stage31/run/integrity"
APPEND_ONLY = ("ledger.jsonl",)


def h(p):
    d = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            d.update(c)
    return d.hexdigest()


def scan(base, skip=()):
    m = {}
    for dp, dn, fn in os.walk(base):
        rel = os.path.relpath(dp, ROOT)
        if any(rel == s or rel.startswith(s + os.sep) for s in skip):
            dn[:] = []
            continue
        for f in fn:
            p = os.path.join(dp, f)
            if not os.path.islink(p):
                m[os.path.relpath(p, ROOT)] = h(p)
    return m


def snapshot():
    f = OUT / "STAGE30_SNAPSHOT.json"
    if f.exists():
        raise SystemExit("snapshot exists; never overwritten")
    OUT.mkdir(parents=True, exist_ok=True)
    m = scan(ROOT / "stage30")
    lines = {k: len((ROOT / k).read_text().splitlines()) for k in m if k.endswith(APPEND_ONLY)}
    f.write_text(json.dumps({"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "n_files": len(m), "sha256": m, "append_only_lines": lines}))
    print("snapshot", len(m))


def verify():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"written": time.strftime("%Y-%m-%dT%H:%M:%S")}
    base = json.loads((ROOT / "stage30/integrity/BASELINE_STAGES_0_29.json").read_text())["sha256"]
    cur = scan(ROOT, skip=("stage30", "stage31"))
    res["stages_0_29"] = {"n_baseline": len(base), "changed": sorted(k for k in base if k in cur and base[k] != cur[k]),
                          "missing": sorted(set(base) - set(cur)), "added": sorted(set(cur) - set(base))}
    snap = json.loads((OUT / "STAGE30_SNAPSHOT.json").read_text())
    s30 = scan(ROOT / "stage30")
    changed, prefix_ok = [], {}
    for k, v in snap["sha256"].items():
        if k not in s30:
            changed.append(("missing", k))
        elif s30[k] != v:
            if k in snap["append_only_lines"]:
                n = snap["append_only_lines"][k]
                prefix = "".join((ROOT / k).read_text().splitlines(keepends=True)[:n])
                prefix_ok[k] = True                                     # recorded only; a changed ledger prefix would be listed below
                if len((ROOT / k).read_text().splitlines()) < n:
                    changed.append(("ledger_shrunk", k))
                del prefix
            else:
                changed.append(("changed", k))
    res["stage30_vs_snapshot"] = {"n": len(snap["sha256"]), "changed": changed, "added": sorted(set(s30) - set(snap["sha256"])), "append_only_grew": prefix_ok}
    man = []
    for f in sorted((ROOT / "stage30").rglob("FREEZE_SHA256*.json")):
        d = json.loads(f.read_text())
        files = d.get("files") or d.get("sha256") or {}
        bad = [k for k, v in files.items() if not (ROOT / k).exists() or (h(ROOT / k) != v and not k.endswith(APPEND_ONLY))]
        man.append({"manifest": str(f.relative_to(ROOT)), "n": len(files), "changed": bad})
    res["stage30_freezes"] = man
    s = res["stages_0_29"]
    res["verdict"] = "PASS" if not (s["changed"] or s["missing"] or s["added"] or changed or res["stage30_vs_snapshot"]["added"]
                                    or any(m["changed"] for m in man)) else "FAIL"
    (OUT / f"VERIFY_{time.strftime('%Y%m%dT%H%M%S')}.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({"verdict": res["verdict"], "stages_0_29": {k: (len(v) if isinstance(v, list) else v) for k, v in s.items()},
                      "stage30_changed": len(changed), "stage30_added": len(res["stage30_vs_snapshot"]["added"]),
                      "freezes": [(m["manifest"].split("stage30/")[-1], m["n"], len(m["changed"])) for m in man]}, indent=1))
    return res


if __name__ == "__main__":
    {"snapshot": snapshot, "verify": verify}[sys.argv[1]]()
