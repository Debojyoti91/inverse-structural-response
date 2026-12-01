"""Stage-30 integrity checker (read-only on every file outside stage30/; writes only under stage30/integrity/).
  baseline  : sha256 of every file in the project except stage30/ (Stages 0-29 + top level) -> stage30/integrity/BASELINE_STAGES_0_29.json
  verify    : recompute and compare with the baseline; prints and writes stage30/integrity/VERIFY_<timestamp>.json
Scope is explicit: stage30/ is excluded by construction, so Stage-30 work can never be reported as a change to earlier stages."""
import hashlib, json, os, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "stage30/integrity"


def scan():
    m = {}
    for dp, dn, fn in os.walk(ROOT):
        rel = os.path.relpath(dp, ROOT)
        if rel == "stage30" or rel.startswith("stage30" + os.sep):
            dn[:] = []
            continue
        for f in fn:
            p = os.path.join(dp, f)
            if os.path.islink(p):
                continue
            h = hashlib.sha256()
            with open(p, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            m[os.path.relpath(p, ROOT)] = h.hexdigest()
    return m


if __name__ == "__main__":
    t = time.strftime("%Y%m%dT%H%M%S")
    if sys.argv[1] == "baseline":
        f = OUT / "BASELINE_STAGES_0_29.json"
        if f.exists():
            raise SystemExit("baseline exists; never overwritten")
        m = scan()
        f.write_text(json.dumps({"written": t, "n_files": len(m), "scope": "all project files except stage30/", "sha256": m}))
        print("baseline", len(m))
    else:
        base = json.loads((OUT / "BASELINE_STAGES_0_29.json").read_text())["sha256"]
        cur = scan()
        res = {"written": t, "scope": "all project files except stage30/", "n_baseline": len(base), "n_now": len(cur),
               "changed": sorted(k for k in base if k in cur and base[k] != cur[k]), "missing": sorted(set(base) - set(cur)),
               "added": sorted(set(cur) - set(base))}
        res["verdict"] = "PASS" if not (res["changed"] or res["missing"] or res["added"]) else "FAIL"
        (OUT / f"VERIFY_{t}.json").write_text(json.dumps(res, indent=1))
        print(json.dumps({k: (v if not isinstance(v, list) else v[:10]) for k, v in res.items()}, indent=1))
