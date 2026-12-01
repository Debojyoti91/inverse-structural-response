"""Confirm that the original research archive was not modified during release preparation.

Two independent checks (read-only):
1. every archived file copied into the release still has the SHA-256 recorded at assembly
   (provenance/ARCHIVE_TO_RELEASE_MAP.csv);
2. optional: a (path|size|mtime) snapshot of the archive directories taken before preparation still matches.

Usage: python tools/check_archive_unchanged.py --archive-root <dir> [--snapshot <before.txt>] [--out <json>]
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-root", type=Path, required=True)
    ap.add_argument("--snapshot", type=Path)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    ar = a.archive_root
    rows = [r for r in csv.DictReader(open(ROOT / "provenance/ARCHIVE_TO_RELEASE_MAP.csv")) if "::" not in r["source_path"]]
    changed = [r["source_path"] for r in rows if not (ar / r["source_path"]).is_file() or sha(ar / r["source_path"]) != r["source_sha256"]]
    res = {"copied_sources_checked": len(rows), "copied_sources_changed": changed}
    if a.snapshot:
        before = {}
        for ln in a.snapshot.read_text().splitlines():
            path, size, mtime = ln.rsplit("|", 2)
            before[path] = (int(size), int(mtime))
        modified, missing = [], []
        for path, (size, mtime) in before.items():
            p = ar / path
            try:
                st = p.stat()
            except FileNotFoundError:
                missing.append(path)
                continue
            if st.st_size != size or int(st.st_mtime) != mtime:
                modified.append(path)
        dirs = sorted({p.split("/")[0] for p in before})
        now = set()
        for d in dirs:
            for dp, _, fns in os.walk(ar / d):
                for fn in fns:
                    q = Path(dp) / fn
                    if not q.is_symlink():          # the snapshot (find -type f) excludes symlinks
                        now.add(str(q.relative_to(ar)))
        res.update({"snapshot_files": len(before), "snapshot_dirs": dirs, "snapshot_modified": modified,
                    "snapshot_missing": missing, "snapshot_new_files": sorted(now - set(before))[:50],
                    "snapshot_new_file_count": len(now - set(before))})
    res["unchanged"] = not changed and not res.get("snapshot_modified") and not res.get("snapshot_missing") and not res.get("snapshot_new_file_count")
    txt = json.dumps(res, indent=1)
    if a.out:
        a.out.write_text(txt + "\n")
    print(txt[:3000])


if __name__ == "__main__":
    main()
