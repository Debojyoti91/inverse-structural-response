"""Apply privacy Option 2 (docs/PRIVACY_ASSESSMENT.md) to a publication copy of the repository.

Option 2: replace with sanitized copies only those verbatim archived records whose SHA-256 is **not** bound
to any recorded hash, and keep every hash-bound original byte-identical, so that all integrity checks still pass.

A record counts as hash-bound if its original SHA-256 appears in any other text file of the release
(archived manifests, freeze manifests, integrity snapshots, evidence indices, figure input manifests, the
frozen-prediction verification record, …), excluding only the release-level maps rebuilt here
(ARCHIVE_TO_RELEASE_MAP.csv, SANITIZATION_MAP.csv, MANIFEST_SHA256.txt).

Effects (only inside --root, which must be the publication copy, never the private integrity repository):
* sanitized files are rewritten with the replacement rules of tools/make_sanitized_copies.py;
* provenance/SANITIZATION_MAP.csv records, per file: release path, archive source, ORIGINAL sha256
  (= archive), SANITIZED sha256, number of replacements and rules. Original and sanitized hashes are
  kept in separate columns;
* provenance/ARCHIVE_TO_RELEASE_MAP.csv keeps source_sha256 (original), sets release_sha256 to the
  sanitized hash and verified_identical to "SANITIZED_NOT_BYTE_IDENTICAL" for those rows.

Usage: python tools/apply_privacy_option2.py --root <publication copy> --confirm
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

RELEASE_LEVEL = {"provenance/ARCHIVE_TO_RELEASE_MAP.csv", "provenance/SANITIZATION_MAP.csv", "MANIFEST_SHA256.txt"}
TEXT_EXT = {".py", ".md", ".json", ".jsonl", ".csv", ".txt", ".xyz", ".ini", ".sh", ".log", ".out", ".sha256", ".svg", ".js", ".swift", ""}
HASH_FILES = (".json", ".jsonl", ".csv", ".md", ".txt", ".sha256", ".py")


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def hash_index(root: Path):
    idx = defaultdict(set)
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if d != ".git"]
        for fn in fns:
            p = Path(dp) / fn
            rel = p.relative_to(root).as_posix()
            if rel in RELEASE_LEVEL or not fn.endswith(HASH_FILES):
                continue
            for h in set(re.findall(r"\b[0-9a-f]{64}\b", p.read_text(errors="ignore"))):
                idx[h].add(rel)
    return idx


def rules_for(user: str):
    u = re.escape(user)
    return [(re.compile(rf"/private/tmp/claude-\d+/-Users-{u}-"), "<TMP>/-<HOME>-", "sandbox temp prefix -> <TMP>"),
            (re.compile(rf"/Users/{u}\b"), "<HOME>", "home directory -> <HOME>"),
            (re.compile(r"/opt/homebrew/Caskroom/miniforge"), "<CONDA>", "conda prefix -> <CONDA>")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--user", required=True, help="local account name to replace")
    ap.add_argument("--confirm", action="store_true")
    a = ap.parse_args()
    root = a.root.resolve()
    if (root / ".git").exists():
        raise SystemExit("refusing: --root has Git history; apply Option 2 to a fresh publication copy only")
    amap_path = root / "provenance/ARCHIVE_TO_RELEASE_MAP.csv"
    amap = list(csv.DictReader(open(amap_path)))
    verbatim = {r["release_path"]: r for r in amap if r["verified_identical"] == "True"}
    rules = rules_for(a.user)
    idx = hash_index(root)
    cand, bound = [], {}
    for rel, r in verbatim.items():
        p = root / rel
        if p.suffix.lower() not in TEXT_EXT:
            continue
        text = p.read_bytes().decode("utf-8", errors="surrogateescape")
        if not any(pat.search(text) for pat, _, _ in rules):
            continue
        refs = sorted(idx.get(r["release_sha256"], set()) - {rel})
        if refs:
            bound[rel] = refs
        else:
            cand.append(rel)
    print(f"verbatim records with local paths: {len(cand) + len(bound)}; hash-bound (kept): {len(bound)}; to sanitize: {len(cand)}")
    if not a.confirm:
        return 0
    smap = []
    for rel in sorted(cand):
        p = root / rel
        raw = p.read_bytes()
        assert sha(raw) == verbatim[rel]["release_sha256"] == verbatim[rel]["source_sha256"], rel
        text = raw.decode("utf-8", errors="surrogateescape")
        n, used = 0, []
        for pat, rep, label in rules:
            text, k = pat.subn(rep, text)
            if k:
                n += k
                used.append(label)
        new = text.encode("utf-8", errors="surrogateescape")
        if p.suffix == ".json":
            json.loads(new)
        elif p.suffix == ".py":
            compile(new, rel, "exec")
        p.write_bytes(new)
        smap.append({"release_path": rel, "archive_source": verbatim[rel]["source_path"], "original_sha256": sha(raw),
                     "sanitized_sha256": sha(new), "replacements": n, "rules": "; ".join(used),
                     "status": "SANITIZED_NOT_BYTE_IDENTICAL", "reason": "Option 2: original SHA-256 not recorded in any release record"})
    with open(root / "provenance/SANITIZATION_MAP.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(smap[0]))
        w.writeheader()
        w.writerows(smap)
    new_hash = {s["release_path"]: s["sanitized_sha256"] for s in smap}
    for r in amap:
        if r["release_path"] in new_hash:
            r["release_sha256"] = new_hash[r["release_path"]]
            r["verified_identical"] = "SANITIZED_NOT_BYTE_IDENTICAL"
            r["note"] = "path-sanitized release copy (privacy Option 2); original hash in source_sha256 and provenance/SANITIZATION_MAP.csv"
    with open(amap_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(amap[0]))
        w.writeheader()
        w.writerows(amap)
    with open(root / "provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["release_path", "bound_by"])
        for rel, refs in sorted(bound.items()):
            w.writerow([rel, "; ".join(refs)])
    print(f"sanitized {len(smap)} files; wrote provenance/SANITIZATION_MAP.csv and provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
