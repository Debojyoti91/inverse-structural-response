"""Prepare separately identified, path-sanitized copies of verbatim archived records (privacy option).

The repository keeps the verbatim records unchanged, so their SHA-256 values match the original archive
and its manifests. This tool writes sanitized copies to a directory OUTSIDE the repository (default: a
sibling ``<repo>_SANITIZED_COPIES/``), never touching the originals. It also writes
``SANITIZATION_MANIFEST.csv`` with original and sanitized hashes and replacement counts, and lists every
file whose hash is bound to an archived manifest or frozen evaluator (replacing those in a public release
would break the corresponding integrity checks).

Replacement rules (local-environment strings only; no scientific content is altered):
  /Users/<user>                         -> <HOME>
  /private/tmp/claude-<n>/-Users-<user>- -> <TMP>/-<HOME>-
  /opt/homebrew/Caskroom/miniforge      -> <CONDA>

Usage: python tools/make_sanitized_copies.py [--out <dir>] [--user <local user name>]  (inferred if omitted)
Whether to publish verbatim or sanitized records is an author decision (docs/PRIVACY_ASSESSMENT.md).
"""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEXT_EXT = {".py", ".md", ".json", ".jsonl", ".csv", ".txt", ".xyz", ".ini", ".sh", ".log", ".out", ".sha256", ".svg", ".js", ".swift", ""}


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def hash_bound_paths():
    """Release paths whose original SHA-256 is recorded in any other release file (manifests, freeze records,
    integrity snapshots, evidence indices, figure input manifests, ...). Same rule as tools/apply_privacy_option2.py."""
    import sys
    sys.path.insert(0, str(ROOT / "tools"))
    from apply_privacy_option2 import hash_index
    idx = hash_index(ROOT)
    bound = {}
    for r in csv.DictReader(open(ROOT / "provenance/ARCHIVE_TO_RELEASE_MAP.csv")):
        refs = sorted(idx.get(r["source_sha256"], set()) - {r["release_path"]})
        if refs:
            bound[r["release_path"]] = "; ".join(refs)
    return bound


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT.parent / (ROOT.name + "_SANITIZED_COPIES"))
    ap.add_argument("--user", help="local user name in /Users/<user>; inferred from the records if omitted")
    a = ap.parse_args()
    out = a.out.resolve()
    if ROOT in out.parents or out == ROOT:
        raise SystemExit("output must be outside the repository")
    if not a.user:
        from collections import Counter
        seen = Counter()
        for p in (ROOT / "benchmarks").rglob("*.json"):
            seen.update(re.findall(r"/Users/([A-Za-z0-9._-]+)/", p.read_text(errors="ignore")))
        a.user = seen.most_common(1)[0][0]
    u = re.escape(a.user)
    rules = [(re.compile(rf"/private/tmp/claude-\d+/-Users-{u}-"), "<TMP>/-<HOME>-"),
             (re.compile(rf"/Users/{u}\b"), "<HOME>"),
             (re.compile(r"/opt/homebrew/Caskroom/miniforge"), "<CONDA>")]
    bound = hash_bound_paths()
    amap = {r["release_path"] for r in csv.DictReader(open(ROOT / "provenance/ARCHIVE_TO_RELEASE_MAP.csv"))}
    rows = []
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        if not p.is_file() or rel.startswith((".git/", "tools/", "tests/", "build/")) or p.suffix.lower() not in TEXT_EXT:
            continue
        raw = p.read_bytes()
        text = raw.decode("utf-8", errors="surrogateescape")
        n = 0
        new = text
        for pat, rep in rules:
            new, k = pat.subn(rep, new)
            n += k
        if not n:
            continue
        data = new.encode("utf-8", errors="surrogateescape")
        dst = out / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(data)
        rows.append({"release_path": rel, "verbatim_archived_record": rel in amap, "original_sha256": sha(raw),
                     "sanitized_sha256": sha(data), "replacements": n, "hash_bound_by": bound.get(rel, "")})
    with open(out / "SANITIZATION_MANIFEST.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (out / "README.md").write_text(
        "# Sanitized copies (not part of the repository)\n\n"
        "Path-sanitized copies of release files that contain local filesystem paths, produced by\n"
        "`tools/make_sanitized_copies.py`. The originals in the repository are unchanged and authoritative.\n"
        "Files with a non-empty `hash_bound_by` would fail the named integrity check if substituted.\n"
        "Publishing these instead of the originals is an author decision.\n")
    print(f"{len(rows)} files sanitized -> {out}; hash-bound: {sum(bool(r['hash_bound_by']) for r in rows)}; "
          f"replacements: {sum(r['replacements'] for r in rows)}")


if __name__ == "__main__":
    main()
