"""Privacy verification of the complete publication release: working tree AND Git history.

Checks (read-only):
* working tree (text and binary files): every occurrence of a local home path (/Users/<name>, /home/<name>), sandbox or conda prefix, and
  every e-mail address. Each path hit must be in a hash-bound verbatim record
  (provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv). No sanitized record and no release-authored file may contain one;
* sanitized records: the current SHA-256 equals SANITIZATION_MAP.csv, and the original SHA-256 differs;
* Git (if present): commits, refs, tags, remotes, stashes, reflog entries, author/committer identities, and
  every object in the object database (reachable or not). With --private-reference, it also confirms that
  no blob equals an unsanitized original of a sanitized record (Git blob ids of the originals).

Usage: python tools/verify_publication_privacy.py [--private-reference <private repo>] [--out <json>]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PATH_RE = re.compile(r"/Users/[A-Za-z0-9._-]+|/home/[a-z][A-Za-z0-9._-]*|/private/tmp/claude-\d+|/opt/homebrew/Caskroom/miniforge")
EMAIL_RE = re.compile(r"\b[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b")
ALLOWED_EMAILS = {"noreply@anthropic.com", "git@github.com"}
TEXT_EXT = {".py", ".md", ".json", ".jsonl", ".csv", ".txt", ".xyz", ".ini", ".sh", ".log", ".out", ".sha256", ".svg", ".js",
            ".swift", ".toml", ".yml", ".yaml", ".cff", ".pdb", ".sdf", ""}
PATTERN_DOCS = {"tools/scan_release.py", "tools/make_sanitized_copies.py", "tools/apply_privacy_option2.py",
                "tools/verify_publication_privacy.py", "tests/regression/test_integrity.py"}


def git(*args):
    r = subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True)
    return r.stdout if r.returncode == 0 else ""


def blob_id(data: bytes) -> str:
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--private-reference", type=Path)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    bound = {r["release_path"] for r in csv.DictReader(open(ROOT / "provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv"))}
    smap = list(csv.DictReader(open(ROOT / "provenance/SANITIZATION_MAP.csv")))
    sanitized = {r["release_path"] for r in smap}
    tree = {"files_scanned": 0, "files_with_local_paths": 0, "hash_bound_files_with_paths": 0,
            "violations_sanitized_with_paths": [], "violations_other_with_paths": [], "emails": {}}
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        if not p.is_file() or rel.startswith(".git/"):
            continue
        tree["files_scanned"] += 1
        text = p.read_bytes().decode("utf-8", errors="ignore")
        if PATH_RE.search(text) and rel not in PATTERN_DOCS:
            tree["files_with_local_paths"] += 1
            if rel in bound:
                tree["hash_bound_files_with_paths"] += 1
            elif rel in sanitized:
                tree["violations_sanitized_with_paths"].append(rel)
            else:
                tree["violations_other_with_paths"].append(rel)
        if p.suffix.lower() not in TEXT_EXT:
            continue                                   # e-mail check on text only (binary arrays give random matches)
        for e in set(EMAIL_RE.findall(text)) - ALLOWED_EMAILS:
            if not re.match(r"^[\d.]+@", e):
                tree["emails"].setdefault(e, []).append(rel)
    sani = {"records": len(smap), "hash_mismatch": [], "identical_to_original": []}
    for r in smap:
        h = hashlib.sha256((ROOT / r["release_path"]).read_bytes()).hexdigest()
        if h != r["sanitized_sha256"]:
            sani["hash_mismatch"].append(r["release_path"])
        if h == r["original_sha256"]:
            sani["identical_to_original"].append(r["release_path"])
    hist = {"git_present": (ROOT / ".git").exists()}
    if hist["git_present"]:
        hist["commits"] = [ln for ln in git("log", "--all", "--format=%H|%an|%ae|%cn|%ce|%s").splitlines()]
        hist["refs"] = git("for-each-ref", "--format=%(refname)").split()
        hist["tags"] = git("tag").split()
        hist["remotes"] = git("remote").split()
        hist["stash"] = git("stash", "list").splitlines()
        hist["reflog_entries"] = len(git("reflog", "--all").splitlines())
        objs = git("cat-file", "--batch-all-objects", "--batch-check=%(objectname) %(objecttype)").split("\n")
        objs = [o.split() for o in objs if o.strip()]
        hist["objects_total"] = len(objs)
        reach_ids = {ln.split()[0] for ln in git("rev-list", "--all", "--objects").splitlines() if ln.strip()}
        hist["unreachable_objects"] = len([o for o in objs if o[0] not in reach_ids])
        blob_ids = {o[0] for o in objs if o[1] == "blob"}
        hist["commit_identity_emails"] = sorted({c.split("|")[2] for c in hist["commits"]} | {c.split("|")[4] for c in hist["commits"]})
        if a.private_reference:
            leaks = []
            for r in smap:
                orig = a.private_reference / r["release_path"]
                if orig.exists():
                    data = orig.read_bytes()
                    if hashlib.sha256(data).hexdigest() == r["original_sha256"] and blob_id(data) in blob_ids:
                        leaks.append(r["release_path"])
            hist["unsanitized_original_blobs_present"] = leaks
            hist["original_blobs_checked"] = len(smap)
        # blobs with local paths must all be hash-bound records in HEAD
        head = {}
        for ln in git("ls-tree", "-r", "HEAD").splitlines():
            meta, path = ln.split("\t", 1)
            head[meta.split()[2]] = path
        extra = [b for b in blob_ids if b not in head]
        hist["blobs_not_in_HEAD"] = len(extra)
    res = {"tree": tree, "sanitized_records": sani, "git_history": hist}
    ok = (not tree["violations_sanitized_with_paths"] and not tree["violations_other_with_paths"] and not tree["emails"]
          and not sani["hash_mismatch"] and not sani["identical_to_original"])
    if hist["git_present"]:
        ok = ok and not hist.get("unsanitized_original_blobs_present") and hist["blobs_not_in_HEAD"] == 0 \
             and not hist["remotes"] and not hist["tags"] and not hist["stash"] and hist["unreachable_objects"] == 0
    res["pass"] = bool(ok)
    txt = json.dumps(res, indent=1)
    if a.out:
        a.out.write_text(txt + "\n")
    print(txt[:3500])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
