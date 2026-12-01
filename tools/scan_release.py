"""Scan every release file for credentials, personal identifiers, absolute paths, junk files and size problems.

Writes validation/SECURITY_AND_HYGIENE_SCAN.json. Exit status 1 if any blocking finding is present:
credentials, private keys, e-mail addresses, absolute paths outside verbatim archived records,
bytecode or editor files, or files >= 50 MB.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP_DIRS = {".git"}
VERBATIM = ("benchmarks/heterocycle_energetics/archive_records/", "benchmarks/coordinate_selection/archive_mirror/",
            "benchmarks/coordinate_selection/original_", "benchmarks/ksi_electrostatics/ksi_release/",
            "benchmarks/ksi_electrostatics/collective_isr/", "benchmarks/molecular_response/data/", "benchmarks/nonlinear_response/data/",
            "benchmarks/collective_modes/data/", "benchmarks/heterocycle_energetics/audit/", "benchmarks/heterocycle_energetics/compound_identity/",
            "figures/Figure6/original/", "figures/shared/", "source_data/")
SECRET_PATTERNS = {
    "aws_access_key": r"AKIA[0-9A-Z]{16}", "github_token": r"gh[pousr]_[A-Za-z0-9]{36,}", "openai_or_anthropic_key": r"\bsk-(?:ant-)?[A-Za-z0-9_\-]{20,}",
    "slack_token": r"xox[baprs]-[A-Za-z0-9-]{10,}", "private_key": r"-----BEGIN (?:RSA |EC |OPENSSH |DSA )?PRIVATE KEY-----",
    "google_api_key": r"AIza[0-9A-Za-z_\-]{35}",
    "password_assignment": r"(?i)\b(?:password|passwd|secret|api[_-]?key|auth[_-]?token)\b\s*[:=]\s*['\"][^'\"\s]{6,}['\"]",
}
EMAIL = re.compile(r"\b[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b")
ABS = re.compile(r"(/Users/[^\s'\"<>]+|/home/[a-z][^\s'\"<>]*|/private/tmp/[^\s'\"<>]*|/opt/homebrew/[^\s'\"<>]*|[A-Z]:\\\\Users\\\\)")
INTERNAL_URL = re.compile(r"https?://(?:[a-z0-9-]+\.)*(?:internal|intranet|corp|local|lan)\b[^\s\"']*|https?://(?:10|192\.168|172\.(?:1[6-9]|2\d|3[01]))\.\d+\.\d+", re.I)
TEXT_EXT = {".py", ".md", ".json", ".jsonl", ".csv", ".txt", ".xyz", ".ini", ".sh", ".toml", ".yml", ".yaml", ".cff", ".log", ".out",
            ".sha256", ".svg", ".pdb", ".sdf", ".js", ".swift", ""}
ALLOWED_EMAIL_CONTEXT = ("noreply@anthropic.com", "git@github.com")  # commit attribution; SSH remote syntax


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main(out_path=None):
    files = [p for p in ROOT.rglob("*") if p.is_file() and not (set(p.relative_to(ROOT).parts) & SKIP_DIRS) and p.relative_to(ROOT).parts[0] != "build"
             and p.relative_to(ROOT).as_posix() != "validation/SECURITY_AND_HYGIENE_SCAN.json"]
    res = {"n_files": len(files), "total_bytes": sum(p.stat().st_size for p in files), "secrets": [], "emails": [],
           "absolute_paths_nonverbatim": [], "absolute_paths_verbatim_files": 0, "absolute_paths_verbatim_examples": [],
           "user_name_in_verbatim_paths": False, "internal_urls": [], "junk_files": [], "large_files": [], "binary_files": 0,
           "duplicate_binary_groups": []}
    by_hash = defaultdict(list)
    for p in files:
        rel = p.relative_to(ROOT).as_posix()
        size = p.stat().st_size
        if p.name in (".DS_Store", "Thumbs.db") or p.suffix in (".pyc", ".pyo", ".swp") or p.name.startswith("~$") or "__pycache__" in rel:
            res["junk_files"].append(rel)
        if size >= 10_000_000:
            res["large_files"].append({"path": rel, "MB": round(size / 1e6, 2)})
        if p.suffix.lower() not in TEXT_EXT:
            res["binary_files"] += 1
            if size > 1_000_000:
                by_hash[sha(p)].append(rel)
            continue
        if size > 20_000_000:
            continue
        text = p.read_text(errors="ignore")
        for name, pat in SECRET_PATTERNS.items():
            for m in re.finditer(pat, text):
                res["secrets"].append({"path": rel, "kind": name, "match": m.group(0)[:12] + "…"})
        for m in EMAIL.finditer(text):
            e = m.group(0)
            if e in ALLOWED_EMAIL_CONTEXT or e.endswith((".png", ".svg", ".json")) or re.match(r"^\d", e):
                continue
            res["emails"].append({"path": rel, "email_domain": e.split("@")[1]})
        if INTERNAL_URL.search(text):
            res["internal_urls"].append(rel)
        if ABS.search(text) and rel not in ("tools/scan_release.py", "tests/regression/test_integrity.py", "tools/make_sanitized_copies.py", "tools/apply_privacy_option2.py", "tools/verify_publication_privacy.py"):
            if rel.startswith(VERBATIM) or "/original_scripts/" in rel:
                res["absolute_paths_verbatim_files"] += 1
                if len(res["absolute_paths_verbatim_examples"]) < 5:
                    res["absolute_paths_verbatim_examples"].append(rel)
                if "/Users/ddas" in text:
                    res["user_name_in_verbatim_paths"] = True
            else:
                res["absolute_paths_nonverbatim"].append(rel)
    res["duplicate_binary_groups"] = [v for v in by_hash.values() if len(v) > 1]
    res["blocking"] = {k: bool(res[k]) for k in ("secrets", "emails", "absolute_paths_nonverbatim", "junk_files")}
    res["blocking"]["files_ge_50MB"] = any(f["MB"] >= 50 for f in res["large_files"])
    res["pass"] = not any(res["blocking"].values())
    if out_path is not False:
        out = Path(out_path) if out_path else ROOT / "validation/SECURITY_AND_HYGIENE_SCAN.json"
        out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: (v if not isinstance(v, list) else len(v)) for k, v in res.items() if k not in ("absolute_paths_verbatim_examples",)}, indent=1))
    return res


if __name__ == "__main__":
    sys.exit(0 if main()["pass"] else 1)
