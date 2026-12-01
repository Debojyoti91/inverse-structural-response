"""Write MANIFEST_SHA256.txt (``sha256  relative/path``, sorted) for every release file.

Excluded by definition: the manifest itself and mutable or generated, untracked content: ``.git/``,
the root ``build/`` output directory, ``__pycache__/``, ``.pytest_cache/``, ``*.pyc``, ``.DS_Store``. Verify with
``shasum -a 256 -c MANIFEST_SHA256.txt`` from the repository root or ``python tools/release_check.py``.
"""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NAME = "MANIFEST_SHA256.txt"
EXCLUDE_PARTS = {".git", "__pycache__", ".pytest_cache", ".venv", ".mplconfig"}
TOP_LEVEL_EXCLUDE = {"build", "dist"}  # only the repository-root build/ output; archived */build/ records are kept


def release_files():
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT)
        if p.is_file() and not (set(rel.parts) & EXCLUDE_PARTS) and rel.parts[0] not in TOP_LEVEL_EXCLUDE and rel.as_posix() != NAME and p.suffix != ".pyc" and p.name != ".DS_Store" and not any(x.endswith(".egg-info") for x in rel.parts):
            yield rel.as_posix(), p


def digest(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    lines = [f"{digest(p)}  {rel}" for rel, p in release_files()]
    (ROOT / NAME).write_text("\n".join(lines) + "\n")
    print(f"{NAME}: {len(lines)} files")


if __name__ == "__main__":
    main()
