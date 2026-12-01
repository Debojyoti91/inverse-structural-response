# Stage-29 integrity file: resolution under your conditional authorisation (2026-10-21)

**The event** (also in `stage30/INTEGRITY_NOTE.md`). At 14:00:31 I re-ran `stage29/phase0/code/p0_integrity.py verify`. It overwrote `stage29/phase0/run/INTEGRITY_POST.json`. The new content reports FAIL. Its only entries are the 9 newly created `stage30/` files under "added": that verifier excluded `stage29/` from its scan but not `stage30/`. No Stage 0–29 file had changed.

**Evidence preserved.**
- The overwritten file is copied, unchanged and with its timestamp, to `stage30/integrity/stage29_INTEGRITY_POST_as_overwritten_20261021T140031.json`.
- sha256 `823be7b9e409017209ee4ed45395035aa8c505d81b615e9bd8476971a92c4a2a`, identical to the file still in `stage29/`.

**Authentic restoration: not possible.**
- No hash of the original file was ever recorded. The Phase-0 tree snapshot `PRE_PHASE0_TREE.json` excludes `stage29/` by design, and no freeze manifest covers `run/` outputs.
- There are no APFS local snapshots (`tmutil listlocalsnapshots /` lists none). The Time Machine destination could not be mounted. The directory is not a git repository.
- The original's content is known only as reported in `stage29/phase0/PHASE0_REPORT.md` §9 (PASS; 288,077 files; nothing changed, added or missing). That is not a byte-level record.
- Per your condition, **no replacement was written.** The overwritten file stays in place in `stage29/`, and no other Stage-29 record was modified.

**Reading guide for Stage 29.** `stage29/phase0/run/INTEGRITY_POST.json` (written 14:00:31) is a post-hoc re-run whose FAIL comes solely from the 9 Stage-30 files. The Phase-0 integrity conclusion rests on the PASS verifications I ran and reported during Phase 0 (13:27:43 and later). Those runs were overwritten too; their result is preserved only in the report text.

**Future checks.**
- `stage30/tools/integrity_readonly.py` is read-only on everything outside `stage30/`, excludes `stage30/` by construction, and writes only under `stage30/integrity/`.
- Its baseline `BASELINE_STAGES_0_29.json` (288,114 files, sha256 each, including the current Stage-29 files and this overwritten record) was taken before any Stage-30 QM, and it is never overwritten.
- No earlier stage's verifier will be executed again.
