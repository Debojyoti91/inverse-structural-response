# Stage 30 — integrity note (my error, reported and not repaired)

**What happened.** At 14:00:31 on 2026-10-21 I re-ran `stage29/phase0/code/p0_integrity.py verify` to confirm nothing had changed. That script writes its result. It therefore **overwrote the Stage-29 file `stage29/phase0/run/INTEGRITY_POST.json`**.
- The previous content was the Phase-0 closing record: PASS, 288,077 files, nothing changed, missing or added.
- The new content says FAIL. Its only entries are the 9 new `stage30/` files listed as "added", because the script excludes `stage29/` but not `stage30/`.

**State verified read-only afterwards:**
- Stages 0–28: 288,077 files; 0 changed, 0 missing, 0 added against `stage29/phase0/freeze/PRE_PHASE0_TREE.json`.
- Stage-29 frozen files match their freeze hashes or, for the three code files changed by the logged pre-result fixes, the last hashes in `freeze/CODE_CHANGE_LOG.jsonl`.
- The only Stage-29 file changed after Phase 0 is `run/INTEGRITY_POST.json`.

**Not done.** The file has not been restored. Following the project rule, a defect in a finished stage's output is reported and left untouched until you authorise a fix. The proposed fix:
- rewrite that file once, with a verification that excludes `stage29/` and `stage30/`;
- keep the current FAIL record alongside it as `INTEGRITY_POST_overwritten_20261021T140031.json`;
- leave every other value as it is.
