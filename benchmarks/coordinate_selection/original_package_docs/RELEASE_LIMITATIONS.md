# Release limitations

1. **Not deposited.** There is no public URL, DOI or accession number, and no public release timestamp. The Data/Code availability statements are placeholders.
2. **Partial self-containment.** The zero-QM checks in `REPRODUCTION.md` §A run from this package alone. Re-running the Cases 1–3 analysis (`run_all.sh`), the Stage-32 finalization/Phase-IV scripts, the document QC, and any QM requires the full research archive. Section A uses the frozen evaluator in-process, because its CLI re-hashes 621 archive files across Stages 10–31.
3. **Excluded intermediates.** SCF checkpoints, orbital arrays, finite-difference stencil files, W-tensor point files and the heterocycle QM outputs are excluded (size or duplication). They are listed in `manifests/ARCHIVE_MIRROR_SHA256.json`. Decide whether a fuller archive deposit (≈ GB scale) is wanted.
4. **Local paths in raw records.** 154 mirrored files (QM `.out` logs and JSON records) contain absolute paths that include the local macOS user name (`/Users/<user>/...`). They were not redacted, because the frozen evaluator verifies raw-log hashes. Decide before public release: keep them, or redact and re-hash with a documented redaction note.
5. **No emails or credentials** were found in the package (scan of all text, code and log files on 2026-10-27; see `qc/QC_RESULTS.json` → `secrets_scan_hits`, which is empty).
6. **Byte-identical figures** are verified only with matplotlib 3.11.2. PDFs embed timestamps and are not hash-compared.
7. **Platform.** All QM and analysis ran on macOS (arm64), Python 3.11.17. Cross-platform floating-point differences are expected at the 1e-12 level in derived quantities; reported values are rounded well above this.
8. **`document_build/html_to_pdf.swift` is unsafe** (runaway output). It is retained only as a record; do not run it.
