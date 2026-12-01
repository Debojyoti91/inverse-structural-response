# Privacy assessment: local filesystem paths in verbatim records

**Status: Option 2 applied (author decision, 2026-11-30) to this publication repository.** The private
integrity-reference repository, which keeps all records byte-identical to the archive, is maintained separately
and is not published (see "Repositories" below).

## Findings

| Item | Finding |
|---|---|
| Verbatim records containing local paths (before Option 2) | **245** archived text records (JSON, logs, CSV, archived scripts); none of the release-authored code or docs |
| What those paths expose | the macOS account name, the local directory layout (`~/Desktop/…`, `~/Downloads/…`, `~/opt/…`), the Homebrew/Miniforge conda prefix, a temporary sandbox path, and, in a few records, the file name of an earlier manuscript draft |
| Not found anywhere | credentials, tokens, private keys, e-mail addresses (other than the commit trailer and Git identity below), personal names in content, hostnames, internal URLs, IP addresses |
| Git metadata | the single publication commit carries the configured Git identity (a name and a GitHub no-reply address) and the commit-message co-author trailer; these become public when pushed |

## Integrity constraint and the corrected classification

A record is **hash-bound** if its original SHA-256 is recorded anywhere else in the release. Such a record cannot be
altered without breaking a recorded integrity link. The first assessment searched three kinds of manifest only and
reported 177 hash-bound and 68 free files. A full search of every text record for each file's SHA-256 found **34
further bindings**, in archived Stage-30/31 integrity snapshots, the Stage-32 source-data manifest, the KSI evidence
index and the Figure 6 input/deliverable manifests:

| Class | Files |
|---|---|
| Hash-bound, kept byte-identical (listed with their binding records in `provenance/HASH_BOUND_RECORDS_WITH_LOCAL_PATHS.csv`) | **211** |
| Not hash-bound, **replaced by sanitized copies** under Option 2 (`provenance/SANITIZATION_MAP.csv`) | **34** |

Option 2 is defined as sanitizing non-hash-bound records only, so that all integrity checks still pass. It was
therefore applied to the 34 truly unbound files, not to the 68 estimated earlier.

## What Option 2 changed

- 34 files: each home-directory prefix → `<HOME>`; the sandbox temp prefix → `<TMP>`; the conda prefix → `<CONDA>`.
  No scientific content, number, precision or frozen prediction is affected. None of the 34 is a frozen-prediction
  record or a numerical input. Two are original plotting scripts (`figure1_corrected.py`, `figure5_corrected.py`)
  in which only the absolute-path lines changed. `figures/reproduce_figures.py` rewrites exactly those lines,
  and the regenerated figures remain byte-identical.
- `provenance/SANITIZATION_MAP.csv`: for each file, the archive source, the **original SHA-256 (= archive)** and the
  **sanitized SHA-256** in separate columns, the replacement count, the rules and `status = SANITIZED_NOT_BYTE_IDENTICAL`.
- `provenance/ARCHIVE_TO_RELEASE_MAP.csv`: those 34 rows keep `source_sha256` (original). `release_sha256` holds the
  sanitized hash and `verified_identical = SANITIZED_NOT_BYTE_IDENTICAL`. They are never presented as byte-identical.
- Tool: `tools/apply_privacy_option2.py` (it refuses to run on a copy with Git history).

## Residual exposure accepted under Option 2

The 211 hash-bound records keep the account name and directory layout. Some also keep the earlier draft
manuscript file name: Stage-32 finalization records and the Stage-31 manuscript-integration records. This is
inherent to Option 2. Options 3 and 4 below remain available if this is not acceptable.

## Repositories and Git history

| Repository | Path (local) | History | Content |
|---|---|---|---|
| Private integrity reference (**do not publish**) | `SI_GEOMETRIES/inverse-structural-response/` | commits `9397913`, `c774f21` | all records byte-identical to the archive, including the 34 unsanitized originals |
| Publication repository (this one) | `SI_GEOMETRIES/inverse-structural-response-public/` | a single new commit, **no shared history** with the private repository | Option-2 tree |

The publication repository was created from the private commit `c774f21` tree with `git archive` (no `.git`), then
Option 2 was applied and the release records were regenerated *before* `git init`. Its history therefore never
contains the unsanitized versions of the 34 files. The working tree is verified in `validation/PRIVACY_VERIFICATION.json`.
The Git history and object database are verified after committing with
`python tools/verify_publication_privacy.py --private-reference ../inverse-structural-response`, which checks that no
blob equals an unsanitized original, there are no unreachable objects, remotes, tags or stashes, and lists commit identities.

## Other options (not applied)

1. Publish verbatim (all 245 with paths).
3. Sanitize all 245 and re-base the 211 hash-bound checks on the sanitized hashes, depositing the originals in an
   access-controlled archive.
4. Keep the repository private or delay release.
