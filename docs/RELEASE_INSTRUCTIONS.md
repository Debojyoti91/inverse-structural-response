# Release instructions (for the authors)

> **v2 note (2.0.0).** These are the v1.0.0 steps, kept for the record. v2.0.0 is published as a single
> commit on top of v1.0.0 (`f47bdb6`); the intermediate release-candidate history is kept privately because it
> contains third-party values that are withheld from the public release. The author, licence and copyright
> rows below are resolved in v2.0.0 (sole author; MIT and CC BY 4.0, copyright (c) 2026 Debojyoti Das).

The repository was prepared locally and committed on branch `main`. **Nothing has been pushed and no
remote repository exists.**

## 1. Decisions required before making the repository public

| Item | Status | Action |
|---|---|---|
| Manuscript master version | `*_Final_Response.docx` used; `*_L21_Corrected.docx` not found | confirm (`docs/KNOWN_LIMITATIONS.md` §1) |
| Author list, affiliations, ORCID | **placeholders** in `CITATION.cff` (the manuscript title page itself reads `[Author name(s)]`) | fill in |
| Code licence | `LICENSE` holds an MIT **draft** with a placeholder copyright holder | confirm ownership (employer/institution policies, co-authors), then finalise |
| Data licence | `LICENSE-DATA` proposes CC BY 4.0 (draft) | confirm |
| Funding / acknowledgements | none recorded | add if required |
| Local paths in verbatim archived records | **Option 2 applied**: 34 unbound records sanitized; 211 hash-bound records keep the account name | accept the residual exposure, or choose Option 3/4 (`docs/PRIVACY_ASSESSMENT.md`) |
| Which repository to publish | **only** `inverse-structural-response-public/` (single commit, no unsanitized history) | never add the private integrity repository as a remote |
| Manuscript correction MC-1 | logged in `docs/MANUSCRIPT_CORRECTION_LOG.md` | apply to the SI; re-check against the L21-corrected master files |
| Repository name and visibility | proposed `inverse-structural-response`, **private** until approved | decide |
| DOI | none | archive the GitHub release on Zenodo, then insert the DOI into `CITATION.cff`, `README.md` and the manuscript Data/Code availability statements |

## 2. Local verification before pushing

```bash
cd inverse-structural-response
python -m venv .venv && . .venv/bin/activate
pip install ".[all]" pandas
python -m pytest -q                                   # unit + regression tests
python tools/reproduce_manuscript_numbers.py          # numerical reproduction report
python figures/reproduce_figures.py --out build/figures   # figure regeneration + comparison
python tools/release_check.py                         # manifest, scans, coverage (writes nothing)
```

## 3. Push (only after the decisions above)

```bash
cd inverse-structural-response-public                # the publication repository (NOT the private integrity repository)
git status                                            # must be clean
gh repo create <owner>/inverse-structural-response --private --source . --remote origin   # or create it in the web UI
git push -u origin main
git tag -a v1.0.0 -m "Inverse structural response v1.0.0 (publication release)"
git push origin v1.0.0
```

Without the GitHub CLI: create an **empty private** repository in the web interface (no README or
licence), then

```bash
git remote add origin git@github.com:<owner>/inverse-structural-response.git
git push -u origin main
git tag -a v1.0.0 -m "Inverse structural response v1.0.0 (publication release)" && git push origin v1.0.0
```

The GitHub Actions workflow runs on the first push. Its result cannot be claimed before then.

## 4. Size and large-file policy

The release tree holds 3184 files totalling 90.8 MB (excluding `.git/`); the largest file is under 10 MB. Git LFS is not needed. Raw QM outputs (about 27 GB) are not
in the repository. If they are to be released, deposit them separately (Zenodo / institutional
repository, split by stage) and cite the DOI. Do not add them to Git history.

## 5. Updating the release

Never edit files under `benchmarks/*/archive_records`, `archive_mirror`, `ksi_release` or any
frozen-prediction file. Add corrections as separate provenance records (example:
`provenance/T02_SOURCE_LABEL_ERRATUM.md`). After any change, regenerate the manifest with
`python tools/make_manifest.py` and re-run `tools/release_check.py`.
