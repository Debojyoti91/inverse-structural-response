# v1.0.0 — publication release (proposed tag)

First public release accompanying *Inverse structural response maps electronic targets onto molecular motion*.

## Software
- `isr` Python package: first-order inverse response and compliance; mass-weighted normal modes
  with translation/rotation projection; mode decomposition; symmetry parity; linear structural
  constraints; relaxed-coordinate retention; multi-property and selective paired control;
  second-order generalized spectrum, poles, exhaustive real-root enumeration and constrained-Hessian
  classification; pole/locality and conditioning diagnostics; classical harmonic fluctuation
  identities; directional expansions; archived acceptance criteria.
- Validated SPD solves (Cholesky, no explicit inverses), explicit errors for non-positive-definite,
  asymmetric, non-finite and uncontrollable inputs.

## Reproducibility
- 47 manuscript display items mapped to source data, scripts and original records
  (`docs/MANUSCRIPT_REPRODUCIBILITY_MAP.md`).
- 16 approved figure assets regenerate byte-identically from released data (Python 3.11.17 /
  matplotlib 3.11.2). For Figure 5 this is the archive-ID rendition; see the corrections below for the manuscript rendition.
- 95 manuscript numbers checked (see the corrections below).
- Frozen predictions verified byte-identical to their freeze manifests. L21 dependency audit and T02
  source-label erratum added.
- Previous KSI release (551-file manifest) merged unchanged.

## Release corrections (second commit, before tagging)
- Manuscript correction log added (`docs/MANUSCRIPT_CORRECTION_LOG.md`). MC-1: SI S20.2 ISR-2 MAE 0.22 → 0.21 MV/cm
  (full precision 0.2148). The numerical reproduction now checks the corrected value: 95/95 agree.
- Figure 5 manuscript rendition regenerated (`figures/Figure5/figure5_publication.py`): compound-number labels,
  manuscript wording and structure panel g. Plotted data are identical to the approved figure; archive mode is byte-identical.
- Supplementary Fig. 1: portable RDKit workflow (`figures/SupplementaryFigure1/structures.py`) without archive paths.
  The archive-ID rendition is byte-identical; numbered rendition generated; 23/23 identity checks.
- Per-item figure status made consistent (REPRODUCED-IDENTICAL / REPRODUCED-EQUIVALENT); privacy assessment and
  out-of-repository sanitized copies prepared; manuscript-document checker added.
- The requested `*_L21_Corrected.docx` manuscripts were not available; equivalence with them is unverified.

## Publication repository (privacy Option 2)
- Built from the private release tree with fresh history. 34 non-hash-bound verbatim records are replaced by
  path-sanitized copies (original and sanitized SHA-256 in `provenance/SANITIZATION_MAP.csv`; marked
  `SANITIZED_NOT_BYTE_IDENTICAL`). 211 hash-bound records are kept verbatim. All scientific outputs are unchanged.

## Not included / known limitations
See `docs/KNOWN_LIMITATIONS.md`. In particular: no QM is run; the paused Wu–Boxer minimum-energy
extension is archived as incomplete; the L21 matched-reference linkage remains unresolved; author,
licence and DOI metadata await confirmation.
