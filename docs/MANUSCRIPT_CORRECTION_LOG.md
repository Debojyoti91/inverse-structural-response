# Manuscript correction log

Corrections identified during release verification. The manuscript and SI files are **not** edited by this
repository. Each entry gives the exact text to change, for the authors to apply. Frozen prediction
records and archived scientific records are not modified.

**Documents audited:** `ISR_Nature_Manuscript_Final_Response.docx` (SHA-256 `8fc62768…ecf`) and
`ISR_Supplementary_Information_Final_Response.docx` (SHA-256 `57ff1049…ccf`). The requested
`ISR_Nature_Manuscript_L21_Corrected.docx` and `ISR_Supplementary_Information_L21_Corrected.docx` were **not
found** on the preparation machine (searches on 2026-11-30 at 20:3x and 23:27 CST: Spotlight, the home
directory, the full local disk and iCloud). These entries are therefore located in the *Final_Response* versions.
They must be re-checked against the L21-corrected versions, which have not been verified and are not assumed
to be identical.

## MC-1: Wu–Boxer ISR-2 mean absolute error (rounding)

| | |
|---|---|
| Quantity | mean absolute error of the second-order (ISR-2) directional field predictions against same-protocol DFT at the 0.10 and 0.20 Å endpoints |
| Full-precision value | **0.2148 MV cm⁻¹** (0.214790527790457; recomputed from the 30 orientation-resolved DFT fields by `tools/reproduce_manuscript_numbers.py` and `tests/regression/test_ksi.py`; equals `SECOND_ORDER_VALIDATION.json` aggregate) |
| Correct two-decimal value | **0.21 MV cm⁻¹** |
| Printed value | 0.22 MV cm⁻¹ |
| Probable origin | consistent with averaging errors first rounded to 0.045 and −0.385 (mean 0.215); the historical rounding path is not recorded |
| Effect on conclusions | none: the relative reduction stays "about 91 %" (91.35 % at full precision); individual errors 0.7 % and 3.3 % are unchanged |

**Occurrences requiring correction in the manuscript documents.** The full text of both documents was
searched, including table cells, captions, text boxes and equation runs:

| Document | Location | Current text | Corrected text |
|---|---|---|---|
| SI | Section S20.2, paragraph after Supplementary Table S29 | "MAE decreases from approximately 2.48 to 0.22 MV/cm (about 91%); small differences from values calculated from rounded endpoints are expected." | "MAE decreases from approximately 2.48 to 0.21 MV/cm (about 91%)." The clause about rounded endpoints can then be deleted, at the authors' discretion. |
| Main text | — | no occurrence (the MAE is not quoted in the main text, Methods or legends) | — |
| Figure 6 artwork | — | no MAE printed in the figure (the approved Figure 6 validation records `MAE_display = 0.21`) | — |

**Occurrences in archived records (not edited; listed for completeness).** These are verbatim archived
records whose hashes are bound to the KSI release manifest. They keep the historical value, and this log is the
correction record:

- `benchmarks/ksi_electrostatics/ksi_release/manuscript/02_SI_SECTION_S20_WU_BOXER_BENCHMARK.md`, line 147: "MAE against own DFT: 2.48 (first order) → **0.22** (second order)".
- `benchmarks/ksi_electrostatics/ksi_release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark/second_order/SECOND_ORDER_BENCHMARK_REPORT.md`, line 99: MAE table entry "**0.22**".

**Release documentation updated:** `validation/NUMERICAL_REPRODUCTION_REPORT.md` (now compares with the
corrected value and flags MC-1), `docs/KNOWN_LIMITATIONS.md`, `docs/RELEASE_NOTES_v1.0.0.md`,
`validation/FINAL_RELEASE_REPORT.md` and `validation/FINAL_RELEASE_VALIDATION.json`.

## No other numerical corrections

All other 94 manuscript numbers checked in `validation/NUMERICAL_REPRODUCTION_REPORT.md` agree at printed
precision. Every main and supplementary table and figure number referenced in the reproducibility map is present
in the *Final_Response* documents (6 figures, Table 1, Extended Data Figs 1–10, Supplementary Fig. 1,
Supplementary Tables S1–S29).

---

## v2.0.0-rc.2: authoritative LaTeX package

The entries above concern the v1 drafts. For v2, the manuscript was audited against the authoritative LaTeX package
`ISR_LaTeX_Spectroscopy_Revision.zip` (SHA-256 `2004e3ad2b09b85a9a033f41d246c84e6f4d137983289838584f1fc2bcd7851b`).
Every quantity in the Level-2 ledger was compared at printed precision. The package itself is not edited.

**MC-1 does not carry over.** The Wu–Boxer ISR-2 mean-absolute-error sentence does not appear in the authoritative
version.

### Corrections

**V2-C1, table S11A (`tables/S16.tex`).**
- C₁₂H₁₄, constrained, cold start: change `0.630` to **`0.634`** core-h.
- The run record `C12H14/cco_cold/result.json` gives 0.633720204035441. The scaling-equivalence audit reports 0.634
  for the same run.
- The main text ("0.63 core-hours") is correct.
- Level-2 check: `MF.C12.cold_S11`.

**V2-C2, Data S1 'S11 Performance'.**
- D19 is stored as 0.63 and displays 0.630. Change it to 0.633720204035441 (displays 0.634).
- D20 is stored as 1.72 and displays 1.720. Change it to 1.7187721784909566 (displays 1.719).
- D14 and D15 are stored rounded but display correctly.
- Level-2 checks: `DS1.S11.D19` and `DS1.S11.D20`.

**V2-C4, Data S1 'Spectroscopy'!G76:G85.**
- The label "Open source" is inaccurate for most of the ten spectroscopic sources.
- Replace it with the access route or licence of each source; see `docs/THIRD_PARTY_DATA.md`.

### Optional clarifications

**V2-C3, SI frontier-orbital paragraph.** Define the "π subset": butadiene, vinylacetylene, acrylonitrile and MMN.
Acrolein's HOMO is the oxygen lone pair (0.891).

**V2-C5, caption of table S12.** The three later-campaign rows already exclude the reference-derivative setup.

No conclusion changes. The nine statements that rc.1 could not verify are all supported by archived records
(`reproduction/statements.py`). The exact replacement text and the unified diffs are in the release candidate's
`PROPOSED_MANUSCRIPT_CORRECTIONS.md` and `.patch` (not part of this repository).
