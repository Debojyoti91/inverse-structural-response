# Data inventory

All values in the manuscript and SI come from the records listed here. Paths are relative to the package root unless
they start with `../` (meaning the publication folder).

| Paper element | Data (in this release) | Origin in research archive |
|---|---|---|
| Fig. 1 (schematic) | none (drawn from equations) | — |
| Fig. 2, Case 1 (triazine closure), Table 1 rows 1–2 | `../SOURCE_DATA/Fig2/*.csv`; `archive_mirror/stage31/consolidation/isr_three_demonstrations/results/case1.json`; `geometries/124triazine_*.xyz` | Stage 23 setup + Phase-2 demonstration analysis |
| Fig. 3, Case 2 (mechanism; Stage-32 paragraph) | `../SOURCE_DATA/Fig3/*.csv`; `results/case2.json`, `results/mode_characters.csv` | demonstrations Case 2; Stage 28 setup |
| Fig. 4, Case 3 (methylaminyl pole; pole rule) | `../SOURCE_DATA/Fig4/*.csv`; `results/case3.json`, `results/pole_rule_stage17.json`; `geometries/methylaminyl_*.xyz` | Stages 10–12, 17 |
| Fig. 5, Case 4 (prospective heterocycles) | `../SOURCE_DATA/Fig5/*.csv`; `archive_mirror/stage31/run/release2/RELEASE2_RESULTS.json`, `release3/RELEASE3_RESULTS.json` | Stages 30–31 |
| Extended Data Fig. 1 (selection replay) | `../SOURCE_DATA/ExtendedData1/*.csv`; `stage31/consolidation/counterfactual/MATCHED_METHOD_RESULTS.json` | Stage 31 counterfactual audit |
| SI S10–S12, Supplementary Figs 1–9 (Stage 32) | `../SOURCE_DATA/SuppFig1–9`; `archive_mirror/stage32_isr_comparative_benchmark/**` (frozen protocol, 22 QM records, raw `.out` logs, RUN_001 evaluation, finalization and Phase-IV CSV/JSON) | Stage 32 Phases II–IV |
| Stage-32 derivative inputs | `archive_mirror/stage28/phaseB/setup/{acrolein,vinylacetylene}/{system,r0_ref}.npz` (Hessian, gradient, R0) | Stage 28 |

Units: energies are in eV or kcal mol⁻¹ as labelled in the column names; geometries are in Å; the Fukui target δf⁻ is in electrons.

**Archive files that are not in this release** are listed with reasons in `manifests/ARCHIVE_MIRROR_SHA256.json` →
`excluded_archive_dependencies`. They include SCF checkpoints, orbital arrays, finite-difference stencil point files and
the full heterocycle QM outputs. They remain in the authors' archive.
