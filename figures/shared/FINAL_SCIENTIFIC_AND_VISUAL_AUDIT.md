# Scientific and visual audit — draft reconstructions

These are reproducible draft figures, not yet verified publication-ready figures. The requested comprehensive raw-output and SI-table cross-check and full-resolution individual-panel review are incomplete. The archive tables, rather than newly run QM, supply the scientific values.

## Manuscript versions

- `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/FINAL_MANUSCRIPT_v3.docx`, modified 2026-10-27 10:58:57 CDT.
- `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/FINAL_SUPPLEMENTARY_INFORMATION_v2.docx`, modified 2026-10-26 23:26:16 CDT.

The archive README identifies these as current. The main legends for Figures 2–5 were inspected; broad content and the 2 meV and ±8% bands agree with the plotted archived tables. A complete numerical comparison against all SI tables has not been performed.

## Provenance by panel

All panels use **ARCHIVED-SOURCE-DATA**, except Figure 5b, whose frozen values are **MANUSCRIPT-REPORTED** from `stage31/consolidation/SCIENTIFIC_AUDIT.md`, transcribed to `fig5_frozen_forecasts.csv`. Geometry bond connectivity is inferred from interatomic distances for rendering; positions and arrows use archived coordinates and vectors. No panel uses synthetic measurements. Figure 2b subtracts the target from the QM value; the source column named `abs_error_e` includes signed values and is not used as an absolute error.

- Figure 2 a: `fig1_geometry.csv` (×60); b, c: `fig1_replicates.csv` and `fig1_targets.csv`.
- Figure 3 a, c: `fig2_modes.csv`; b: `fig2_compliance_by_category.csv`; d: `fig2_displacement.csv` and `fig2_energy_ladder.csv`; e: `fig2_price_curves.csv` and `fig2_energy_ladder.csv`; f: `fig2_crosstalk.csv`. Compliance shares sum to 1; angle contributions sum to 2.03782573225 degrees, consistent with +2.04 degrees in the main legend. The six dominant modes are not separately highlighted; mode-class colors lack a legend and do not correspond consistently to PED category colors. The angle-only route is shown as its available model point, not a curve. These panels need revision before publication.
- Figure 4 a, d: `fig3_methylaminyl_guard.csv`; b, c: `fig3_surrogate_branch.csv`, `fig3_poles.csv`, `fig3_roots.csv`; e: `fig3_endpoints.csv`; f: `fig3_pole_rule.csv`. Pole λΛ products differ from 1 by at most 3.14e-14. Lines are split at each recorded pole and at gaps. Stationary roots are taken from the archived table; their residuals have not been independently evaluated against stored matrices. The original formulation is in `scripts/stage12_common.py` and `scripts/run_stage12_model.py`; the frozen benchmark thresholds are in `stage31/consolidation/isr_three_demonstrations/analysis/a3_pole_rule_stage17.py`. There are 6 TP, 3 FN, 1 FP and 5 TN classifiable paths plus one no-quadratic-root fallback. Co-located points overlap, so outcomes are not all visually distinguishable; a better benchmark presentation remains necessary.
- Figure 5 a: `fig5_slope_transfer.csv`; b: frozen forecast values from the audit, with QM comparison rounded as reported; c: `fig5_decomposition.csv`; d: `fig5_tier2_landscape.csv`; e: `fig5_t02_conformers.csv`; f: `fig5_thermal.csv`. The decomposition identity is exact to the stored precision in all nine rows. The classification column is retained in the source CSV but not displayed in panel c. Figure 5a lacks a symbol legend for development, prospective and indeterminate cases; crowded labels in 5d require further refinement. T02's forecast is an interval, not a fitted point.

## Visual review and reproduction

Opened a composite of all four final PNGs and the full-resolution Figure 5 PNG; replaced unsupported superscript glyphs by using DejaVu Sans, corrected several overlapping labels, and regenerated outputs. This does not constitute the requested complete individual full-resolution and print-size review. Some Figure 5 screening labels remain crowded. Figure 4f text overlaps a point. The Figure 3 molecular fields and small-panel typography need a further publication-size review. No claim of flawless layout is made.

Run `MPLCONFIGDIR=/tmp/isr_matplotlib <HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/stage18/.venv18/bin/python ISR_Publication_Figures/rebuild_all_figures.py` from the workspace. Requires Matplotlib, NumPy and pandas. PNG is 600 dpi; SVG text is editable. The original research files were not modified.

## Follow-up validation and inspection

A subsequent revision replaced panel 4f with an unjittered 16-path categorical display, added motion-class color consistency and six dominant-mode labels in Fig. 3, and added Fig. 5 development, prospective, E1 and indeterminate labels. Output rebuilding completed successfully. Each pre-final-revision PNG was opened individually at full resolution, and each revised PNG was viewed individually at a 1,063-pixel-wide preview (150 pixels per inch at a 180 mm display width). Figure 5 was opened again at full resolution after a later labeling revision. Small crowded labels in Figure 5d prompted a further adjustment; the final revision has not received another complete visual inspection. Figure 3a's clustered mode labels and Figure 4b's nearby stationary roots need close review at print size.

Independent root check: `Figure_4/verify_roots.py` reads K and b from `stage10/screening/methylaminyl/stage1` and W from `stage11/methylaminyl/W_omega_modes_0.003.npy`. The results in `Figure_4/root_residual_check.csv` cover all 12 reported roots. Maximum relative matrix-stationarity residual is 1.18e-15; maximum electronic-target residual is 2.84e-15 eV; tangent-space negative-eigenvalue counts agree with every archived root classification. Recomputed pole locations agree to 1.82e-12 in multiplier units. Plotted sampled branches are split at every pole and tabulation gap. This verifies the mathematical model, not the independent QM endpoint energies.

The following statuses use PASS only for the specific checks listed, not a claim that every manuscript/SI/raw value has been audited. UNVERIFIED means the requested complete cross-check remains outstanding. Visual status is provisional because the final changes were not all re-opened after rebuilding.

| Panel | Numerical provenance | Scientific status | Visual status / limitation |
|---|---|---|---|
| 2a | ARCHIVED-SOURCE-DATA | UNVERIFIED; stored coordinates and vectors; ×60 and angle sum match main legend | UNVERIFIED after final rebuild; arrows cross atom symbols |
| 2b | ARCHIVED-SOURCE-DATA | UNVERIFIED; signed error calculated as QM minus target; band checked | UNVERIFIED after final rebuild |
| 2c | ARCHIVED-SOURCE-DATA | UNVERIFIED; archived ratios | UNVERIFIED after final rebuild |
| 3a | ARCHIVED-SOURCE-DATA | UNVERIFIED; 21 modes, six largest highlighted, compliance sums to 1 | UNVERIFIED; adjacent mode labels require close print review |
| 3b | ARCHIVED-SOURCE-DATA | UNVERIFIED; PED shares | UNVERIFIED after final rebuild |
| 3c | ARCHIVED-SOURCE-DATA | PASS for sum: 2.03782573225° agrees with 2.04° legend; individual raw values UNVERIFIED | UNVERIFIED after final rebuild |
| 3d | ARCHIVED-SOURCE-DATA | UNVERIFIED; harmonic costs, no unweighted QM claim | UNVERIFIED; arrows cross some atomic symbols |
| 3e | ARCHIVED-SOURCE-DATA | UNVERIFIED; analytic samples and QM endpoints; angle-only point rather than full curve | UNVERIFIED after final rebuild |
| 3f | ARCHIVED-SOURCE-DATA | UNVERIFIED; odd/even quantities from table | UNVERIFIED after final rebuild |
| 4a | ARCHIVED-SOURCE-DATA | UNVERIFIED; rounded values agree with main legend | UNVERIFIED after final rebuild |
| 4b | ARCHIVED-SOURCE-DATA; RAW-RECOMPUTED root and pole checks | PASS for model roots, stationary character, poles and segmentation; other quantities UNVERIFIED | UNVERIFIED; roots close together |
| 4c | ARCHIVED-SOURCE-DATA; RAW-RECOMPUTED root and pole checks | PASS for model root checks and segmentation; branch samples otherwise UNVERIFIED | UNVERIFIED after final rebuild |
| 4d | ARCHIVED-SOURCE-DATA | UNVERIFIED; constrained solution identified as found, not global | UNVERIFIED after final rebuild |
| 4e | ARCHIVED-SOURCE-DATA | UNVERIFIED | UNVERIFIED after final rebuild |
| 4f | ARCHIVED-SOURCE-DATA | PASS for 16 recorded path outcomes and frozen threshold transcription; independent cohort recomputation UNVERIFIED | UNVERIFIED; small labels at print width |
| 5a | ARCHIVED-SOURCE-DATA | UNVERIFIED; conditional predictions distinguished from frozen forecasts | UNVERIFIED after final rebuild |
| 5b | MANUSCRIPT-REPORTED (consolidation audit) | UNVERIFIED against original freeze files; T02 shown as interval | UNVERIFIED after final rebuild |
| 5c | ARCHIVED-SOURCE-DATA | PASS for N=A+C+R to stored precision; QM and classifications otherwise UNVERIFIED | UNVERIFIED after final rebuild |
| 5d | ARCHIVED-SOURCE-DATA | UNVERIFIED; all 12 candidates and matched reference included | UNVERIFIED; final labeling needs reinspection |
| 5e | ARCHIVED-SOURCE-DATA | UNVERIFIED | UNVERIFIED after final rebuild |
| 5f | ARCHIVED-SOURCE-DATA | UNVERIFIED; electronic and thermal quantities separated | UNVERIFIED after final rebuild |

A comprehensive comparison of every plotted value with both DOCX documents and original calculation outputs remains incomplete. The publication-readiness requirement therefore remains unmet; do not treat these figures as finally certified.

## Follow-up value-level work

`FINAL_VALUE_LEVEL_VALIDATION.csv` contains 25,560 records generated by `build_validation_ledger.py`: 25,538 archive-integrity comparisons, 18 raw-record/root checks, and four SI-label discrepancies. An archive-integrity PASS means only that a copied numerical input agrees with the archived source file and does **not** certify agreement with manuscript tables or raw QM outputs. The ledger is not complete for every plotted object: some fixed plot references, derived curve ordinates, and molecular rendering elements remain to be itemized. Blank manuscript and SI fields mean no value-level comparison was completed, not that the manuscript or SI lacks the value. Category values and transformations are included where specified by the ledger generator. Accordingly this ledger does not certify any full figure.

Figure 5b: `stage31/library/group1/PREDICTIONS.json` hashes to `b28201bc6dc5186fe6b81c8e121203544764db76ec89b2080056dfdeaf65cb06`, matching `stage31/freeze/FREEZE_SHA256.json`. The stored T01 forecast −16.4909223, T02 interval [−8.96698872, −7.2630063], and T03 forecast −9.7609077 agree with the two-decimal plotted values. SI S9 independently states the same rounded predictions. Subsequent QM comparison values agree with the rounded B3LYP archived decomposition table; they have not been independently recalculated from raw QM outputs.

Discrepancy: SI Supplementary Table S3 labels its error column as absolute, but prints four negative signed differences for the 1,2,3-triazine and 1,2,5-thiadiazole rows. The archive's field is likewise named `abs_error_e` while storing those negative signed differences. Figure 2b explicitly plots signed `qm_change_e − target_e`; this is consistent with its axis and main-figure legend. Do not interpret S3's negative values as absolute errors; correction of the original SI is outside this working directory.

Figure 4f's top and bottom cells were clipped in the inspected image; its y limits were corrected and the master rebuild succeeded. This last change has not been individually re-inspected, and the preceding panel-level UNVERIFIED visual statuses remain applicable. No fresh QM calculations were run.

## Publication-layout revision

The Figure 3 molecular fields and model-energy panel were enlarged, the shared molecular renderer now scales to the archived arrow endpoints, and Figure 5 screening labels were repositioned. The corrected Figure 4f was inspected at full resolution and all 16 cells were visible. The separate `SI_TABLE_S3_CORRECTION_NOTE.md` records the SI issue without editing the original.

`verify_analytic_endpoints.py` independently rebuilds χ = ΣJ²/K from `stage23/setup/triazine124/system.npz`; the three Fig. 3 energy curves agree with x²/(2χ), x²/(2rχ), and the archived unweighted energy multiplier to within 6.3e−11 kcal mol−1, using stored r and conversion constants. For 120 sampled Fig. 4 branch points, direct solutions of (K−λW)q=λb agree with archived electronic shifts within 9.8e−16 eV and torsion amplitudes within 2.0e−14. The plot splits segments at documented poles. The two triazine charge changes agree with the Stage 23 challenge records to 4e−18 e, and QM energy changes to 2.2e−10 kcal mol−1 after conversion. Other QM endpoint values and all remaining manuscript/SI value-level comparisons remain unverified independently, as recorded above. No QM was rerun.

Visual review: the revised figures were opened individually at full resolution and in separate 1,063-pixel-wide previews representing approximately 180 mm at 150 pixels/inch. Figure 4f was checked after correction; the outer cells are no longer clipped. The Figure 5d labels were repositioned and checked as a high-resolution crop, then its legend was shortened. The final master rebuild succeeded and the overview montage was regenerated from those outputs. Very close alternative roots in Figure 4b remain visually superposed at this scale; their values and classifications are available in the source table and root-validation CSV. Not all other independent QM endpoints have been checked against original logs, so the figures should not be described as fully raw-verified.
