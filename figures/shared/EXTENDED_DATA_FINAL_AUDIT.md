# Extended Data final scientific and visual audit

All ten requested figures and Supplementary Figures 1–9 were rendered as 600 dpi PNG, vector PDF and editable-text SVG. Every extended-data PNG was opened individually at full resolution and separately inspected at approximately 180 mm width (2126 pixels at 300 dpi). The master batch script ran successfully after the final rendering changes. Plotting reads existing archived source tables; no QM calculation or simulation was run. Main Figures 1–5 and the manuscript/SI were not edited.

| Figure | Panels | Provenance / validation | Visual status and limitations |
|---|---|---|---|
| 1 | replay | ARCHIVED-SOURCE-DATA; manuscript legend and second-certification costs checked; E1 rather than simple target attainment. | PASS; curves coincide where cumulative outcomes coincide; n=6, descriptive. |
| 2 | a,b | ARCHIVED-SOURCE-DATA; 16 entries, six failures, signed/absolute errors agree; ±2 meV. | PASS; roles and failures retained. |
| 3 | a,b | ARCHIVED-SOURCE-DATA; paired cell entries and 4/4 versus 2/4 counts match SI. | PASS; descriptive two-molecule comparison. |
| 4 | a,b | ARCHIVED-SOURCE-DATA; all 16 parity entries; target misses excluded from energy comparisons. | PASS; only vinylacetylene allows both compliance/gradient target-attaining comparison. |
| 5 | a,b | ARCHIVED-SOURCE-DATA; costs and all four replica differences; threshold units eV. | PASS; historical reused inputs are separate from validation campaign. |
| 6 | a,b,c | ARCHIVED-SOURCE-DATA; recomputed Spearman 0.95238095 across eight families; bonded-only DS = 0 in table. | PASS; panel c uses the actual paired-error thresholds 4.181766348 and 4.279160915 meV, yielding the intermediate D_S = 0.25; sampled archived sensitivity values were checked. The bonded-only line reproduces the archived frozen comparison, not a newly calculated sensitivity sweep. Correlation is exploratory. |
| 7 | a,b | ARCHIVED-SOURCE-DATA; 16 entries; |ρ| = |chord term|/strain confirmed to 7×10⁻¹⁷; iso-ratio guides computed analytically. | PASS; sign markers can nearly coincide because real coordinates are close; open outer outlines retain sign distinction without numerical jitter. |
| 8 | single | ARCHIVED-SOURCE-DATA; all 40 estimator rows, including two per-sign chords per family. | PASS; per-sign chords matched against archived response files and drawn open for negative, filled for positive; categorical offsets preserve values. The ±2 meV band is a tolerance, not a confidence interval. Shared inputs mean the four estimators are not statistically independent. |
| 9 | a,b | ARCHIVED-SOURCE-DATA; all four mode-share sums equal 1 within displayed precision. | PASS; very small mode shares are retained and approach the baseline. |
| 10 | a,b | ARCHIVED-SOURCE-DATA; archived radical range and within-system correlation entries retained, together with acrolein QM comparator. | PASS; radical survey is retrospective surrogate-level electrophilicity, not independent QM validation. |

The current manuscript labels Extended Data 1 only. The SI labels its nine related figures Supplementary 1–9; the mapping of these to requested Extended Data 2–10 is new and is documented separately. All values shown are archive-based except the explicitly identified mathematical guides and the recomputed descriptive Spearman correlation. This is not a repeat of the earlier exhaustive raw-output audit; individual archived electronic values are not represented here as independently recomputed.

## Consolidated refinement and output verification

- Extended Data 1 uses different line styles and marker shapes without cost or outcome offsets. Figure 2 has a tolerance-region inset; Figure 4 has a low-energy inset and identifies unavailable acrolein comparisons without zero-valued marks. Closely coincident parity points retain their exact positions, with nested negative-target outlines.
- Figure 5 fresh campaign cost is 2.953360694492221 core-hours (2.9534 rounded); reused reference/gradient and Hessian inputs remain separate. Figure 7 uses nested larger negative-target outlines; Figure 9 frequencies are equally spaced categorical mode labels and peak annotations are rounded archived mode shares. Figure 10 displays typographic renditions of archived identifiers.
- Every PNG remains 4254 pixels wide, at 600.29 effective dpi at 180 mm; heights remain 2130, 2220, 2220, 2220, 2220, 2400, 2280, 2400, 3000 and 2700 pixels, respectively. All final PNGs were individually inspected at approximately 180 mm; the modified insets were checked at full resolution.
- Master rebuild completed after visual fixes. All 27 supplementary counterparts have SHA-256 hashes identical to their corresponding extended-data PNG, PDF or SVG, recorded in `EXTENDED_SUPPLEMENTARY_CHECKSUMS.csv`.
