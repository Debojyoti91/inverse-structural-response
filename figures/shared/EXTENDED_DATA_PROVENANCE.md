# Extended Data: panel-level provenance

All numerical points are ARCHIVED-SOURCE-DATA; analytical identity lines, threshold references, categorical spacing, and iso-ratio lines are derived visual guides. The archived plots and current SI legends were read. Raw calculations were not independently rerun or comprehensively re-audited. The input CSVs are read directly from the paths below; SHA-256 digests record the source snapshots.

## Figure 01

Certified E1 outcomes and cumulative allocated core-hours for the four manuscript replay arms; descriptive, n=6.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/ExtendedData1/fig5_selection_replay.csv`
- SHA-256: `35e3dcf9d363a2ae8c901eac5453a0218a604348ebba8c718eccd87bbf050b49`
- Plotting entry point: `plot_extended_data_01.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 02

a acrolein, b vinylacetylene: all 16 signed candidate target errors and archived primary-success flags.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig1/FIGURE_1_SOURCE_DATA.csv`
- SHA-256: `9a326489878012ff12da1321d773b73dc85ee487168d3a96cfa46e97be3f589f`
- Plotting entry point: `plot_extended_data_02.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 03

a four molecule-by-sign paired absolute errors; b four archived success counts.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig2/FIGURE_2_SOURCE_DATA.csv`
- SHA-256: `38fff32cf0c16e62950fc785b6a63159c87b93801c25b1267515de223749aa90`
- Plotting entry point: `plot_extended_data_03.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 04

a 16 independent-QM versus harmonic deformation energies; b target-attaining entries and explicit misses.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig3/FIGURE_3_SOURCE_DATA.csv`
- SHA-256: `b1a021aefa09c25bc859357ea7b9a778f5c0e87e793a6c82aa8b45936a5f4b56`
- Plotting entry point: `plot_extended_data_04.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 05

a five allocated-cost components; b four replica IP differences and the two frozen tolerance lines.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig4/FIGURE_5_SOURCE_DATA.csv`
- SHA-256: `a5cfaab2df19792440aea79ee0139d777cb8dfbb33d22ff60844d2b6bcb0cec5`
- Plotting entry point: `plot_extended_data_05.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 06

a even and odd-minus-target response; b eight-family harmonic-energy and absolute-even response, exploratory Spearman rank correlation recomputed; c archived tolerance-sensitivity points and step convention.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig5/FIGURE_4_SOURCE_DATA.csv`
- SHA-256: `a959ff1e207b3a0256acb93ccd4c2952af55937255ded0569d10fc28c1c4d01b`
- Plotting entry point: `plot_extended_data_06.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 07

a acrolein and b vinylacetylene: 16 signed-target states, archived chord terms and strain; iso-ratio lines use |second-order term| = |ρ| × strain.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig6/FIGURE_P4_1_SOURCE_DATA.csv`
- SHA-256: `ce37a53361cb4a3b0a076941e12bbb316d84ff9439c1a0dafc9f5f3bfdc67272`
- Plotting entry point: `plot_extended_data_07.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 08

Eight families, endpoint and scaled-midpoint even residuals, four-point fit, and both per-sign chord values; shared input data make these estimators dependent.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig7/FIGURE_P4_2_SOURCE_DATA.csv`
- SHA-256: `04dc37010b6aa017536ad988087d2730f17a305c2e1879e1d735733b296a0b8e`
- Plotting entry point: `plot_extended_data_08.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 09

a acrolein, b vinylacetylene: every archived normal-mode fraction multiplied by 100, frequencies rounded for tick labels.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig8/FIGURE_P4_3_SOURCE_DATA.csv`
- SHA-256: `4db8c82a1b92d5ec7cb70e9888e8c5fea206963ab2722ae71b6743a7b6fb6999`
- Plotting entry point: `plot_extended_data_09.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.

## Figure 10

a archived competitive strain and curvature ranges with acrolein QM reference; b all archived within-radical Spearman correlations.

- Source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/SOURCE_DATA/SuppFig9/FIGURE_P4_4_SOURCE_DATA.csv`
- SHA-256: `24bc1a8c4a8d2255387bdc03249aec8c31e9ebf5b045c51185189af4199bc93a`
- Plotting entry point: `plot_extended_data_10.py`, which calls `plot_extended.py`.
- Verification: plotted archive columns and relevant current legend inspected; no claim of independent full raw-output reconstruction.


## Consolidated refinements: additional source details

Figure 6c derives its two actual target-only success transitions from the Figure 3 paired absolute errors, rather than treating sampled 4.0–4.3 meV values as the exact transition. The archived bonded-only line is the frozen comparison. Figure 8 negative and positive chord assignments are matched by molecule, actuator and exact stored chord value to the following archived tables:

- `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/REPRODUCIBILITY_PACKAGE/archive_mirror/stage32_isr_comparative_benchmark/phase4_mechanism_generalization/ACROLEIN_RESPONSE_DATA.csv` — SHA-256 `775ad28686eeb607aa10875ae7daa9b6fa51dfbe2847d6d39f96287b38e173ee`.
- `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/publication_finalization/REPRODUCIBILITY_PACKAGE/archive_mirror/stage32_isr_comparative_benchmark/phase4_mechanism_generalization/VINYLACETYLENE_RESPONSE_DATA.csv` — SHA-256 `f2dec5ed5e73510b4be3772b85f7e2357f38341de535bfed885d01c1ce45f842`.

Figure 4 negative-target outer outlines and Figure 7 filled/open nested target markers are drawn at actual data coordinates. Insets reproduce existing observations; they are not new data. Figure 9 percentages are 100 times archived fractions; normal-mode frequencies are equally spaced categories. Figure 10 labels render the archived identifiers typographically; no structures were generated.
