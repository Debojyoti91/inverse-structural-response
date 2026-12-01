Numerical provenance report — Figure 6

Authoritative benchmark: ISR_KSI_Release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark. All final plotted benchmark values were independently reconstructed from packaged frozen JSON and raw orientation rows, then checked against the archived comparison CSV and validation JSON. No quantum chemistry was run.

Original collective endpoints: original target-verification table, validated against the release original_ksi_audit/EVIDENCE_INDEX_SHA256.csv. These data are referenced by the release rather than duplicated there. The plotting script does not use the recently generated Claude figure CSVs.

Frozen derivatives (full archived precision)

| model | k | k_se | k2 | k2_se | source |
| --- | --- | --- | --- | --- | --- |
| ISR-1 | 78.49920160767724 | 1.993867493479619 | 0 |  | archive/wu_boxer/FROZEN_PREDICTIONS.json |
| ISR-2 | 78.36314120894605 | 1.1026463961482766 | -210.74633084369825 | 24.11550847197504 | archive/wu_boxer/second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json |

Panel b/c: all eight original endpoints

| label | variant | target | DFT_field | harmonic_energy | DFT_energy | field_tolerance | energy_tolerance | field_pass | energy_pass | predicted_field | source |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tv_unrestricted_-5 | unrestricted | -5.0 | -4.817431111935868 | 0.5923278249735967 | 0.596242250453748 | 1.0 | 0.11846556499471934 | True | True | -4.999999999999999 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_unrestricted_+5 | unrestricted | 5.0 | 5.116069431621419 | 0.5925216973011631 | 0.6082382664351887 | 1.0 | 0.11850433946023263 | True | True | 4.999999999999999 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_unrestricted_-10 | unrestricted | -10.0 | -9.149660254785815 | 2.3695051722219533 | 2.450393179346369 | 1.0 | 0.47390103444439063 | True | True | -9.999999999999998 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_unrestricted_+10 | unrestricted | 10.0 | 10.334849375096574 | 2.369892916877086 | 2.5453636690003822 | 1.0 | 0.47397858337541726 | True | True | 9.999999999999998 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_probe_frozen_-5 | probe_frozen | -5.0 | -4.7840508168968015 | 1.1255891110198368 | 1.161052448303575 | 1.0 | 0.22511782220396737 | True | True | -5.0 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_probe_frozen_+5 | probe_frozen | 5.0 | 5.068729930907846 | 1.1238754541253635 | 1.1139005595794174 | 1.0 | 0.22477509082507272 | True | True | 5.0 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_bond_preserving_-5 | bond_preserving | -5.0 | -3.236613169124581 | 1.590398634050814 | 2.278310128661052 | 1.0 | 0.31807972681016283 | False | False | -5.000000000000001 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |
| tv_bond_preserving_+5 | bond_preserving | 5.0 | 6.3688271229790026 | 1.591458470534485 | 2.1696914040585598 | 1.0 | 0.318291694106897 | False | False | 5.000000000000001 | archive/ksi/tv_final_summary.csv; tv_targets_summary.csv |

Panel d: supported intervals

| series | start | end | dF | kind |
| --- | --- | --- | --- | --- |
| Wu & Boxer (2016) | 2.48 | 2.58 | 8.7 | published |
| Wu & Boxer (2016), interpolated | 2.551523666716348 | 2.651523666716348 | 6.768860998658603 | quadratic interpolation within published range |
| DFT (this work) | 2.551523666716348 | 2.651523666716348 | 6.738055800173216 | 30 matched orientations |

Panel e: endpoint predictions, references and errors

| model | s | prediction | DFT | DFT_se | published | signed_error | error_se |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ISR-1 | 0.1 | 7.849920160767724 | 6.738055800173216 | 0.04270988221158566 | 8.7 | 1.1118643605945078 | 0.20390980813603476 |
| ISR-1 | 0.2 | 15.699840321535447 | 11.842756013993261 | 0.047157317900283845 | 14.7 | 3.857084307542186 | 0.4015521334692874 |
| ISR-2 | 0.1 | 6.782582466676114 | 6.738055800173216 | 0.04270988221158566 | 8.7 | 0.04452666650289849 | 0.13693184638363326 |
| ISR-2 | 0.2 | 11.457701624915245 | 11.842756013993261 | 0.047157317900283845 | 14.7 | -0.38505438907801626 | 0.47598201549431146 |

Panel f: absolute relative error and plotted whisker limits

| model | s | absolute_relative_error_pct | lower_2SE_transformed_pct | upper_2SE_transformed_pct | signed_error | error_se | denominator_DFT |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ISR-1 | 0.1 | 16.50126377056606 | 10.44878174360532 | 22.553745797526798 | 1.1118643605945078 | 0.20390980813603476 | 6.738055800173216 |
| ISR-1 | 0.2 | 32.56914440342012 | 25.787747691458513 | 39.35054111538173 | 3.857084307542186 | 0.4015521334692874 | 11.842756013993261 |
| ISR-2 | 0.1 | 0.6608236533415743 | 0.0 | 4.725255603581973 | 0.04452666650289849 | 0.13693184638363326 | 6.738055800173216 |
| ISR-2 | 0.2 | 3.2513917252288276 | 0.0 | 11.28975737139931 | -0.38505438907801626 | 0.47598201549431146 | 11.842756013993261 |

MAE reconciliation

ISR-1: 2.484474334068347 MV/cm. ISR-2: 0.214790527790457 MV/cm. Final rounding to two decimals: 2.48 → 0.21. The release machine-readable aggregate agrees. Release prose and locked draft report 0.22, a discrepancy consistent with rounding intermediate errors to 0.045 and −0.385 before taking their absolute mean (0.215). We cannot prove the historical rounding path. No source archive was edited.

Uncertainty verification

Endpoint mean/SE: 30 matched density-40 orientation differences. ISR-2 error SE: paired derivative-prediction minus endpoint differences; ISR-1 error SE: quadrature of original five-orientation slope SE × translation and the new endpoint SE. All reproduce LINEAR_VS_SECOND_ORDER_COMPARISON.csv to <1e−10 MV/cm. Bars in e use ±2 endpoint SE; f transforms the archived signed-error ±2 SE interval into absolute magnitude with DFT denominator fixed. See SI for explicit formulas and limitations. These are numerical sampling ranges, not systematic uncertainties or ratio confidence intervals.

Source-to-panel mapping

- a/b: assets/*_white.png, camera and label metadata, original PyMOL sessions and verified structures. No generated molecular illustrations.
- c: source_data/archive/ksi/tv_final_summary.csv and tv_targets_summary.csv; eight exact coordinate pairs per plot, including overlapping points. Acceptance bands retain original tolerances.
- d: PUBLISHED_TABLE_S5.csv; FINAL_VALIDATION.json reference distance; exact in-range published quadratic interpolation; second_order/raw/study_sp0_000.json and endpoint_sp0_100.json paired DFT. No extrapolation.
- e: FROZEN_PREDICTIONS.json and second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json; raw stencil and endpoint JSON; published Table S5 shifts. Analytic curves sampled only at 0 ≤ s ≤ 0.20 Å, no endpoint fit.
- f: paired error arrays checked against second_order/LINEAR_VS_SECOND_ORDER_COMPARISON.csv; validation JSON aggregates checked from unrounded errors.

Scientific qualifications

First order: FAIL. Second order literal numerical gate: NOT BENCHMARKABLE. Amendment-3 equivalence gate: PASS WITH QUALIFICATIONS. Reference and published-shift gates fail. Amendment 3 is post hoc but endpoint-blind. This is an external computational comparison and is distinct from the original collective model. Original Hessian soft-direction and sum-rule failures remain; endpoint closures do not certify constrained minima. See FIGURE6_CAPTION.md and SUPPLEMENTARY_INFORMATION_FIGURE6.md.

Integrity and portability

source_data/INPUT_MANIFEST_SHA256.csv records original absolute paths, packaged relative paths and SHA-256 for all copied inputs. Extraction verifies every packaged hash and the release-indexed original endpoint hash before deriving plotted data. Final plotting is entirely relative to this package. collect_sources.py is the one-time collection step requiring original paths. Original rendering scripts are archived as provenance, not invoked by the plotting workflow.
