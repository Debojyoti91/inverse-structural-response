"""Write caption, SI and numerical provenance from verified, unrounded source data."""
from pathlib import Path
import json,csv,hashlib,platform
import numpy as np
ROOT=Path(__file__).resolve().parents[1];SD=ROOT/'source_data';B=SD/'archive/wu_boxer';SO=B/'second_order'
S=json.loads((SD/'verified_summary.json').read_text())
def rd(n):return list(csv.DictReader((SD/n).open()))
E=rd('panel_e_endpoints.csv');F=rd('panel_f_absolute_errors.csv');C=rd('panel_c_all_eight_endpoints.csv');D=rd('frozen_derivatives.csv')
(ROOT/'FIGURE6_CAPTION.md').write_text('''Figure 6 | Collective inverse structural response in KSI and an external computational benchmark of nonlinear electronic response.

(a) Original molecular rendering of the KSI dimer (PDB 5KP4) and an enlargement of the chain-B active site. The bound 19-nortestosterone is gold; the hydrogen-bond network includes Tyr16, Tyr32, Tyr57 and Asp103. (b) Probe-fixed collective responses for −5 and +5 MV/cm targets, shown at identical orientation and scale. Sticks show the reference cluster; arrows show the predicted displacements, magnified 15-fold, for Tyr16, Asp103 and Tyr57 heavy atoms and donor hydrogens with |Δr| ≥ 0.04 Å. The probe is fixed. Independent DFT evaluations give ΔF = −4.7841 and +5.0687 MV/cm and deformation energies 1.1611 and 1.1139 kcal/mol, respectively; harmonic predictions are 1.1256 and 1.1239 kcal/mol. Numerical values refer to the cluster model, rather than the intact protein rendering in a.

(c) Independent DFT evaluation of all eight original ISR endpoints: unrestricted ±5 and ±10 MV/cm, probe-fixed ±5 MV/cm and bond-preserving ±5 MV/cm. Upward/downward triangles denote positive/negative targets; purple, teal and open muted-rose markers identify the three constraint classes. Dashed lines show identity; shaded acceptance bands are max(1 MV/cm, 10% of |target|) for the field and ±20% of the predicted harmonic energy. All eight endpoints are plotted at their actual coordinates; some energy markers overlap. Six satisfy both field and energy criteria; the two bond-preserving endpoints fail both. These single-point results support endpoint closure, not a certified constrained minimum. The analytical Hessian passes the archived ISR-direction check but fails the softest-direction Hessian-vector tests and formal rigid-body sum rules; complete Hessian certification is not established. The geometries are unoptimized ISR predictions.

(d) Absolute Tyr16–probe O···O intervals distinguish the published 2.480–2.580 Å interval (8.70 MV/cm) from a distance-matched interval, 2.551524–2.651524 Å. An exact quadratic interpolation through the three published Table S5 totals gives 6.768861 MV/cm over the latter interval; independently evaluated DFT gives 6.738056 MV/cm. Open endpoints and a dashed segment identify interpolation, which remains within the published 2.48–2.68 Å range. No extrapolated comparison is shown.

(e) Frozen predictions for rigid Tyr16 translation: ISR-1, dashed blue, ΔF = k₁s; ISR-2, solid teal, ΔF = ks + ½k₂s². The archived derivatives are k₁ = 78.499202, k = 78.363141 MV/cm/Å and k₂ = −210.746331 MV/cm/Å². Neither curve is fitted to endpoint results. The lightly shaded 0–0.05 Å interval marks the displayed positive part of the derivative-sampling region (the second-order stencil also includes −0.03 and −0.05 Å). Open diamonds are published computational shifts from Wu and Boxer (2016), relative to their own 2.48 Å reference; filled circles are independent DFT endpoints relative to the reconstructed 2.551524 Å reference, with ±2 SE across 30 matched MK-grid orientations. The reconstructed reference field is approximately −64.7 MV/cm versus the published −74.5 MV/cm. These are distinct references and computational protocols; the published markers are not experimental data.

(f) Absolute relative prediction errors, 100|ΔFprediction − ΔFDFT|/|ΔFDFT|, at 0.10 and 0.20 Å: ISR-1, 16.50% and 32.57%; ISR-2, 0.66% and 3.25%. Whiskers transform the archived signed-error ±2 SE ranges into absolute magnitudes, with zero as the lower bound when a range crosses zero and the DFT mean held fixed as denominator. They summarize numerical sampling uncertainty, not systematic protocol error or confidence intervals for the ratio. The unrounded endpoint-mean MAE decreases from 2.484474 to 0.214791 MV/cm (2.48 to 0.21 at two decimal places); 0.22 can result from rounding intermediate errors before averaging.

Benchmark qualifications: the first-order verdict is FAIL. The second-order verdict is NOT BENCHMARKABLE under the literal prespecified numerical gate, and PASS WITH QUALIFICATIONS under amendment 3's equivalence gate, written after prediction freezing but before endpoint evaluation. The reference-reconstruction and published-shift agreement gates are not met. This benchmark tests electronic response along a prescribed coordinate; it establishes neither direct experimental validation nor minimum-energy optimality and does not certify the Hessian used for the separate collective-response calculations. Wu, Y. & Boxer, S. G., J. Am. Chem. Soc. 138, 11890–11895 (2016), doi:10.1021/jacs.6b06843, SI Table S5. Further protocol qualifications and provenance are provided in the accompanying SI and numerical report.
''')
(ROOT/'SUPPLEMENTARY_INFORMATION_FIGURE6.md').write_text('''Supplementary Information accompanying reconstructed Figure 6

Scope and distinct observables

Panels a–c concern the original 62-atom KSI collective inverse model and its original bond-averaged ESP-field observable. Panels d–f concern the independently reconstructed Wu–Boxer Table S5 benchmark: MK charges on O/H atoms of Tyr16 and Asp103, Coulomb fields averaged at the probe C and O nuclei and projected onto C→O. The two models have different references and observables. Their numerical results must not be pooled as one validation dataset. No additional quantum-chemical calculations were performed for this figure.

Original collective-response evidence

The release's original KSI audit points to the original target-verification table. The packaged table matches the SHA-256 recorded in the authoritative release audit. All eight endpoints remain in the parity plots: unrestricted ±5/±10, probe-fixed ±5 and bond-preserving ±5 MV/cm. The field band is max(1 MV/cm, 10% of |target|), the energy band ±20% of the harmonic prediction. Six of eight meet both criteria. Sign is encoded by upward/downward triangles; open rose markers identify the two failed bond-preserving endpoints. The energy coordinates of opposite-sign endpoints can overlap; no numerical offsets have been applied.

These are unoptimized predicted geometries evaluated by single-point DFT. They are not certified constrained minima. The ISR-direction Hessian-vector error was 0.134% (directional curvature error 0.385%); the three softest eigen-direction Hessian-vector errors were 58.1%, 18.2% and 18.0%. Rigid-body sum-rule gates failed. An independent full field-gradient finite-difference check was not completed. The occupied-overlap diagnostic failed for all eight endpoints; the audit attributes this to orbital transport using a null-model comparison, while retaining the failed gate. Full orbital stability was established for three unrestricted endpoints (−10, −5, +5 MV/cm); the other five were not evaluated. Endpoint agreement therefore must not be described as complete Hessian or electronic-state certification. The paused minimum-energy extension in the release is incomplete and is not used.

Molecular assets and displacement representation

The original PyMOL protein and active-site renders, sessions, camera metadata, atom map, full-precision reference and ±5 Å-coordinate files are packaged. Panel b shows reference sticks and true predicted displacement directions (15-fold magnification), not separately optimized structures. Arrow selection uses heavy atoms and donor H of Tyr16, Asp103 and Tyr57 with |Δr| ≥ 0.04 Å. Both signs use the same projection and scale. The probe displacement is zero. The original full protein is crystallographic context; the smaller probe in panel b is the cluster's enone representation.

Wu–Boxer model and reconstructed reference

The published wild-type Table S5 totals are −74.5, −65.8 and −59.8 MV/cm at O···O = 2.48, 2.58 and 2.68 Å. Published Cartesian coordinates are unavailable. The archived reconstruction aligns individually optimized phenol, protonated acetic-acid and enone fragments to 5KP4 chain B and optimizes hydrogens with heavy atoms fixed. The lower-energy hydrogen network was selected by energy alone, rather than adjusting toward the published field. The reconstructed reference is 2.551523666716348 Å with a field near −64.7 MV/cm. The published 2.48 Å distance could not be traced to either examined structure (5KP4 chain B, 2.570 Å; 1OH0 chain A, 2.536 Å).

The benchmark uses B3LYP/6-31G(d,p), Gaussian-compatible VWN3 and Cartesian d functions, without density fitting. The original collective model uses density-fitted PySCF B3LYP/VWN5. The MK implementation, hydrogen network and field evaluation convention can contribute to reference differences. Grid-orientation SEs describe numerical variation within one implementation, not uncertainty in the published values or systematic inter-protocol disagreement. The first-order prespecified density criterion was not met; the archived fallback to 40 points/Å² was applied.

Distance-matched interpolation

Let u = d − 2.48 Å. The exact quadratic interpolant through the three published total fields is Fpublished(u) = −74.5 + 100.5u − 135u² MV/cm. This is used only for the panel-d diagnostic and never to determine an ISR derivative. Evaluating the difference over d = 2.551523666716348 to 2.651523666716348 Å yields 6.768860998658603 MV/cm; the paired DFT shift is 6.738055800173216 MV/cm. Both distances lie inside the published 2.48–2.68 Å range. The longer distance-matched 0.20 Å interval would end outside that range and is excluded. Panel-e published 0.10/0.20 Å markers use their published reference, not that interpolation.

Frozen derivatives and endpoint independence

First-order k₁ = 78.49920160767724 MV/cm/Å was frozen from central differences at h = 0.010 Å over five grid orientations, with SE 1.993867 approximately (the exact SE is retained in source_data/frozen_derivatives.csv). Second-order k = 78.36314120894605 and k₂ = −210.74633084369825 use 30 matched orientations, Richardson extrapolation of first differences at h = 0.03/0.05 Å, and the h = 0.05 Å second difference. Their SEs are approximately 1.10 and 24.1 in the corresponding units. The stencil contains s = −0.05, −0.03, 0, +0.03 and +0.05 Å. Frozen coefficients, their raw reconstruction and frozen forward predictions agree numerically. Endpoint evaluations at +0.10 and +0.20 Å postdate freezing. Plotting the analytic Taylor expressions uses no endpoint fit. No prediction uncertainty ribbon is added; panel e shows only the independently evaluated DFT endpoint ±2 SE bars.

Uncertainty convention and absolute errors

The DFT endpoint uncertainty is the sample standard deviation of 30 paired orientation differences F(s) − F(0), divided by √30. For ISR-2, the error SE is calculated from each orientation's predicted change minus its DFT endpoint change, retaining covariance between derivatives and endpoint fields. ISR-1 follows the release convention: combine endpoint SE and five-orientation derivative SE × s in quadrature. The first-order prediction-SE column of the comparison table is zero because its frozen prediction is repeated identically across the new 30 orientations; this does not imply an exact first-order derivative. Its error SE includes the original derivative uncertainty.

Panel f consistently plots 100|e|/|D|, where e is prediction minus DFT and D is the DFT endpoint mean. Starting from the archived signed error e ± 2SE, the displayed lower magnitude is max(0, |e| − 2SE), and the upper magnitude |e| + 2SE, divided by |D|. This is a descriptive transformed signed-error range; it is not a ratio confidence interval and does not add denominator uncertainty independently. Uncertainties do not account for functional, basis, structural reconstruction or MK implementation systematics.

Verdicts and amendments

First-order benchmark: FAIL. The first-order shift exceeds same-protocol DFT at both endpoints beyond the archived tolerance. The second-order model agrees with its own DFT within the original max(10%, 1 MV/cm) rule but misses the published shifts by about 22%; the reference-reconstruction gate also fails.

Second-order literal prespecified numerical gate: NOT BENCHMARKABLE. A significance-based grid test rejects a minute level-5 versus level-4 curvature difference (approximately −0.008 ± 0.0024 MV/cm/Å², about 0.004%). Second-order amendment-3 equivalence gate: PASS WITH QUALIFICATIONS. Amendment 3 was written after freezing and before endpoint evaluation; its post hoc status is retained. Earlier amendments addressed per-evaluation checkpointing and orientation counts, and an orbital-gradient SCF-tightness check after a tighter energy criterion stalled. The complete original protocols, three amendments and validation reports are packaged under source_data/archive/wu_boxer/. Failure records remain part of the release. No direct experimental validation, global expansion validity, constrained-minimum proof or full Hessian certification follows.

MAE reconciliation

Using unrounded endpoint-mean errors, ISR-2 MAE = (|0.04452666650289879| + |−0.3850543890780172|)/2 = 0.214790527790458 MV/cm. Round once at the end: 0.21 to two decimal places. Rounding the two errors to three decimals first gives (0.045 + 0.385)/2 = 0.215, conventionally 0.22; rounding them to two decimals gives (0.04 + 0.39)/2 = 0.215 as well. This explains how 0.22 can arise but does not establish the historical rounding path. The authoritative machine-readable aggregate is 0.21479052779045799; release prose and the graphical draft report 0.22. The caption corrects the display and leaves the archive unchanged.

Reference: Wu, Y. & Boxer, S. G. A critical test of the electrostatic contribution to catalysis with noncanonical amino acids in ketosteroid isomerase. J. Am. Chem. Soc. 138, 11890–11895 (2016). doi:10.1021/jacs.6b06843. Source SI Table S5 is transcribed and hashed in the release; the publisher PDF is not redistributed.
''')
# Generate complete numerical tables with unrounded input precision.
parts=['Numerical provenance report — Figure 6\n','Authoritative benchmark: ISR_KSI_Release/validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark. All final plotted benchmark values were independently reconstructed from packaged frozen JSON and raw orientation rows, then checked against the archived comparison CSV and validation JSON. No quantum chemistry was run.\n', 'Original collective endpoints: original target-verification table, validated against the release original_ksi_audit/EVIDENCE_INDEX_SHA256.csv. These data are referenced by the release rather than duplicated there. The plotting script does not use the recently generated Claude figure CSVs.\n']
def table(title,rows):
    keys=list(rows[0]);parts.extend([title+'\n','| '+' | '.join(keys)+' |','| '+' | '.join('---' for k in keys)+' |'])
    for r in rows: parts.append('| '+' | '.join(str(r[k]) for k in keys)+' |')
    parts.append('')
table('Frozen derivatives (full archived precision)',D)
table('Panel b/c: all eight original endpoints',C)
table('Panel d: supported intervals',rd('panel_d_distance_intervals.csv'))
table('Panel e: endpoint predictions, references and errors',E)
table('Panel f: absolute relative error and plotted whisker limits',F)
parts.append('MAE reconciliation\n')
parts.append(f"ISR-1: {S['metrics']['ISR-1']['MAE']:.15f} MV/cm. ISR-2: {S['metrics']['ISR-2']['MAE']:.15f} MV/cm. Final rounding to two decimals: 2.48 → 0.21. The release machine-readable aggregate agrees. Release prose and locked draft report 0.22, a discrepancy consistent with rounding intermediate errors to 0.045 and −0.385 before taking their absolute mean (0.215). We cannot prove the historical rounding path. No source archive was edited.\n")
parts.append('Uncertainty verification\n\nEndpoint mean/SE: 30 matched density-40 orientation differences. ISR-2 error SE: paired derivative-prediction minus endpoint differences; ISR-1 error SE: quadrature of original five-orientation slope SE × translation and the new endpoint SE. All reproduce LINEAR_VS_SECOND_ORDER_COMPARISON.csv to <1e−10 MV/cm. Bars in e use ±2 endpoint SE; f transforms the archived signed-error ±2 SE interval into absolute magnitude with DFT denominator fixed. See SI for explicit formulas and limitations. These are numerical sampling ranges, not systematic uncertainties or ratio confidence intervals.\n')
parts.append('Source-to-panel mapping\n\n- a/b: assets/*_white.png, camera and label metadata, original PyMOL sessions and verified structures. No generated molecular illustrations.\n- c: source_data/archive/ksi/tv_final_summary.csv and tv_targets_summary.csv; eight exact coordinate pairs per plot, including overlapping points. Acceptance bands retain original tolerances.\n- d: PUBLISHED_TABLE_S5.csv; FINAL_VALIDATION.json reference distance; exact in-range published quadratic interpolation; second_order/raw/study_sp0_000.json and endpoint_sp0_100.json paired DFT. No extrapolation.\n- e: FROZEN_PREDICTIONS.json and second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json; raw stencil and endpoint JSON; published Table S5 shifts. Analytic curves sampled only at 0 ≤ s ≤ 0.20 Å, no endpoint fit.\n- f: paired error arrays checked against second_order/LINEAR_VS_SECOND_ORDER_COMPARISON.csv; validation JSON aggregates checked from unrounded errors.\n')
parts.append('Scientific qualifications\n\nFirst order: FAIL. Second order literal numerical gate: NOT BENCHMARKABLE. Amendment-3 equivalence gate: PASS WITH QUALIFICATIONS. Reference and published-shift gates fail. Amendment 3 is post hoc but endpoint-blind. This is an external computational comparison and is distinct from the original collective model. Original Hessian soft-direction and sum-rule failures remain; endpoint closures do not certify constrained minima. See FIGURE6_CAPTION.md and SUPPLEMENTARY_INFORMATION_FIGURE6.md.\n')
parts.append('Integrity and portability\n\nsource_data/INPUT_MANIFEST_SHA256.csv records original absolute paths, packaged relative paths and SHA-256 for all copied inputs. Extraction verifies every packaged hash and the release-indexed original endpoint hash before deriving plotted data. Final plotting is entirely relative to this package. collect_sources.py is the one-time collection step requiring original paths. Original rendering scripts are archived as provenance, not invoked by the plotting workflow.\n')
(ROOT/'NUMERICAL_PROVENANCE_REPORT.md').write_text('\n'.join(parts))
(ROOT/'README.md').write_text('''Figure 6 final Codex reconstruction

Deliverables: Figure6_ISR_Final.pdf, .svg, .png and .tiff; 183 × 145 mm. PNG and lossless LZW TIFF are 600 dpi (4322 × 3425 pixels, subject to integer-pixel rounding). PDF/SVG preserve vector plots and editable Arial text; original molecular renders are embedded rasters. Existing figures and the scientific release have not been overwritten.

Read FIGURE6_CAPTION.md, SUPPLEMENTARY_INFORMATION_FIGURE6.md and NUMERICAL_PROVENANCE_REPORT.md for the final scientific language and numerical audit. The corrected second-order MAE is 0.2147905278 MV/cm, rounding to 0.21.

Rebuild (Python 3.11 with NumPy, Matplotlib, Pillow; Arial installed):

    python scripts/extract_data.py
    python scripts/plot_figure6.py
    python scripts/write_documentation.py

The first step verifies input hashes and reconstructs frozen derivatives and paired endpoint uncertainties. These scripts perform no quantum-chemical calculations. No external paths are needed for rebuilding. scripts/collect_sources.py documents the one-time collection from the original workspace and release; do not run it when only rebuilding the packaged figure.

Source data: derived plot-ready CSVs in source_data/, immutable JSON/CSV/protocols in source_data/archive/, and an original-path/hash manifest. Molecular inputs, original camera metadata, PDB/NumPy coordinates, PyMOL sessions and rendering scripts are in assets/. The original graphical reference is preserved there for comparison.

Quality assurance: checks/ contains a publication-width preview, independent PDF render and validation report. The intended left/right allocation is approximately 40/60; the original asymmetric architecture and all six plot types are retained. Column headings and interpretive text were removed to recover plotting space. Molecular figures use the original high-quality assets, not AI illustrations. The figure uses regular Arial with bold lowercase panel letters only. The original active-site callout frame is retained solely to link the enlargement.
''')
print('Caption, SI, provenance and README written')
