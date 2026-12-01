Supplementary Information accompanying reconstructed Figure 6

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
