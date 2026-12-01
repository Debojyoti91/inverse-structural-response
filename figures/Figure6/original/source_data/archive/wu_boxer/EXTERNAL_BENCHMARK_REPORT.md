# KSI–ISR external benchmark: Wu–Boxer Table S5 (WT)

**Verdict: FAIL**, under the rule fixed in `PRESPECIFIED_PROTOCOL.json` before any field was computed.

- **The local derivative k passes.** It is converged, and it agrees with the initial slope of our own endpoint DFT curve and with the published curve at a matched distance.
- **The linear prediction fails.** ΔF_ISR = k·s overshoots our own DFT endpoints by 16% at 0.10 Å and 33% at 0.20 Å. Both are far outside the numerical uncertainty. The field response is strongly nonlinear over these translations, in our model and in the published data alike.
- **The second-order correction could not be established.** The finite-difference curvature is unresolved because of MK grid noise.
- **The apparent agreement is fortuitous.** The linear predictions match the published shifts to within 10%, but only because two errors cancel (a weaker slope at our longer reference distance, and a linear overshoot). This must not be reported as agreement.

Classification: external published computational benchmark of an electronic–structural response. It is **not** experimental validation.

## What was done

All calculations ran locally in PySCF, with no remote compute, QM/MM, MD or empirical fitting. Existing ISR/KSI results and earlier benchmark directories were not modified.

1. **Sources.** The article, both SI versions and PDB 5KP4/1OH0 were retrieved and saved under `sources/`. Table S5 was verified (`PUBLISHED_TABLE_S5.csv`).
2. **Reference.** The WT reference was reconstructed from 5KP4 chain B following the published protocol; details are in `REFERENCE_RECONSTRUCTION_REPORT.md`. Tyr16 O···O(probe) is 2.552 Å against the published 2.48 Å, and that published distance could not be traced to 5KP4 or 1OH0.
3. **Observable.** The published observable was implemented: MK ESP charges on the hydroxyl O and H of Tyr16 and Asp103, Coulomb field, projected on the probe C→O. Every geometry got its own SCF and its own MK fit.
4. **Derivative.** k came from central differences at ±0.005 and ±0.010 Å of a rigid Tyr16 translation along O_L→O16, with the same 5 grid orientations at every geometry. The existing ISR derivative code was not used: it differentiates an energy/potential observable, while this observable passes through a discrete-grid least-squares fit.
5. **Frozen predictions.** Predictions were written and hashed at 2026-11-29T07:51Z (`FROZEN_PREDICTIONS.json`, SHA-256 `ba0bac2d…`). The endpoint script refuses to run without that file, and the endpoints were computed afterwards.
6. **Endpoints.** Single-point and MK calculations were run at s = +0.10 and +0.20 Å, with no re-optimization.

## Directional derivative (`DIRECTIONAL_DERIVATIVE_CONVERGENCE.csv`)

| Component | k, h = 0.010 Å | k, h = 0.005 Å | Converged | F″ (h = 0.010) |
|---|---:|---:|:-:|---:|
| Total | **78.5 ± 2.0** | 82.1 ± 2.7 | yes (Δ 3.6 ≤ 10.0) | +72 ± 618 |
| Tyr16 | 87.3 ± 1.1 | 89.3 ± 1.6 | yes | +18 ± 425 |
| Asp103 | −8.8 ± 1.1 | −7.3 ± 1.3 | yes | +54 ± 223 |

k is in MV/cm per Å and F″ in MV/cm per Å². ± values are standard errors over the 5 grid orientations.

**Independent check of k.** A quadratic through our own DFT points at s = 0, 0.10 and 0.20 Å has an initial slope of 76.2 MV/cm/Å, within about 1σ of k. The same check passes for every field-position convention: midpoint 87.2 vs 84.9, O 121.4 vs 117.4, C 35.6 vs 35.1. At a matched distance, the published curve's slope at 2.552 Å (quadratic through Table S5) is 81.2 MV/cm/Å, 3% from our k.

**F″ is not resolved.** Its sign is even wrong: the endpoint-implied curvature is −170 MV/cm/Å² in our model and −270 in the published data. MK grid noise of about 0.1 MV/cm in seed-matched differences overwhelms curvature at h ≤ 0.01 Å. The second-order predictions below are therefore reported but are not statistically established.

## Forward prediction (`FORWARD_ISR_COMPARISON.csv`, `ENDPOINT_DFT_VALIDATION.csv`)

ΔF in MV/cm.

| s (Å) | Component | Published | ISR linear | ISR 2nd order* | DFT endpoint (this work) | Linear − DFT | Linear − published |
|---|---|---:|---:|---:|---:|---:|---:|
| 0.10 | Total | +8.7 | +7.85 ± 0.20 | +8.21 | +6.77 ± 0.12 | **+1.08 (+15.9%)** | −0.85 (−9.8%) |
| 0.10 | Tyr16 | +9.3 | +8.73 | +8.82 | +7.57 | +1.16 (+15.3%) | −0.57 (−6.1%) |
| 0.10 | Asp103 | −0.6 | −0.88 | −0.61 | −0.80 | −0.08 | −0.28 |
| 0.20 | Total | +14.7 | +15.70 ± 0.40 | +17.14 | +11.85 ± 0.04 | **+3.85 (+32.5%)** | +1.00 (+6.8%) |
| 0.20 | Tyr16 | +16.0 | +17.46 | +17.81 | +13.39 | +4.06 (+30.3%) | +1.46 (+9.1%) |
| 0.20 | Asp103 | −1.3 | −1.76 | −0.68 | −1.55 | −0.21 | −0.46 |

\* Uses the unresolved F″; not supported.

The linear-versus-DFT discrepancies are 4.6σ (0.10 Å) and 9.6σ (0.20 Å) against the combined numerical uncertainty, so they are physical, not numerical. A quadratic estimate puts the linear error at 10% for s ≈ 0.05–0.08 Å (0.05–0.06 Å with the computed k, 0.08 Å with the endpoint-implied slope). Our model reproduces the qualitative decomposition: Tyr16 dominates, and Asp103 shifts weakly the opposite way, with magnitudes close to the published −0.6 and −1.3 MV/cm.

Checks based only on published values (diagnostics, never used for k):
- The published Table S5 data show the same linear failure. Its own initial slope (100.5 MV/cm/Å) predicts +10.1 and +20.1 MV/cm, overshooting the published +8.7 and +14.7 by 15% and 37%. These are almost exactly our 16% and 33%.
- The nonlinearity is a property of this observable at 0.1–0.2 Å, not of our reconstruction.

## Coordinate-constrained inverse (`INVERSE_ISR_COMPARISON.csv`)

| Target ΔF (MV/cm) | Published s (Å) | s_ISR = ΔF/k (Å) | Error | s required by our own DFT (Å) |
|---|---:|---:|---:|---:|
| 8.7 | 0.10 | 0.111 | +0.011 (+10.8%) | 0.134 |
| 14.7 | 0.20 | 0.187 | −0.013 (−6.4%) | ≈0.281 (extrapolated past 0.20 Å) |

This one-dimensional inverse is the algebraic reciprocal of the forward prediction. It is not a second, independent validation. Its closeness to the published translations comes from the same error cancellation. Inside our own model, reaching +8.7 MV/cm needs 0.134 Å, not 0.111 Å. The reference is crystallographically constrained and not stationary along this coordinate, so no minimum-energy optimality is claimed.

## Why this fails, and what it does and does not say about ISR

- **Tested and supported:** the reference derivative ISR relies on. k = dF/ds is numerically converged and independently confirmed by endpoint DFT and by the published curve at a matched distance.
- **Tested and not supported:** using that derivative linearly for translations of 0.10–0.20 Å, i.e. 4–8% of the O···O distance. The Coulomb-plus-charge-polarization response is concave. The linear term alone overestimates the field shift by 16–33% in our model, and by 15–37% within the published data themselves.
- **Not tested:** the multidimensional or minimum-energy ISR inverse. The 1-D inverse is reciprocal to the forward test, and the reference is not stationary.
- **Reference uncertainty, separate from the ISR error:**
  - The 2.48 vs 2.552 Å offset accounts for most of the 9.8 MV/cm reference-field gap.
  - About 3.3 MV/cm remains at a matched distance.
  - MK grid conditioning adds roughly ±2 MV/cm at Gaussian-like densities.

These numbers support at most a restricted claim: ISR's local derivative is accurate for this observable, while the linear approximation is valid only for displacements below about 0.05–0.08 Å. The manuscript paragraph, figure panel and SI section were to be prepared only on success. They were not drafted as validation material. If you want to report this as a documented limitation, the figure and tables here are ready for it.

## Files

- **Reports:** `REFERENCE_RECONSTRUCTION_REPORT.md`, this report.
- **Data and validation:** `PUBLISHED_TABLE_S5.csv`, `REFERENCE_FIELD_VALIDATION.csv`, `DIRECTIONAL_DERIVATIVE_CONVERGENCE.csv`, `FORWARD_ISR_COMPARISON.csv`, `INVERSE_ISR_COMPARISON.csv`, `ENDPOINT_DFT_VALIDATION.csv`, `FINAL_VALIDATION.json`.
- **Protocol and predictions:** `PRESPECIFIED_PROTOCOL.json`, which includes the primary-density selection added after the grid study by a fixed rule; `FROZEN_PREDICTIONS.json` and its `.sha256`.
- **Figure:** `WU_BOXER_TABLE_S5_COMPARISON.{pdf,svg,png}`.
  - (a) Field against absolute O···O distance, showing both reference distances.
  - (b) ΔF from published, ISR linear, ISR second-order (hatched, unresolved) and DFT endpoint.
  - (c) The 1-D inverse against the displacement our own DFT requires.
- **Code:** `scripts/`, in run order: `01_fragments`, `02_build`, `03_hopt`, `03b_select_reference`, `04_evaluate` (grid / fd / endpoint), `05_select_grid`, `06_freeze_predictions`, `07_report`. Shared conventions are in `wb.py`. Use `/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python`.
- **Structures and charges:**
  - `geometries/` holds all structures, including fragments, aligned starts, H-optimized A/B, the reference, FD and endpoint geometries.
  - `esp_charges/` holds the MK charges for every geometry, density and orientation.
  - `raw/` holds the SCF logs, geomeTRIC trajectories and per-geometry JSON records.
- **Provenance notes:**
  - The first H-optimization pass crashed after convergence on a PySCF keyword; both runs were finalized from their converged trajectory frames with a fresh SCF and gradient check (`raw/03_hopt_*_finalize.out`).
  - The superseded acetic-acid saddle is kept in `raw/superseded_acetic_saddle/`.
