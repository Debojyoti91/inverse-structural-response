# S20 External computational benchmark: Wu–Boxer field sensitivity (Table S5, wild type)

This section supports the Wu–Boxer paragraph of main-text Section 2.6.

**What it tests:** whether the local electronic-response expansion used by ISR, at first and second order, reproduces an independently defined, published field observable under a prescribed structural perturbation.

**What it does not test:**
- the minimum-energy structural inverse;
- the KSI calculations of Section S19, which use a different field definition;
- experimental vibrational Stark fields.

All files are in the release under `validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark/`, with the first-order study at its top level and the second-order study in `second_order/`.

## S20.1 Published benchmark

Wu and Boxer modelled the WT active site with four fragments:
- Tyr16, Tyr32 and Tyr57 as phenol;
- Asp103 as protonated acetic acid;
- 19-nortestosterone as 2-cyclohexen-1-one ("Pmini"; ref. 80).

Their protocol:
1. Each fragment was optimized alone at "B3LYP/6-311G++(d,p)".
2. Fragments were aligned to the crystal residues; aligned heavy atoms were fixed and hydrogens optimized in the complex at B3LYP/6-31G(d,p) (Gaussian09).
3. The field at the C=O was computed by Coulomb's law from MK charges (ref. 81) on the O and H atoms of residues 16 and 103.
4. For the sensitivity test, "Y32, Y57, D103 and the ligand were fixed in space, while residue 16 was translated along the O_ligand – O16 vector" (SI p. S7).

Table S5, verified against both SI versions (s001 and s002; numbers identical):

| O16–O_L (Å) | Tyr16 | Asp103 | Total | Shift (total) |
|---|---:|---:|---:|---:|
| 2.48 | −50.8 | −23.7 | −74.5 | — |
| 2.58 | −41.5 | −24.3 | −65.8 | +8.7 |
| 2.68 | −34.8 | −25.0 | −59.8 | +14.7 |

Fields in MV/cm; each row sums to its total. Main-text Table 2 lists the same reference (2.48 Å; −74.5 = −50.8 − 23.7).

## S20.2 Reconstructed reference and its differences

**Construction:**
- Fragments were optimized at B3LYP/6-311++G(d,p), reading the SI notation "6-311G++(d,p)" as the standard basis. All three are true minima; acetic acid first converged to a methyl-rotor saddle and was restarted.
- They were Kabsch-aligned to 5KP4 chain B (heavy-atom RMSD 0.014–0.058 Å). Hydrogens were optimized with all 32 heavy atoms fixed, using B3LYP/6-31G(d,p) with Gaussian09 conventions: VWN3, Cartesian d, no density fitting.
- Two hydroxyl-network starting orientations were optimized. The lower-energy one (Tyr32→Tyr57→Tyr16→probe, with Asp103→probe) was 14.2 kcal/mol below the alternative and was selected by energy alone.

**Result:**
- Composition C₂₆H₃₀O₆, neutral singlet.
- H-bond angles 153–172°.
- Tyr16–probe O···O = **2.552 Å**.

**Provenance of the published 2.48 Å.** It could not be traced to either structure examined:
- 5KP4 chain B (WT : 19NT; Table S3 "2.5(7)") gives 2.570 Å;
- 1OH0 chain A (WT : equilenin; ref. 82) gives 2.536 Å.

The authors' Cartesian coordinates are not published, so our structure is labelled a **reconstructed reference**. Its geometry was not adjusted toward the published distance or field.

**Reference field** (first-order protocol, 40 points/Å², 5 grid orientations):
- −64.73 MV/cm (orientation SD 0.31): Tyr16 −43.19, Asp103 −21.54;
- MK charges: O16 −0.625, H16 +0.424, O103 −0.571, H103 +0.365 e.

**Distance-matched comparison:**
- The quadratic through the published data gives −68.0 MV/cm at 2.552 Å, so 3.3 MV/cm (4.8%) of the reference difference is not explained by the distance.
- Three contributions remain undetermined:
  - where the field is evaluated (the midpoint convention gives −68.4 here, the C/O-nuclear average −64.7; Section S20.3);
  - Gaussian09 versus our MK point sets;
  - hydrogen positions.

## S20.3 Observable implementation

**Charge fit:**
- MK radii from Singh & Kollman (ref. 83): H 1.20, C 1.50, O 1.40 Å.
- Layers at 1.4, 1.6, 1.8 and 2.0 × radius, built from quasi-uniform sphere points.
- Least-squares fit with only the total charge constrained (Gaussian Pop=MK default).
- The ESP is computed from the SCF density with exact one-electron integrals; two integral routes agree to 10⁻¹² au.
- The fit solver contributes no noise: normal equations and SVD agree to 3×10⁻¹¹ e; cond(A) = 1.4×10³.

**Field:**
- F (MV/cm) = 1439.96 Σ q r̂/r² (e, Å).
- It is evaluated as the mean of the fields at the probe C and O nuclei, projected on C→O. This convention was fixed before any field was computed, because Gaussian `prop=efg` reports fields at nuclei.
- Midpoint, O-only and C-only conventions are reported as sensitivity checks, never selected.

**MK grid conditioning:**
- Buried-atom charges depend on the grid's orientation. At the Gaussian-like density of 1 point/Å² the total field varies with SD 2.1 MV/cm across orientations; at 40 points/Å² the SD is 0.31 MV/cm.
- Any single MK value, including the published one, therefore carries an implementation-level uncertainty of roughly ±2 MV/cm.
- The first-order protocol's pre-specified density criterion (orientation SD ≤ 0.01 MV/cm) was not met at any density, and the rule's fallback (40 points/Å²) was applied.

## S20.4 First-order (linear) benchmark

Protocol hashed before any field was computed (`PRESPECIFIED_PROTOCOL.json`).

**Derivative:**
- Central differences of the rigid Tyr16 translation at h = ±0.005 and ±0.010 Å, five matched grid orientations.
- k = **78.50 ± 1.99** MV/cm Å⁻¹ (h = 0.010 Å; 82.06 at 0.005 Å; converged within the pre-specified tolerance).
- Tyr16 contributes +87.28 and Asp103 −8.78.
- The curvature was unresolved: +72 ± 618 MV/cm Å⁻².

**Frozen predictions** (2026-11-29T07:51Z, SHA-256 `ba0bac2d…`): ΔF = 7.85 and 15.70 MV/cm at 0.10 and 0.20 Å.

**DFT endpoints** (first-order protocol): 6.773 and 11.846 MV/cm.

**Result:**
- Errors against our own DFT are +16% and +33%. The pre-specified FAIL threshold was 10% or 1 MV/cm.
- Errors against the published shifts are −9.8% and +6.8%. That agreement arises from cancellation between the longer reference distance and the linear overshoot.
- **Verdict: FAIL.**

**Derivative cross-checks:**
- The quadratic through our own endpoints has an initial slope of 76.2, within about 1σ of k.
- The slope of the published curve at 2.552 Å is 81.2, 3% from k.
- The midpoint, O-only and C-only conventions give the same k-versus-endpoint agreement.

## S20.5 Second-order benchmark

Protocol hashed before any |s| = 0.03 or 0.05 Å geometry was computed (`second_order/SECOND_ORDER_PROTOCOL.json`), followed by three amendments (S20.6).

**Stencil:**
- s = −0.05, −0.03, 0, +0.03, +0.05 Å;
- density 40 points/Å², **30 matched grid orientations** (fixed by a precision-only rule using the first 10 orientations);
- density 20 and 80 (10 orientations each) at s = 0 and ±0.05 Å to test density convergence;
- SCF convergence 10⁻¹¹ Eh;
- the new protocol reproduces the first-order reference field to 2.2×10⁻⁵ MV/cm on shared orientations.

| Quantity (total field) | Value | Check |
|---|---|---|
| k, Richardson (h = 0.03/0.05 Å) | **78.36 ± 1.10** MV/cm Å⁻¹ | first-order k 78.50 ± 1.99 |
| k₂(h = 0.05 Å), primary | **−210.7 ± 24.1** MV/cm Å⁻² | SE ≤ max(0.15\|k₂\|, 25) = 31.6: met |
| k₂(h = 0.03 Å) | −225.3 ± 69.2 | paired difference from h = 0.05: −14.5 ± 49.6 (met; low power) |
| k₂, Richardson | −233 ± 97 | consistent |
| k₂(0.05) at densities 20, 40, 80 | −153 ± 25, −211 ± 24, −197 ± 38 | pairwise within 2 SE (met; low power at 10 orientations) |
| k₂(0.05) with 5, 10, 20, 30 orientations | −194 ± 79, −198 ± 49, −197 ± 32, −211 ± 24 | stable |
| DFT grid level 5 − 4 (paired, 5 orientations) | Δk₂ = −0.008 ± 0.0024; ΔD = +0.0025 ± 0.00003; ΔF(0) = −7×10⁻⁶ | literal significance gate failed; equivalence gate met |
| Orbital-gradient-tight (10⁻⁸) − production SCF | max \|ΔF\| = 6×10⁻⁶ MV/cm | negligible |

**Components:**
- Tyr16: k = 86.92 ± 0.84, k₂ = −233.3 ± 19.0;
- Asp103: k = −8.55 ± 0.33, k₂ = +22.5 ± 6.5.

The curvature is negative for every field-position convention (midpoint −215 ± 26, O −349 ± 31, C −72 ± 18).

**Frozen predictions** (2026-11-29T21:09:30Z, SHA-256 `5e06576a…`; endpoints computed afterwards with the same protocol and 30 orientations):

| s (Å) | Published | ISR first order (frozen) | ISR second order | DFT endpoint | Second order − DFT | First order − DFT |
|---|---:|---:|---:|---:|---:|---:|
| 0.10 | 8.7 | 7.850 | 6.783 ± 0.145 | 6.738 ± 0.043 | +0.045 ± 0.137 (+0.7%) | +1.112 ± 0.204 (+16.5%) |
| 0.20 | 14.7 | 15.700 | 11.458 ± 0.485 | 11.843 ± 0.047 | −0.385 ± 0.476 (−3.3%) | +3.857 ± 0.402 (+32.6%) |

Values in MV/cm.

**Error averages over the two points (total field):**
- MAE against own DFT: 2.48 (first order) → **0.22** (second order); RMSE 2.84 → 0.27.
- MAE against published: 0.93 → 2.58.

**Per residue:**
- Tyr16 second-order errors: −0.5% and −5.1%.
- Asp103 errors: +0.08 and +0.30 MV/cm (inside the 1 MV/cm floor). Asp103 is the least well-determined curvature.

**Separating the error sources** (total field):

| s | Reference error (DFT − published) | Truncation, first order | Truncation, second order |
|---|---:|---:|---:|
| 0.10 | −1.96 | +1.11 | +0.05 |
| 0.20 | −2.86 | +3.86 | −0.39 |

Distance-matched published shifts over the same intervals are 6.77 MV/cm (2.552–2.652 Å, interpolated) and 10.84 MV/cm (2.552–2.752 Å, extrapolated 0.072 Å beyond the published data). Our DFT gives 6.74 and 11.84.

## S20.6 Protocol amendments (all retained)

| No. | Written | Change | Reason |
|---|---|---|---|
| 1 | before any s ≠ 0 field | per-evaluation checkpointing; density study limited to s = 0, ±0.05; orientation count from a precision-only rule (N = 30) | Mac sleep (05:11–12:40) left about 54 min of computing in 8 h. About 15 min of unsaved s = +0.05 evaluations were lost when the run was stopped; its SCF density was reused. |
| 2 | before freezing | SCF-tightness check redefined by orbital gradient (10⁻⁸) | 10⁻¹² Eh energy convergence stalled at the 1.4×10⁻¹⁰ Eh noise floor in 200 cycles; log retained |
| 3 | after freezing, before any endpoint (post hoc) | integration-grid gate recast as equivalence: \|Δk₂\| + 2SE ≤ SE(k₂) | the literal significance test rejected a 0.004% effect resolved only because level-4 and level-5 fits share identical point sets |

## S20.7 Verdicts (original acceptance rule, unchanged)

| Gate | Result |
|---|---|
| Second order within max(10%, 1 MV/cm) of own DFT at both s | **met** (0.7%, 3.3%) |
| First order within the same tolerance | not met (16%, 33%) |
| Within 20% of published shifts | not met (−22%, −22%) |
| Reference reconstruction (10% field, 0.03 Å) | not met |

- First-order benchmark: **FAIL**.
- Second-order benchmark, literal numerical gate: **NOT BENCHMARKABLE**.
- Second-order benchmark, amendment-3 equivalence gate: **PASS WITH QUALIFICATIONS**.

## S20.8 Coordinate-constrained inverse (1-D)

With s = ΔF/k (first order), or the root of ½k₂s² + ks − ΔF = 0 continuous with s = 0 (second order):

| Target | Published s | First order | Second order | Needed by own DFT |
|---|---:|---:|---:|---:|
| +8.7 MV/cm | 0.10 Å | 0.111 Å | 0.136 ± 0.004 Å (discriminant 2474) | 0.135 Å |
| +14.7 MV/cm | 0.20 Å | 0.187 Å | **no real root** (discriminant −55) | ≈0.28 Å (extrapolated) |

**Limitations:**
- The quadratic peaks at 14.57 MV/cm, at s* = 0.372 Å.
- The inverse is the algebraic reciprocal of the forward model, not an independent validation.
- The reference is not stationary along s, so no minimum-energy optimality is implied.
- The close first-order inverse values (0.111 and 0.187 Å) reflect the same error cancellation as the forward comparison.

## S20.9 Scope

Validated range of the second-order expansion along this coordinate: 0 ≤ s ≤ 0.20 Å, tested at 0.03, 0.05, 0.10 and 0.20 Å. Negative s is tested only to −0.05 Å. The linear term alone holds within 10% only to about 0.05–0.08 Å.

Calculations used PySCF 2.14.0 (ref. 84) on one workstation (18 threads). The second-order study used 310 MK fits (188 min of ESP time and 15 min of SCF).
