# Wu–Boxer WT reference: reconstruction record

**Status: this is a reconstructed reference.** The authors' Cartesian model is not published. The structure here follows their stated protocol on PDB 5KP4 chain B. Its Tyr16 O···O(probe) distance is 2.552 Å, not the 2.48 Å that Table S5 and main-text Table 2 list for WT. No geometry was adjusted toward the published distance or field.

## Sources (saved in `sources/`, SHA-256 in `PUBLISHED_TABLE_S5.csv`)

| Item | File | Inspected |
|---|---|---|
| Article, JACS 138, 11890 (2016), doi:10.1021/jacs.6b06843 | `ja6b06843.pdf` | Figure 4 caption, DFT section, Table 2 (p. 11893) |
| SI (doi:10.1021/jacs.6b06843.s002) | `ja6b06843_si_002.pdf` | Methods S5–S6, Discussion 1 S7, Tables S3/S5/S6 (S11–S12), Figures S5/S6 |
| Earlier SI version (s001) | `ja6b06843_si_001.pdf` | Different pagination; Table S5 numbers identical by text diff (caption reads "C=O group" instead of "C=O") |
| PDB 5KP4 (WT pKSI : 19NT) | `5KP4.pdb` | Chain B (Table S3 footnote: chain a apo, chain b 19NT-bound) |
| PDB 1OH0 (WT : equilenin; Figure S1) | `1OH0.pdb` | Distance provenance check only |

Table S5 WT values were verified against the SI text: 2.48 Å, −50.8 / −23.7 / −74.5; 2.58 Å, −41.5 / −24.3 / −65.8 (+9.3 / −0.6 / +8.7); 2.68 Å, −34.8 / −25.0 / −59.8 (+16.0 / −1.3 / +14.7) MV/cm. They match your expected values. Each row sums to its total, and every printed shift equals the difference from the 2.48 Å row.

## Published protocol and how it was followed

| Published (SI S5–S7, main text) | This reconstruction |
|---|---|
| Gaussian09 | PySCF 2.14. B3LYP = `B3LYPG` (VWN3, Gaussian definition), no density fitting, grid level 4 |
| Pmini = 2-cyclohexen-1-one (A ring of 19NT) | Built from the 5KP4 6VW ring C1(=O1)–C2=C3–C4–C5–C6, with C3–C10 and C4–C13 capped by H |
| Phenol (Tyr16/32/57), acetic acid (Asp103) | Built from CG…OH (CB capped with H) and CB, CG, OD1, OD2 (CB → methyl) |
| Fragments optimized at "B3LYP/6-311G++(d,p)" | Read as the standard 6-311++G(d,p) (the SI notation is non-standard), 5D, as in Gaussian. All three fragments are true minima (no imaginary frequencies). Acetic acid first converged to a methyl-rotor saddle (86i cm⁻¹); it was restarted with the methyl rotated 60° (record in `raw/superseded_acetic_saddle/`) |
| Aligned onto the crystal residues (PyMol) | Kabsch heavy-atom fit. RMSD 0.020 (Tyr16), 0.014 (Tyr32), 0.018 (Tyr57), 0.042 (Asp103), 0.058 Å (Pmini) |
| Heavy atoms fixed; H optimized in the whole complex at B3LYP/6-31G(d,p) | geomeTRIC with all 32 heavy atoms frozen, 6-31G(d,p) in 6D (Gaussian default), Gaussian-default convergence thresholds. Heavy atoms moved at most 3×10⁻⁵ Å; maximum residual H gradient 1.6×10⁻⁴ Eh/bohr |
| Asp103 protonated, donating to the ligand | OD2 protonated: it is the oxygen nearer the ligand (2.653 vs 3.683 Å in the crystal) |

Hydroxyl H orientations were not specified. Two H-bond-network starts were optimized:
- **A:** Tyr32→Tyr57→Tyr16→ligand.
- **B:** Tyr57→Tyr32, with Tyr32 free.

The rule fixed in advance was to take the lower electronic energy. A is lower by 14.2 kcal/mol and was used. No field value entered this choice.

## Verification of the reference (`geometries/cluster_reference.xyz`)

- **Composition:** C₂₆H₃₀O₆, 62 atoms, 234 electrons, charge 0, singlet.
- **Basis:** 630 Cartesian basis functions.
- **Energy:** E = −1460.2436523 Eh.

| H-bond | O–H (Å) | H···O (Å) | O···O (Å) | ∠O–H···O (°) | Crystal O···O (Å) |
|---|---:|---:|---:|---:|---:|
| Tyr16 → probe O | 0.985 | 1.583 | **2.552** | 166.4 | 2.570 |
| Asp103 → probe O | 0.979 | 1.701 | 2.613 | 153.2 | 2.653 |
| Tyr57 → Tyr16 O | 0.988 | 1.772 | 2.754 | 172.2 | 2.760 |
| Tyr32 → Tyr57 O | 0.976 | 1.492 | 2.441 | 162.6 | 2.406 |

Probe C=O = 1.218 Å; the crystal value is 1.194 Å. Figure S6 describes the Tyr16 O–H···O as nearly linear, consistent with 166°.

## Reference discrepancy: 2.48 Å versus 2.55 Å

- **5KP4 chain B crystal O16···O(19NT): 2.570 Å.** This reproduces SI Table S3 ("WT : 19NT", 2.5(7) Å) and the other Table S3 entries for that chain (2.41, 2.76, 2.65 Å).
- **After fragment alignment: 2.552 Å.** The alignment shortens the distance by 0.018 Å.
- **1OH0 chain A (WT : equilenin), O16···O3: 2.536 Å.** That is Table S3's D40N:EQU row a, and its O103···O3 is 2.480 Å.
- Neither structure gives O16···OL = 2.48 Å. The WT reference used in Table 2 and Table S5 therefore cannot be traced to a deposited coordinate set from the published information. It may come from a different structure, chain, alignment or hydrogen-placement step, or be a labelling slip; the sources do not settle this.

Consequence: our s = 0 sits 0.072 Å further out along the curve than the published s = 0. Because the field response is strongly nonlinear, this offset changes both the reference field and the local slope (see `EXTERNAL_BENCHMARK_REPORT.md`).

## Reference field (`REFERENCE_FIELD_VALIDATION.csv`)

Primary convention, fixed in advance: MK fit with total-charge constraint only, 40 points/Å², mean over 5 grid orientations, field averaged at the C and O nuclei, projected on C→O.

| | This work (2.552 Å) | Published (2.48 Å) | Difference |
|---|---:|---:|---:|
| Tyr16 | −43.19 ± 0.29 | −50.8 | +7.61 (15.0%) |
| Asp103 | −21.54 ± 0.04 | −23.7 | +2.16 (9.1%) |
| Total | **−64.73 ± 0.31** | **−74.5** | +9.77 (13.1%) |

± values are the SD over grid orientations. MK charges (e): O16 −0.625, H16 +0.424, O103 −0.571, H103 +0.365.

At a matched distance, the published curve, read by quadratic interpolation through its three points, gives about −68.0 MV/cm at 2.552 Å. Our value is 3.3 MV/cm (4.8%) less negative. Most of the 9.8 MV/cm reference gap is therefore the distance offset; the remaining 3.3 MV/cm is a smaller model or implementation difference.

### Observable implementation notes

- **Grid:** Singh–Kollman radii (H 1.20, C 1.50, O 1.40 Å), layers at 1.4/1.6/1.8/2.0, quasi-uniform sphere points. Points inside any atom's same-layer sphere are discarded.
- **ESP:** computed from the SCF density with exact one-electron integrals. Cross-checked against an independent 3-centre route to 7×10⁻¹⁵ au.
- **Charge fit:** constrained least squares with total charge 0 (Gaussian Pop=MK default). On water the fit gives O −0.737 e, the expected MK range.
- **Units:** F (MV/cm) = 1439.9645 × Σ q r̂ / r² (e, Å).
- **Not specified in the paper (ambiguities):**
  - the point at which the field is evaluated. Primary is the mean over the C and O nuclei, chosen in advance because Gaussian `prop=efg` reports fields at nuclei; midpoint, O-only and C-only are reported as sensitivity checks;
  - Gaussian's exact MK point set;
  - the convention behind the 2.74 D "O–H dipole" for a pair that is not charge-neutral. That number was not used.
- **Grid conditioning:** MK charges on buried atoms in a 62-atom cluster are poorly determined.
  - At the Gaussian-like 1 point/Å², the total field varies by SD 2.1 MV/cm across grid orientations (range −60.4 to −64.9).
  - At 40 points/Å² the SD is 0.31 MV/cm.
  - The planned 0.01 MV/cm criterion was not met at any density, so the rule used its fallback of 40 points/Å².
  - Any single Gaussian09 MK value, including the published −74.5, therefore carries an implementation-level uncertainty of roughly ±2 MV/cm.
- **Field-position sensitivity at 40 points/Å²:** total −64.7 (C/O average), −68.4 (midpoint), −94.8 (O), −34.6 (C). The midpoint is closer to the published value but was not selected: the choice was fixed before any field was computed.
