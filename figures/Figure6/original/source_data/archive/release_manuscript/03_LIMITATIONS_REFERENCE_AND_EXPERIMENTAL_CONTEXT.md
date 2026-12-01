# Reference geometry and experimental context: limitations

All statements attributed to Wu and Boxer were checked against the article (doi:10.1021/jacs.6b06843; local copy SHA-256 `1b0119d8…`) and its Supporting Information (s002, SHA-256 `922329cb…`; s001 `a340c305…`). Page numbers refer to those PDFs.

## A. What Wu and Boxer state

**1. Geometry sensitivity and crystallographic uncertainty** (SI p. S7, Discussion 1):
- Residue 16 "was translated along the O_ligand – O16 vector for a certain displacement (0.05–0.2 Å)".
- "on average, the electric field in KSI is 7 MV/cm smaller as the O-O distance increases by 0.1 Å. Since a distance difference of 0.1 Å is within the uncertainty of the crystal structures, 7 MV/cm sets the lower limit of the error in our simple modeling scheme."
- Table S5 lists separate sensitivities of "+8 MV/cm / 0.1 Å" (WT) and "+6 MV/cm / 0.1 Å" (Cl-Y16).
- The main text (p. 11893) states that "an uncertainty of 0.10 Å in the O−O distance … could introduce an error of 8 MV/cm in the calculated electric field (Table S5), limiting the model's ability to predict an observed shift of similar magnitude".

**2. Computational–experimental discrepancy** (main text p. 11893):
- "The estimated total field from these specific H-bond interactions is about 65 MV/cm smaller than that observed from VSE for all KSI variants, indicating that the rest of the protein architecture contributes approximately half of the total electric field …".
- "The highly simplified model is clearly insufficient to capture such subtly coupled interactions … The discrepancy can be partially accounted for by the possible differences between the X-ray geometry modeled and the actual equilibrium structure of each variant in solution."
- Main-text Table 2 reports a calculated −74.5 MV/cm against −141.3 ± 4.3 MV/cm from VSE (WT).

**3. Charge-model dependence** (SI Table S6). The WT calculated field is:

| Method | Field (MV/cm) |
|---|---:|
| Whole-complex electrostatic potential | −78.2 |
| MK | −74.5 |
| CHelpG | −78.5 |
| NBO | −98.1 |

The authors note that all methods predict the Cl-Y16 decrease, but that the Cl-Y57 and Cl-Y32 changes "cannot be captured without modeling in the subtle changes in the O-O distance".

**4. Charge-fitting artefact** (SI p. S7): "the fitted charges of Asp103 encompasses the influence from the aromatic structure of the nearby residue 16 (which is not unexpected since the electrostatic potential surface is used to fit the charges)".

**5. How the experimental field was obtained** (SI pp. S5, S11):
- IR C=O frequencies are converted to fields with a solvatochromic calibration, ν̄ = 0.702|F| + 1689 (Table S4 footnote: 1689.2).
- The calibration fields come from GAFF molecular-dynamics simulations of the solvents (SI ref. 13), following the solvatochromic model of SI ref. 12 (Fried, Bagchi & Boxer 2014). The Stark tuning rate can be measured independently (SI ref. 14).
- The slope is the Stark tuning rate. The listed uncertainties are ±3.1–4.3 MV/cm, from peak-position uncertainties of ±0.3–0.8 cm⁻¹.

## B. Which limitation belongs to which source

| Source | Nature | Affects this benchmark? |
|---|---|---|
| **Their computational model** | a 4-atom MK point-charge observable for two residues; a 62-atom gas-phase cluster without the protein (they estimate that about half the field is missing); X-ray-derived heavy atoms with ~0.1 Å uncertainty (7–8 MV/cm); charge-scheme dependence (−74.5 to −98.1 MV/cm) | Yes. The benchmark uses this observable by design, so it tests the response of the *model* field, not of the enzyme. |
| **Their structural reference** | the 2.48 Å WT reference is not reproduced by 5KP4 (2.570 Å) or 1OH0 (2.536 Å); no Cartesian model was published | Yes. Our reference is 0.072 Å longer, which explains the field shifts (6.77 vs 6.74 MV/cm over matched 0.10 Å intervals) but not the whole absolute-field difference (3.3 MV/cm at matched distance). |
| **Implementation of the MK fit** | Gaussian09's point set and field-evaluation position are unspecified; orientation dependence is ±2 MV/cm at Gaussian-like density | Yes, for absolute fields. Derivatives with matched orientations are much less affected. |
| **Their experimental spectroscopy** | the solvatochromic and MD-force-field calibration of the absolute field scale; Stark tuning rate; IR peak precision (±3–4 MV/cm) | **No.** The benchmark compares calculated fields only; no VSE value enters any comparison. |

## C. What may and may not be claimed

- **May claim:** agreement of local electronic-response derivatives with a published computational sensitivity test once the reference distance is matched; second-order closure against our own same-protocol DFT; a quantified reference discrepancy.
- **May not claim:**
  - experimental validation of ISR;
  - agreement with vibrational Stark fields;
  - that the whole difference from Table S5 comes from geometry (a 3.3 MV/cm absolute-field difference remains at matched distance);
  - that Wu and Boxer's reference geometry is wrong. Its origin is undocumented; it is not shown to be in error.
- **Unresolved:** the provenance of the 2.48 Å reference, and the exact Gaussian09 MK point set and field-evaluation position.
