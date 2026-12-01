# Recommended manuscript revisions (KSI material only)

**Targets:** `ISR_Nature_Manuscript_Revised.docx` and `ISR_Supplementary_Information_Revised.docx` (both 2026-11-28 17:08). No other sections are touched.

Each revision gives the exact current text and its replacement. The rationale is in `04_KSI_CLAIM_AUDIT.md`. New references are numbered provisionally 80–84 (`06_REFERENCES.md`).

---

### R1. Main text, Section 2.6, second paragraph (claim 5)

**Find:**
> ISR predictions were generated at the constrained reference geometry using the analytical Hessian and field gradient; all eight displaced structures were subsequently evaluated by independent DFT single points, without further geometry optimization, rescaling or fitting.

**Replace with:**
> ISR predictions were generated at the constrained reference geometry using the density-fitted analytical Hessian and the coupled-perturbed Kohn–Sham field gradient. Finite differences of grid-response-inclusive gradients validated the Hessian along the ISR direction but not in its three softest directions (Supplementary Section S19). All eight displaced structures were subsequently evaluated by independent DFT single points, without further geometry optimization, rescaling or fitting.

### R2. SI Section S19, electronic-consistency paragraph (claim 25: outdated)

**Find:**
> Full orbital stability passed at unrestricted ±5 MV/cm; other endpoints remain unverified in the supplied final record.

**Replace with:**
> Full orbital stability passed for the unrestricted −5, +5 and −10 MV/cm endpoints; the remaining five endpoints were not evaluated.

### R3. Main text, coordinate-resolved paragraph (KSI extension text; claim 14)

**Find:**
> The analysis identifies a nonintuitive functional coordinate within the harmonic cluster model, without establishing a mechanism of native enzyme dynamics.

**Replace with:**
> These compliance losses are predictions of the analytical harmonic model, whose softest directions failed Hessian-vector validation, and were not tested by constrained DFT optimization. The analysis therefore identifies a nonintuitive functional coordinate within the harmonic cluster model, without establishing a mechanism of native enzyme dynamics.

### R4. Methods 4.13, field-gradient sentence (claim 22)

**Find:**
> The inverse solutions followed the existing ISR formulation (Section 4.4), with the field gradient obtained by coupled-perturbed Kohn–Sham response, including moving basis functions, evaluation sites and carbonyl length.

**Replace with:**
> The inverse solutions followed the existing ISR formulation (Section 4.4), with the field gradient obtained by coupled-perturbed Kohn–Sham response, including moving basis functions, evaluation sites and carbonyl length. The response passed its coupled-perturbed convergence and rigid-body invariance checks; an independent finite-difference check of the full field gradient was not completed. Agreement between predicted and DFT field changes therefore validates the gradient only along the evaluated displacement directions.

### R5. SI Section S19, Hessian paragraph (claim 23)

**Find:**
> Three soft Cartesian directions failed the original Hessian-vector criteria (58.1%, 18.2% and 18.0%).

**Replace with:**
> Three soft Cartesian directions failed the original Hessian-vector criteria (58.1%, 18.2% and 18.0%), although their finite-difference curvatures were positive (1.50, 6.30 and 9.46 × 10⁻⁴ Eh bohr⁻²). The analytical Hessian lacks the XC grid-response term included in the gradients, and its rigid-body sum rules failed the formal precision limits (translation 2.2 × 10⁻⁴ Eh bohr⁻², rotation 1.5 × 10⁻² Eh bohr⁻¹).

**Add after "These checks support the predicted directional response without certifying the full inverse Hessian.":**
> Because the Hessian-vector product along the ISR direction agrees with finite differences to 0.134%, the predicted unrestricted displacement satisfies the harmonic stationarity condition Hq ∝ g with respect to the finite-difference DFT Hessian along that direction; it is not certified as a constrained minimum of the full energy surface.

### R6. New main-text paragraph: Wu–Boxer benchmark (claim 29)

Insert the text of `01_MAIN_TEXT_PARAGRAPH.md` as the final paragraph of Section 2.6, before the Fig. 6 legend. Add one sentence to the Discussion's KSI paragraph, after "…the electronic and Hessian diagnostics in Supplementary Section S19 preclude certification of the endpoints as constrained minima.":

> Against the published field-sensitivity calculation of Wu and Boxer,79 the second-order response expansion closed within 3.3% of same-protocol DFT over 0.20 Å, whereas the first-order expansion failed beyond about 0.05–0.08 Å (Supplementary Section S20); this is an external computational comparison, not validation against vibrational Stark measurements.

### R7. New Methods subsection 4.14

> **4.14 External Wu–Boxer field-sensitivity benchmark.** The wild-type model of ref. 79 was reconstructed from PDB 5KP4 chain B: phenol (Tyr16, Tyr32, Tyr57), protonated acetic acid (Asp103) and 2-cyclohexen-1-one (ref. 80). Fragments were optimized at B3LYP/6-311++G(d,p), aligned to the crystal, and hydrogen positions optimized in the complex with heavy atoms fixed at B3LYP/6-31G(d,p) (Gaussian09 conventions: VWN3, Cartesian d functions, no density fitting; PySCF 2.14.0, ref. 84; geomeTRIC). The field was computed by Coulomb's law from Merz–Kollman charges (refs. 81, 83; total-charge constraint) on the Tyr16 and Asp103 hydroxyl O and H atoms, averaged over the probe C and O nuclei and projected on C→O. MK fits used 40 points Å⁻² with 5 (first order) or 30 (second order) grid orientations matched across geometries. Derivatives along the rigid Tyr16 translation were obtained by central differences (h = 0.005–0.010 Å, first order; 0.03 and 0.05 Å, second order). Predictions were hashed before endpoint calculations. Protocols, amendments and all raw evaluations are in Supplementary Section S20 and the release repository.

### R8. New SI Section S20 and figure

Insert `02_SI_SECTION_S20_WU_BOXER_BENCHMARK.md` as SI Section S20, with `Figure_WuBoxer_TableS5_Benchmark.pdf` as Supplementary Fig. S-WB (four panels: field response, field shifts, truncation error, curvature convergence) and `TABLE_WU_BOXER_NUMERICAL_COMPARISON.csv` as Supplementary Table S29. Add `03_LIMITATIONS_REFERENCE_AND_EXPERIMENTAL_CONTEXT.md` (sections A–C) as S20.10.

### R9. Reference list

Ref. 79 (Wu & Boxer 2016) already exists and is confirmed. Ref. 9 (Fried et al. 2014, pp. 1510–1514) is confirmed; Wu & Boxer list 1510–1513, but Crossref gives 1510–1514. Add refs. 80–84 from `06_REFERENCES.md`.

### Not recommended

- Do not describe the Wu–Boxer benchmark as experimental validation, or compare it with the −141.3 MV/cm VSE field.
- Do not include the paused minimum-energy extension. It is not validated: the reference is unconverged, there is no Hessian, and there are no endpoints.
