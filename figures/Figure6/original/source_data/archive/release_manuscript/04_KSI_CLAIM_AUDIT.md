# Claim-by-claim audit of the original KSI manuscript section

**Audited text:**
- `ISR_Nature_Manuscript_Revised.docx` (2026-11-28 17:08): Section 2.6, Fig. 6, Methods 4.13, Discussion;
- `ISR_Supplementary_Information_Revised.docx`: Section S19, Table S28;
- `KSI_ISR_Manuscript_Extension_HBond_Integrated.docx`.

**Evidence:** existing records only; no new calculations. Paths are relative to `KSI_ISR_pilot/run_001/restart_hydrogen_01/` (abbreviated R/). F = `post_audit_v2/ksi_isr_final_001/`, TV = F/`target_verification_001/`.

**Status key:**
- **Supported**: the record reproduces the number or statement.
- **Supported, qualify**: true, but needs added context.
- **Outdated**: the record has changed since the text was written.
- **Unsupported as worded**: needs revision.

## 1. Validation status of the original KSI calculations

| Check | Status | Evidence |
|---|---|---|
| Reference optimization | **PASS**. L-BFGS-B over the 49 mobile atoms, 13 boundary atoms fixed, 218 iterations; max gradient 6.6×10⁻⁶ Eh/bohr; E = −1460.2265590342 Eh | R/`results/reference.json`, `inputs/boundaries.json` |
| Analytic Hessian: CPKS gates, symmetry | **PASS**. CPKS relative residual 4.4×10⁻⁸; raw asymmetry 1.7×10⁻⁹ | `post_audit_v2/hessian_recovery_001/hessian_diagnostics.json`; F/`KSI_ISR_NUMERICAL_VALIDATION.md` |
| Analytic Hessian: method consistency | **Qualify**. Density-fitted (`auxbasis_response=2`) with **no XC grid-response term**, while the gradients include it | `ksi_restart.py:221` note |
| Rigid-body sum rules | **FAIL** (formal precision). Translation max 2.2×10⁻⁴ Eh/bohr² (limit 10⁻⁶); rotation max 1.46×10⁻² Eh/bohr (limit 10⁻⁵) | F/`KSI_ISR_NUMERICAL_VALIDATION.md` (hesscheck, sum_rule_origin_analysis) |
| Directional finite-difference curvature, ISR direction | **PASS**. Curvature error 0.385%; Hessian-vector error 0.134% | F/`checkpoints/hvp_analytic_isr_*.json` |
| Directional finite-difference curvature, softest eigen-directions eig0, eig1, eig2 | **FAIL** (Hessian-vector errors 58.1%, 18.2%, 18.0%; curvature errors 5.7%, 6.1%, 2.4%). The finite-difference curvatures are **positive** (1.50, 6.30, 9.46 ×10⁻⁴ Eh/bohr²) | F/`checkpoints/hvp_analytic_eig{0,1,2}_*.json` |
| Projected Hessian stability | **PASS (analytic)**. 147×147 mobile Hessian, minimum eigenvalue 1.42×10⁻⁴ Eh/bohr², no negative modes. Supported directionally by positive finite-difference curvature along eig0–2; **not certified** | `hessian_diagnostics.json`; hvp checkpoints |
| Soft-mode numerical reliability | **Not established**. The three softest analytic directions fail Hessian-vector checks. An exploratory 4-D numerical projection changes χ by −0.33 to −0.39% but was not validated | TV/`TARGET_VERIFICATION_FINAL.md` |
| Field gradient (CPKS) | **PASS** for CPKS gates and invariance (translation/rotation derivatives within bounds; reconstruction difference 0) | F/`KSI_ISR_NUMERICAL_VALIDATION.md` (analytic_field_gradient) |
| Independent finite-difference field-gradient check | **Not completed** (fdcheck UNVERIFIED). Endpoint closure validates the gradient only along the predicted directions | `independent_output_audit` in F/`KSI_ISR_NUMERICAL_VALIDATION.md`; `hb_analysis/HB_PROTON_FINDINGS.md` |
| Electronic-state consistency (occupied-overlap gate < 0.8) | **FAIL** for all 8. Explained by a geometry-transported null model (within 0.0023), with transported overlaps 0.9940–0.9996; the gate is retained as FAIL | TV/`TARGET_VERIFICATION_FINAL.md`, `tables/tv_overlap_diagnostics.csv` |
| Orbital stability | **PASS for 3 of 8** (unrestricted −5, +5 and **−10** MV/cm); 5 not evaluated (queue stopped) | TV/`checkpoints/tv_unrestricted_{-5,+5,-10}.stability.json` (−10 completed 21:56, after the 21:18 report) |
| Endpoint field validation | **6 of 8 met** (all unrestricted and probe-fixed); bond-preserving 2 of 2 failed | TV/`tables/tv_final_summary.csv` |
| Endpoint energy validation | **6 of 8 met** (same six) | same |
| Coordinate-resolved H-bond compliance | **Model prediction**. Analytic gradients of the internal coordinates match finite differences to < 10⁻⁷, but compliance losses use the uncertified Hessian; no constrained DFT test. The secant correction leaves them "essentially unchanged" (weak evidence) | TV/`hb_analysis/HB_PROTON_FINDINGS.md` |
| Minimum-energy optimality in the harmonic approximation | **Exact for the analytic quadratic model** (closed form). Against the finite-difference DFT Hessian: the stationarity condition Hq\* ∥ g is supported along the ISR direction (Hessian-vector error 0.134%); positive-definiteness is supported only directionally. **Not a certified constrained minimum.** Nonlinear constrained optimization was not performed | hvp checkpoints; TV final report |

**Independently supported results that should be kept despite the failed diagnostics:**
- the six accepted endpoint closures, which are direct DFT single points;
- the probe-fixed cost ratio (1.90 predicted vs 1.89 DFT);
- the validated ISR-direction curvature and Hessian-vector product;
- positive finite-difference curvature along the three softest analytic modes.

## 2. Claims in the manuscript text

| # | Location | Claim | Status | Note / revision |
|---|---|---|---|---|
| 1 | Abstract | ISR predicts environmental motions that alter the carbonyl field with the probe fixed, and quantifies the cost of restricting motion | Supported | probe-fixed ±5: 2/2 met; bond-preserving cost increase predicted, but those endpoints failed |
| 2 | 2.6 ¶1 | Field at the substrate carbonyl associated with catalytic energetics (ref. 9) | Supported | Fried et al., Science 346, 1510–1514 (2014); pages confirmed via Crossref |
| 3 | 2.6 ¶1 | Chemical perturbation of the indirect residues influences the active-site field (ref. 79) | Supported | Wu & Boxer VSE: Cl-Y57 −121.6, Cl-Y32 −131.3 vs WT −141.3 MV/cm. Their DFT model did not reproduce these |
| 4 | 2.6 ¶2 | 62-atom cluster from 5KP4 chain B | Supported | build records |
| 5 | 2.6 ¶2 | "ISR predictions were generated … using the analytical Hessian and field gradient" | **Supported, qualify** | add: density-fitted, no XC grid response; validated along the ISR direction, not in the softest directions (R1) |
| 6 | 2.6 ¶2 | Independent DFT single points, no optimization, rescaling or fitting | Supported | |
| 7 | 2.6 ¶3 | Unrestricted ±5/±10: field errors 2.3–8.5%, energy errors 0.7–7.4% | Supported | table |
| 8 | 2.6 ¶3 | Maximum displacement 0.089 → 0.179 Å | Supported | |
| 9 | 2.6 ¶3 | Even field component 0.149 → 0.593 MV/cm | Supported | recomputed from Table S28 |
| 10 | 2.6 ¶3 | "the response remained quantitatively predictable over the sampled unrestricted displacements" | Supported | 4/4 met |
| 11 | 2.6 ¶4 | Probe-fixed ΔF −4.7841 / +5.0687; ΔE 1.1611 / 1.1139 (predicted 1.1256 / 1.1239) | Supported | |
| 12 | 2.6 ¶4 | χ 13,240 → 6,974; predicted 1.90-fold vs DFT 1.89 | Supported, qualify | ratio of means over two targets (n = 2) |
| 13 | 2.6 ¶4 | Tyr16 43%, Asp103 40%, Tyr57 15% of squared displacement | Supported | already labelled as structural participation |
| 14 | 2.6 (ext.) | Preserving O···O removes 11.5%, donor O–H 46.0%, Tyr16 O–H 34.6% of χ | **Supported, qualify** | these are analytic-harmonic predictions from an uncertified Hessian and were not tested by constrained DFT (R3) |
| 15 | 2.6 (ext.) | At −5 MV/cm, Tyr16 O–H +0.0300 Å, O···O +0.035 Å, H···O +0.001 Å | Supported | geometry of the predicted structure (already stated) |
| 16 | 2.6 ¶5 | Bond-preserving: χ 4,930; max displacement 0.251 Å; errors 27–35% and 36–43%; 6 of 8 met | Supported | |
| 17 | Discussion | Cost increase "closely reproduced" at ±5 MV/cm | Supported, qualify | two targets |
| 18 | Discussion | Diagnostics "preclude certification of the endpoints as constrained minima" | Supported | |
| 19 | Methods 4.13 | 13 boundary atoms fixed (49 mobile); heavy-atom RMSD 0.143 Å; Tyr32–Tyr57 2.63 vs 2.41 Å | Supported | `figures_pymol/provenance_verification.json` (0.1434); hesscheck reference_departure (2.6308 vs 2.4058) |
| 20 | Methods 4.13 | E = −1460.226559034 Eh; max mobile gradient about 6.6×10⁻⁶ Eh/bohr | Supported | `results/reference.json` |
| 21 | Methods 4.13 | F₀ = −30.582586 MV/cm | Supported | analytic_field_gradient reconstruction |
| 22 | Methods 4.13 | Field gradient by CPKS including moving basis functions, evaluation sites and carbonyl length | Supported, qualify | add: no independent finite-difference check of the full gradient (R4) |
| 23 | S19 | ISR direction validated (0.385%, 0.134%); soft directions fail (58.1, 18.2, 18.0%) | Supported | add that the finite-difference curvatures along eig0–2 are positive (R5) |
| 24 | S19 | Directional numerical compliance 13,181.14 vs 13,240.28 | Supported | |
| 25 | S19 | "Full orbital stability passed at unrestricted ±5 MV/cm; other endpoints remain unverified" | **Outdated** | −10 MV/cm also PASS; 3 of 8 PASS, 5 not evaluated (R2) |
| 26 | S19 | Overlap-gate failure explained by core-orbital transport (≤0.0023) | Supported | |
| 27 | Fig. 6 caption | "All geometries are unoptimized ISR predictions, not certified minima" | Supported | |
| 28 | Methods 4.13 | DF-B3LYP/6-31G(d,p), PySCF 2.14.0, grid level 4, no dispersion | Supported | note: PySCF `b3lyp` (VWN5), not Gaussian's VWN3. This does not affect internal comparisons |
| 29 | (missing) | No statement relates the KSI field to an external published calculation | Gap | add the Wu–Boxer benchmark paragraph (R6), clearly separated: it uses a different observable and reference |

No claim was found that should be withdrawn. Claims 5, 14, 22 and 23 need qualification, and claim 25 needs updating.
