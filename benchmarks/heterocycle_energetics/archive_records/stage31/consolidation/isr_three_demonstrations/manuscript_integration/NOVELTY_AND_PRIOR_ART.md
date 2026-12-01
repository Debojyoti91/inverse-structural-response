# Novelty and prior art

**Basis.** The archived literature matrix (`stage31/consolidation/LITERATURE_BASELINE_MATRIX.md`), the matched-method analysis (`counterfactual/MATCHED_METHOD_ANALYSIS.md`) and the Phase-2 evidence. No new literature search was performed for this document.

**Citation status.** References carry DOIs only where the archived matrix recorded them. The matrix states that those DOIs were checked in earlier project stages but not re-verified for the consolidation. **Every reference below requires bibliographic verification before submission.** References marked † were not in the archived matrix: they are standard method citations added here from general knowledge, without DOIs, and must be checked.

---

## 1. What is established and must not be claimed as new

| Ingredient used by ISR | Established as | Consequence for the manuscript |
|---|---|---|
| q* = H⁻¹g ΔP/χ_P and the multi-target form, Eq. (9) | Constrained quadratic minimisation (Lagrange / KKT). The first iterate of exact-Hessian SQP or Newton–Lagrange from a stationary point (Nocedal & Wright, ref. 4) | State the equivalence explicitly (done in Results §1). No minimisation theorem is claimed |
| χ_P = gᵀH⁻¹g and the mode sum, Eq. (7) | Relaxed (compliance) response and compliance constants (Brandhorst & Grunenberg, ref. 6). Normal-mode projections of property derivatives are standard in vibrational spectroscopy and response theory | The mode decomposition is compliance theory read backwards; its physical content is in the data |
| Second-order inversion, Eq. (12) | KKT conditions of a quadratic program with a quadratic constraint; trust-region subproblem algebra | Poles at λ = 1/Λᵢ are properties of that surrogate, not new physics |
| Single-coordinate retention, Eq. (14) | Relaxed-coordinate response (clamp one coordinate, relax the rest): compliance and COGEF/force-modified potential-energy-surface tools (refs. 6, 13–16) | Inverse use (descriptor change → clamp setting, force, price) is the specific step demonstrated |
| Coupling of electronic descriptors and nuclear motion | Nuclear reactivity indices (Cohen et al., ref. 17); conceptual DFT (refs. 3, †) | Forward coupling is established |
| Strain–reactivity analysis with conceptual-DFT descriptors | Forward analysis under angular constraints with COGEF forces (Bettens et al., ref. 12) | The closest precedent to the actuator demonstration; ISR performs the inverse map |
| N = A + C + R counterfactual decomposition | Distortion/interaction-type analysis (Bickelhaupt & Houk, ref. 18) | The decomposition is an exact identity, not a prediction |
| Inverse molecular design | Inverse MO design (Kuhn & Beratan, ref. 7); LCAP (Wang et al., ref. 8); alchemical design (refs. 9–11); learned property→structure maps (Fallani et al., ref. 5) | ISR is local and geometric (fixed composition, displaced nuclei); composition-space methods are complementary |
| PED mode assignment | Pulay–Fogarasi natural internal coordinates and PED (ref. 19†) | Used as an interpretive tool, with its approximation stated |

## 2. Comparison with established approaches

| Approach | What it answers | Relation to ISR, on the evidence of this work |
|---|---|---|
| **Conventional constrained optimisation** (SQP / quasi-Newton with the property as a constraint) | Locates a constrained stationary structure by iteration | Mathematically identical first step. On 9 matched coupled targets: certified 8/9 vs ISR 7/9; cheaper in 6/7; ISR breaks even after 2.6–7.8 targets per molecule. ISR adds pre-QM information (displacement, price, mode content, pole diagnostics), not robustness |
| **Hessian-weighted compliance / response theory** | How a structure responds to an imposed force or clamp | Same metric. ISR inverts it for an electronic target and tests the inversion against independent QM: retention 0.796 vs QM 0.789; actuator energy within 1.3 % |
| **Normal-mode and vibrational-response analysis** | Which modes couple to a property | Eq. (7) is a mode-resolved compliance. The triazine shows that compliance, not softness, selects the response: the two softest modes contribute exactly zero, by symmetry |
| **Higher-order Taylor response** | Curvature corrections to a local model | ISR-2 is the exact second-order surrogate solution. It improves closure where poles are far, and fails where an antisymmetric soft mode places a pole inside the required multiplier (methylaminyl). In the heterocycle transfer, parent second-order curvature made every geometric energy prediction worse |
| **Nonlinear constrained QM** | The constrained minimum on the true surface | The reference standard. It found a 60° conformer at 42.5 % of the first-order energy; ISR cannot represent that branch |
| **Composition-space inverse design** (LCAP, alchemical, generative) | Which molecule has the property | Different question. In the heterocycle study ISR guided coordinate choice only; selection was not more efficient than chemistry-only ordering |
| **Forward strain–reactivity (COGEF + conceptual DFT)** | How a given strain changes reactivity | ISR provides the inverse: from a requested descriptor change, the clamp setting (2.561°), price (0.380 kcal mol⁻¹) and force (0.027 E_h rad⁻¹), each confirmed by QM within 1–4 % |

## 3. What the integrated formulation contributes

These are scientific contributions supported by data, not novelty of equations.

1. **A tested inverse map.**
   - The minimum-cost displacement for a prescribed electronic change, computed in the full vibrational space, reproduced the target under independent QM to 0.55–1.57 %.
   - Its energy was reproduced to better than 0.1 %, with criteria frozen in advance.
   - A seeded prospective cohort reproduced this in other heterocycles.
2. **A physical reading of electronic compliance.**
   - Symmetry selection is exact.
   - The compliance is distributed over soft in-plane modes.
   - It collapses into one reactive-site internal coordinate with a quantified retention (79.6 %) and a closed-form price (ΔE_min/r).
   - The clamped-coordinate predictions are confirmed by constrained QM, and the angle-only and angle-clamped constructions are kept distinct.
3. **A mechanism for local inverse failure.**
   - Breakdown of second-order inversion is traced to the position of the required multiplier relative to poles of K_P v = ΛHv.
   - It is driven by soft modes that are nearly invisible at first order.
   - It is accompanied by a lower conformational branch.
   - The usual alternatives are excluded quantitatively.
4. **An honestly calibrated failure screen.**
   - A rule frozen before validation detects 6 of 9 failures and all 4 pole failures in an independent cohort.
   - Its misses are named, and it operates inside a gate hierarchy with nonlinear fallback.
5. **Transfer of geometric energetics along an ISR-selected coordinate.**
   - A parent slope predicts the geometric part of protonation selectivity in new compositions to 2–5 % within one family.
   - Two prospectively designed molecules were certified under frozen criteria.
   - This was achieved with empirical, not inverse, geometry prediction, and without efficiency gains.

## 4. Claims to avoid

- Any wording implying that Eqs. (3)–(14) are new mathematics, a new variational principle or a "law".
- Superiority over constrained optimisation in robustness, accuracy or cost.
- Universal predictivity, or universal failure detection.
- Global constrained optimality of ISR structures.
- Prospective full-ISR geometry prediction in the heterocycle study.
- Cross-scaffold transfer: the pyrimidine family gave none.
- That f⁻ explains protonation selectivity quantitatively.
- That a large descriptor population (487 / 418 / 414 / 103) constitutes inverse validation.

## 5. Reference list for the revised manuscript

The numbering follows first citation in the revised Results and Discussion. **All entries require bibliographic verification.** † = not in the archived matrix.

1. Hohenberg, P. & Kohn, W. Inhomogeneous electron gas. *Phys. Rev.* **136**, B864–B871 (1964). [from current manuscript]
2. Kohn, W. & Sham, L. J. Self-consistent equations including exchange and correlation effects. *Phys. Rev.* **140**, A1133–A1138 (1965). [from current manuscript]
3. Parr, R. G. & Yang, W. *Density-Functional Theory of Atoms and Molecules* (Oxford Univ. Press, 1989). [from current manuscript]
4. Nocedal, J. & Wright, S. J. *Numerical Optimization*, 2nd edn (Springer, 2006). [from current manuscript]
5. Fallani, A., Medrano Sandonas, L. & Tkatchenko, A. Inverse mapping of quantum properties to structures for chemical space of small organic molecules. *Nat. Commun.* **15**, 6061 (2024). doi:10.1038/s41467-024-50401-1
6. Brandhorst, K. & Grunenberg, J. How strong is it? The interpretation of force and compliance constants as bond strength descriptors. *Chem. Soc. Rev.* **37**, 1558 (2008). doi:10.1039/B717781J [title to verify]
7. Kuhn, C. & Beratan, D. N. Inverse strategies for molecular design. *J. Phys. Chem.* **100**, 10595 (1996). doi:10.1021/jp960518i [title to verify]
8. Wang, M., Hu, X., Beratan, D. N. & Yang, W. Designing molecules by optimizing potentials. *J. Am. Chem. Soc.* **128**, 3228 (2006). doi:10.1021/ja0572046 [title to verify]
9. von Lilienfeld, O. A., Lins, R. D. & Rothlisberger, U. Variational particle number approach for rational compound design. *Phys. Rev. Lett.* **95**, 153002 (2005). doi:10.1103/PhysRevLett.95.153002 [title to verify]
10. von Rudorff, G. F. & von Lilienfeld, O. A. *Phys. Rev. Res.* **2**, 023220 (2020). doi:10.1103/PhysRevResearch.2.023220 [title to add]
11. Shiraogawa, T. & Hasegawa, J. *J. Phys. Chem. A* **127**, 4345 (2023). doi:10.1021/acs.jpca.3c00205 [title to add]
12. Bettens, T., Alonso, M., Geerlings, P. & De Proft, F. *Chem. Sci.* **11**, 1431 (2020). doi:10.1039/C9SC04507D [title to add]
13. Beyer, M. K. *J. Chem. Phys.* **112**, 7307 (2000). doi:10.1063/1.481330 [title to add]
14. Ribas-Arino, J., Shiga, M. & Marx, D. *Angew. Chem. Int. Ed.* **48**, 4190 (2009). doi:10.1002/anie.200900673 [title to add]
15. Ong, M. T., Leiding, J., Tao, H., Virshup, A. M. & Martínez, T. J. *J. Am. Chem. Soc.* **131**, 6377 (2009). doi:10.1021/ja8095834 [author list and title to verify; the matrix gives "Ong et al."]
16. Ribas-Arino, J. & Marx, D. *Chem. Rev.* **112**, 5412 (2012). doi:10.1021/cr200399q [title to add]
17. Cohen, M. H., Ganduglia-Pirovano, M. V. & Kudrnovský, J. *J. Chem. Phys.* **101**, 8988 (1994). doi:10.1063/1.468026 [title to add]
18. Bickelhaupt, F. M. & Houk, K. N. *Angew. Chem. Int. Ed.* **56**, 10070 (2017). doi:10.1002/anie.201701486 [title to add]
19. † Fogarasi, G., Zhou, X., Taylor, P. W. & Pulay, P. The calculation of ab initio molecular geometries: efficient optimization by natural internal coordinates and empirical correction by offset forces. *J. Am. Chem. Soc.* **114**, 8191 (1992). [DOI and author list to verify; cited in the Phase-2 analysis as "Fogarasi & Pulay, JACS 1992, 114, 8191"]
20. Wang, L.-P. & Song, C. Geometry optimization made simple with translation and rotation coordinates. *J. Chem. Phys.* **144**, 214108 (2016). doi:10.1063/1.4952956 [title to verify]
21. † Sun, Q. et al. PySCF program package (2018 and 2020 papers). [to verify and choose]
22. † Lu, T. Multiwfn. *J. Chem. Phys.* **161**, 082503 (2024). [cited in the project's Stage-18C report; verify]
23. † Hirshfeld, F. L. *Theor. Chim. Acta* **44**, 129 (1977). [verify]
24. † Parr, R. G. & Yang, W. Density functional approach to the frontier-electron theory of chemical reactivity. *J. Am. Chem. Soc.* **106**, 4049 (1984). [verify]
25. † Parr, R. G., von Szentpály, L. & Liu, S. Electrophilicity index. *J. Am. Chem. Soc.* **121**, 1922 (1999). [verify]
26. † Becke, A. D. (1993); Lee, Yang & Parr (1988); Stephens et al. (1994): B3LYP. [verify and choose]
27. † Grimme, S., Ehrlich, S. & Goerigk, L. D3(BJ). *J. Comput. Chem.* **32**, 1456 (2011). [verify]
28. † Kendall, R. A., Dunning, T. H. & Harrison, R. J. aug-cc-pVDZ (1992). [verify]
29. † Weigend, F. & Ahlrichs, R. def2 basis sets (2005). [verify]
30. † Adamo, C. & Barone, V. PBE0 (1999). [verify]
31. Hunter, E. P. L. & Lias, S. G. *J. Phys. Chem. Ref. Data* **27**, 413 (1998). doi:10.1063/1.556018 [only if the Stage-27 PA calibration is cited]
32. Šlachtová, V. et al. *Angew. Chem. Int. Ed.* (2023). doi:10.1002/anie.202306828 [only if the alkylation-regiochemistry caveat is cited]

**Removed placeholder.** The current manuscript's ref. 6, "[Complete and verify response-theory baseline references…]", is replaced by refs. 6–20.
