# Revised Summary (replaces the current "Summary" section)

<!-- Target length ≈ 200 words, unreferenced, Nature summary-paragraph style. Every number is traceable in CLAIM_TO_EVIDENCE_MATRIX.csv (claim IDs S-1 … S-7). -->

Electronic-structure theory predicts how a molecule's electronic properties respond to a given geometry. Chemistry often needs the converse: which nuclear motion, at what energetic cost, produces a prescribed electronic change? Here we formulate inverse structural response (ISR). From the electronic-property gradient and the energy Hessian of a reference minimum, ISR obtains the minimum-harmonic-energy displacement, its distribution over normal modes, and the higher-order conditions under which this local answer fails. The first-order solution is standard constrained Hessian-weighted compliance; the contribution is its use as a tested inverse map.

For 1,2,4-triazine, a full 21-mode prediction changed the Fukui index of the reactive nitrogen by +0.010 and −0.010 e. Independent quantum-chemical calculations at the predicted geometries reproduced these changes to within 0.55 % and 1.57 %, and the deformation energy to better than 0.1 %. Symmetry excluded every out-of-plane mode; six in-plane modes combined into a counter-rotation of adjacent ring angles, and holding one ring angle alone retains 79.6 % of the response.

For the methylaminyl radical, an antisymmetric torsional response pole made the second-order prediction fail where first order succeeded. For one target the lowest-energy constrained solution found was a rotated conformer. A diagnostic frozen in advance flagged six of nine second-order failures in an independent cohort. In prospective triazine designs, parent-derived geometric energetics transferred within 2–5 %; no pyrimidine design reached its target.

---

## Notes for the author (not for publication)

- **Word count ≈ 200**, excluding this note. If Nature's limit for the summary paragraph is tighter in the target format, cut first the clause "and the deformation energy to better than 0.1 %", then the final sentence's pyrimidine clause.
- **What changed from the current Summary.**
  - The current Summary reports only the Stage-31 transfer result. It does not mention the full-ISR closure, the mode mechanism or the failure analysis, which are now the paper's central evidence.
  - The sentence "frozen parent-calibrated sensitivities predict geometry-associated energy terms within approximately 2–5 %" is kept in substance.
  - The "angle estimates were empirical" qualification moves to the Results, where it can be stated precisely. "Prospective triazine designs" in the Summary does not imply that ISR generated the geometries.
- **"better than 0.1 %"** refers to |QM/harmonic − 1| = 1.8×10⁻⁴ and 5.3×10⁻⁴ (0.018 % and 0.053 %).
- **"six of nine"** is the out-of-sample sensitivity of the frozen Stage-13 rule on Stage 17 (TP 6, FN 3). The specificity, 5/6, is in the Results.
