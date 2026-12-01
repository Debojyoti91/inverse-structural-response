# Submission readiness

Assessment as of 2026-10-26, after Phase-2 verification and manuscript integration. No new QM was run. Items are separated by kind, as requested.

## 1. Completed scientific demonstrations (evidence verified from archived data)

| Demonstration | Key verified numbers | Evidence level |
|---|---|---|
| **Full-ISR prediction with independent QM closure** (1,2,4-triazine) | Δf⁻ +0.010055 / −0.009843 e for ±0.010 e targets (0.55 % / 1.57 %); QM/harmonic energy 0.99982 / 0.99947; frozen criteria (20/20 hashes match); QM geometry = R₀ + q* to 5 × 10⁻¹³ Å | recomputed from raw Multiwfn charges and SCF energies |
| **Prospective replication** (Stage 28) | 4/4 f⁻ scalar targets on two further heterocycles (0.19–5.67 %); 31/48 cohort-wide, 31/36 given a valid electronic-state setup | record (4/4); report (cohort totals) |
| **Physical mechanism** (same triazine) | exact symmetry zeros; 6 in-plane modes = 90.0 %; PED classes 45/42/12 %; N2 +2.05°, N1 −1.70°; retention 0.796 (QM 0.789); clamp price 0.380 vs QM 0.375/0.385 kcal mol⁻¹; IP odd part = first order | recomputed; constrained-QM records re-parsed |
| **Validity limit** (methylaminyl) | first order 0.35/1.84 meV, second order 11.41/44.23 meV; poles +2.20/−3.92 (antisymmetric torsion); 6/6 roots enumerated independently; 60.4° rotated solution at 42.5 % of the ISR-1 energy (−0.05 eV) | recomputed from stored arrays and fingerprints |
| **Failure-diagnostic validation** | frozen rule, predeclared, applied unchanged to Stage 17: TP 6, FN 3, FP 1, TN 5 (+1 unclassifiable); sensitivity 6/9, specificity 5/6; all 4 pole failures flagged | recomputed metrics (≤ 3 × 10⁻¹²) |
| **Prospective heterocycle application** | slope transfer 2.7–4.8 % (T01–T03); T01 E1 (PASS); T02 E1 (PASS, kept pair); T03 NOT_E1; T06 INDETERMINATE; no pyrimidine target; no selection advantage | frozen records |

All five manuscript figures and Extended Data Fig. 1 exist as vector PDF and 600-dpi PNG, with source-data CSVs and hashes.

## 2. Unresolved documentation issues (must be fixed or removed before submission)

1. **Radical descriptor-cohort denominator.** The current manuscript states "418 matched structures, including 417 high-confidence matches and one provisional assignment". The archived provenance audit (`stage16/COHORT_PROVENANCE.md`) reproduces only:
   - 487 radicals in the descriptor spreadsheet;
   - **417** coordinate-matched by exact name;
   - **414** high-confidence;
   - 1 provisional.

   The canonical 418/417 pair "fits the numbers" but is not proven by the files, and the ruling has been outstanding since Stage 16. **Recommendation:** remove the 418 sentence from the Results (the revised Results do not need it). If a population number is wanted, report "414 high-confidence radicals (of 487 in the descriptor set)" with the provenance note in SI S11. The earlier manuscript count of 587 is not reproducible and must not appear.
2. **Two populations conflated.** The current text speaks of a "radical atlas" without distinguishing:
   - the descriptor/structure cohort (487 → 414);
   - the Tier-1 compliance atlas of **103** radicals (47 historical + 56 prospective), with H, g and χ_P but no second-order closure. Its population statistics were judged NOT SUFFICIENT under the frozen stability rule.

   Neither is inverse validation. The revised text avoids both. If either is retained, it must be labelled precisely.
3. **Error in the current Results.** "Adding parent-derived second-order curvature worsened all five examined geometry predictions". The archived analysis (M2) concerns the five **geometry-associated energy** predictions A_pred, not geometry predictions. Corrected in the revised Results §5.
4. **Table 1.** The L21 "A predicted" cell reads "—", but the frozen value exists (−8.97 kJ mol⁻¹, `P4_OPTION3_RESULTS.json`). T04 and T05 are absent. A revised Table 1 is given in `INTEGRATION_MAP.md`.
5. **Pyrimidine count.** "Seven pyrimidines Q01–Q07" should read "six pyrimidine candidates Q01–Q06 and the matched reference Q07 (not counted)".
6. **Bibliography.** Five references plus a placeholder. The revised list (`NOVELTY_AND_PRIOR_ART.md` §5) has 32 entries. **None has been re-verified**, and 12 standard method citations (†) were added without DOIs. Every entry needs checking against publisher records.
7. **Stage-23 headline erratum.** Any reuse of Stage-23 cohort counts must use 14/4/6 (of 24), not "16 full". Disclose the erratum in SI S11.
8. **Equation (3) typesetting.** The current rendering of "arg min" breaks across the subscript. Re-render (the revised copy uses a new rendering).
9. **Data and code availability.** Placeholders. A repository with a permanent identifier is needed for the archive, `run_all.sh` and the scripts.
10. **Figure source-data notation.** The figure labels now use the manuscript notation. The CSV column names keep the archive notation (K, J, κ, W); the Methods give the mapping.

## 3. Missing manuscript components

| Component | State |
|---|---|
| Title, Summary, Introduction | Summary rewritten. Introduction kept (minor edits in `INTEGRATION_MAP.md`). Title acceptable; an alternative is offered |
| Results | rewritten (`REVISED_RESULTS.md`, ≈ 3,700 words of prose plus three short tables) |
| Discussion | rewritten (`REVISED_DISCUSSION.md`, ≈ 1,400 words) |
| Methods | complete technical text in `METHODS_SI_INTEGRATION.md` Part A; needs merging and length control (Nature Methods ≈ 3,000 words) |
| Figures 1–5, Extended Data Fig. 1 | ready (`figures/`) |
| Figure legends | `FINAL_FIGURE_CAPTIONS.md` |
| Table 1 | revised version in `INTEGRATION_MAP.md` |
| Supplementary Information | plan in `METHODS_SI_INTEGRATION.md` Part B; content exists in Phase-2 files; assembly not done |
| References | list drafted; verification outstanding |
| Data/code availability, author information, contributions, competing interests, acknowledgements | author to supply |
| Reporting summary / editorial checklists required by the journal | not prepared |
| Cover letter | not prepared |

**Length.** Introduction (≈ 630) + Results (≈ 3,700) + Discussion (≈ 1,400) ≈ 5,700 words, plus Methods ≈ 1,250 (from the revised copy). This is over a typical Nature article main text (≈ 3,000–5,000 words). Trimming candidates, in order:
1. the radical-cohort paragraph of Results §2;
2. the Q06 detail and the replay paragraph of §5 (move to SI);
3. the multiple-target equations (8)–(10) (move to Methods).

## 4. Optional future research (not needed for the claims as written)

| Item | Would add | Cost (from archived estimates) |
|---|---|---|
| D1 actuator-selection test (prepared, frozen, not run) | whether ISR-ranked coordinates carry more functional leverage than heuristic ones: the only test of an ISR-specific design choice | 6.8 central / 17.3 upper bound alloc core-h |
| PBE0 single points at the two triazine endpoints | cross-functional robustness of Case-1 closure | ≈ 0.1–0.2 core-h |
| Two-scale f⁻ gradient | numerical provenance of J for the triazine | ≈ 1–2 core-h (rough) |
| T02-ENS | ensemble geometric share for T02 | ≈ 14.5 central / 17.9 high core-h (protocol drafted) |
| Constrained QM optimisation of the scalar triazine target | the true constrained minimum (optimality question) | small (est. < 1 core-h; not estimated in archive) |
| Correlated-wavefunction or solvent checks; second-family success; experimental observable | generality and chemical relevance | substantial |

## 5. Genuine submission blockers

**Mechanical blockers.** These must be done before any submission:
1. Verify or complete the bibliography.
2. Remove the 418/417 sentence, or obtain the denominator ruling.
3. Deposit data and code with a permanent identifier.
4. Supply author information and statements.
5. Merge Methods within length limits and assemble the SI.

**Scientific blockers.** For correctness of the paper as now written: **none.**
- Every quantitative claim in the revised text maps to a verified record (`CLAIM_TO_EVIDENCE_MATRIX.csv`) or is labelled source-reported.
- No claim depends on a missing calculation.

**Venue risk** (an editorial judgement, not a correctness issue). The earlier evidence assessment (`counterfactual/NATURE_EVIDENCE_ASSESSMENT.md`) concluded that the methodological claim alone is not at the level of a flagship Nature paper:
- the predictive core is established mathematics;
- the matched comparisons do not favour ISR on robustness, cost or selection yield;
- the one ISR-specific design choice (coordinate selection) has not been tested against heuristics;
- there is no experimental observable and only one successful family.

The integration strengthens the physical content: exact symmetry selection, distributed-to-local collapse confirmed by constrained QM, an excluded-alternatives failure mechanism, and an honestly calibrated diagnostic. It does not change those four points. A flagship submission is possible but carries a high risk of editorial rejection on novelty grounds. The paper as written is well matched to a rigorous physical-chemistry or computational-methods venue. If a flagship submission is pursued, the single most informative additional experiment is D1 (≈ 7–17 core-h): a positive result would supply the missing ISR-specific predictive claim.
