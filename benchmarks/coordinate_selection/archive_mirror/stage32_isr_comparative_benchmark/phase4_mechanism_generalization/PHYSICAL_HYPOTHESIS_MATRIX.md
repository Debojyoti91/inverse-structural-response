# Physical hypothesis matrix

**Notation.** E_b = harmonic strain of clamp b at target d. r_b = retention, with E_b = E_min/r_b exactly, so *ISR rank ≡ strain rank* within a molecule. b = ½qᵀWq = second-order property term. ρ_b = b/E_b = curvature per unit strain. Λ_max = spectral radius of the pencil (W, K).

**Evidence base.**
- (QM) Stage-32 IP endpoints, 2 molecules × 4 actuators × 2 signs (`NONLINEAR_RESPONSE_ANALYSIS.md`).
- (RAD) 16 archived radicals with full finite-difference W_ω. This is a zero-QM, model-level test of the quadratic surrogate along harmonic clamp paths, on a different property and electronic structure; it was not selected on any outcome (`data/W_SURVEY_*`, Fig. P4-4).
- Everything is retrospective and EXPLORATORY.

## H-A. Compliance selection gives lower verified deformation energy than gradient selection

| Item | Assessment |
|---|---|
| Physical reasoning | ISR maximizes r_b, i.e. minimizes the harmonic strain needed for the target. |
| Guaranteed by theory | **Yes, at harmonic level, by construction.** E_ISR ≤ E_any for the same first-order target. |
| Current data | QM energy order of all 4 candidates matched the harmonic order in 4/4 cells, and QM/harmonic = 0.90–1.11. ISR had lower QM energy than gradient in all 4 cells (2 of them comparable under the frozen rule: −0.031, −0.024 kcal/mol). |
| Speculative | Whether ordering survives for larger strains, flexible molecules or torsions. |
| Predictor | E_grad/E_ISR from first-order inputs only. |
| Validation | Paired QM deformation energy among target-attaining disagreement pairs. |
| Falsified if | QM energy ordering reverses in a substantial fraction of pairs whose predicted ratio exceeds 1.2. |
| Extra derivatives | None. |
| Follows from conventional compliance | **Yes, identically.** |
| Verdict | Near-certain and low-information; it re-confirms compliance theory. **Not worth a new experiment.** |

## H-B. Compliance selection is more reliable when candidates differ strongly in stiffness

| Item | Assessment |
|---|---|
| Reasoning | If the gradient-preferred coordinate is much stiffer, a gradient pick buys its coupling with large strain. |
| Theory | Only via the minimax bound: worst-case second-order error ∝ E_b. Stiffness enters through E_b, not by itself. |
| Data | Acrolein: k_grad/k_ISR = 2.94 but E ratio only 1.26, and the gradient failed. Vinylacetylene: k ratio 0.64 (ISR stiffer), E ratio 1.46, and both succeeded. Failure tracked neither ratio (n = 2). |
| Speculative | Everything beyond n = 2. |
| Predictor | E_grad/E_ISR (preferred) or k ratio. |
| Validation | Logistic or rank association of the paired success difference with E ratio across disagreement pairs. |
| Falsified if | No monotone association, or failures at E ratio ≈ 1. Acrolein is already an example of failure at E ratio 1.26. |
| Extra derivatives | None. |
| From compliance theory | Yes. |
| Verdict | Weakly motivated, and existing data already show a counterexample to its strong form. |

## H-C. Gradient alignment, stiffness and coordinate geometry predict nonlinear response

*First-order form:* predict |b| from E_b, amplitude ‖q‖, max displacement or clamp size. *Curvature form:* predict |b| from ρ or W.

| Item | Assessment |
|---|---|
| Reasoning | Larger required deformation gives larger second-order terms, if curvature per strain is comparable. |
| Theory | |b| = ρ·E (identity) and |b| ≤ Λ_max·E (bound). Nothing ties ρ to first-order quantities. |
| Data | Across *all* candidates, \|b\| rank-correlates with E: QM acrolein Spearman 1.0, vinylacetylene 0.8; RAD median 0.52 (all-atom bonded). **Among competitive candidates (E within 2× of minimum), the strain range is 1.27–1.95 while the \|ρ\| range is 1.1–88 (RAD) and 6.8 (acrolein).** Amplitude does not predict \|b\| in acrolein (Spearman 0.0); the ISR actuator moves the molecule twice as far yet is more linear. |
| Speculative | That any first-order geometric descriptor predicts ρ. |
| Predictor | First-order: E_b. Curvature: ρ_b from W_IP. |
| Validation | Within-molecule rank correlation between predicted and QM-measured \|b\| over all validated candidates. |
| Falsified if | First-order form: no correlation among competitive candidates. Curvature form: quadratic-surrogate b fails to predict QM b. |
| Extra derivatives | Curvature form needs W_IP: a cation-gradient FD stencil (about 2.2× the neutral stencil) or Hessian–vector products. |
| From compliance theory | First-order form: yes (strain scaling). Curvature form: it is second-order Taylor / ISR-2, not first-order ISR. |
| Verdict | The first-order form is true but uninformative where decisions are made. The curvature form is almost certainly true (it is a Taylor expansion), but it is a curvature-aware method, not ISR. |

## H-D. Compliance selection produces fewer failures when the gradient-preferred coordinate is locally nonlinear

| Item | Assessment |
|---|---|
| Reasoning | Acrolein: the gradient picked a stretch with large ρ, and ISR picked a bend with small ρ. |
| Theory | None. ISR has no access to ρ. Any benefit requires a correlation between retention and ρ (that is H-F). |
| Data | 1 favourable molecule (acrolein). RAD disagreements: ISR \|b\| smaller in 1 of 2 (all-atom bonded) and 0 of 1 (heavy bonded). |
| Predictor | Requires ρ of the gradient pick, so W_IP. |
| Falsified if | In disagreement pairs, ISR \|b\| < gradient \|b\| no more often than chance. |
| Extra derivatives | Yes (W_IP). |
| From compliance theory | No; it is an empirical claim about W. |
| Verdict | It restates the acrolein observation, and the retrospective data do not support it. |

## H-E. Any practical advantage disappears when actuators are restricted to bonded coordinates

| Item | Assessment |
|---|---|
| Reasoning | Nonbonded distances act as pre-optimized collective coordinates, which is where compliance weighting matters most. With bonds, the two rankings usually agree. |
| Theory | No theorem. Agreement is expected whenever the gradient-best bond is also the softest-per-coupling bond. |
| Data | Acrolein: bonded-only tie (both fail). Vinylacetylene: bonded disagreement but no primary difference. Phase I: 18/20 agree (bonded heavy 18/20, all-atom 17/20). RAD: disagreement 1/11 (heavy bonded) and 2/16 (all-atom bonded) after symmetry ties. |
| Predictor | Universe membership (prospective). |
| Validation | Disagreement frequency and paired success difference in the bonded primary universe. |
| Falsified if | Bonded-universe disagreement ≥30% of molecules *and* a positive paired success difference reproduced in ≥2 molecules. |
| Extra derivatives | None. |
| From compliance theory | Neutral. |
| Verdict | **Best supported by existing data.** It predicts a negative or null practical result for ISR in chemically interpretable universes. |

## H-F (formulated in this phase). Retention carries information about curvature per strain beyond the strain factor

| Item | Assessment |
|---|---|
| Reasoning | The one way compliance selection could add genuine linearity value: high-retention directions (close to K⁻¹J) avoid the pencil's large-\|Λ\| directions. |
| Theory | None. The manuscript's ISR-2 pole analysis says failures are driven by soft modes "nearly invisible at first order", which would *favour* H-F if those modes have low retention. That is not a theorem. |
| Data | QM: Spearman(\|ρ\|, retention) = −0.8 in both Stage-32 molecules (n = 4 each), and the ISR pick has the lowest \|ρ\| in both. **RAD: median +0.15 (all-atom bonded), negative in only 5/14 radicals; heavy bonded −0.40 (3/5).** Lowest-strain candidate = lowest \|b\| in 5 of 6 non-trivial competitive sets (chance ≈ 2.3 expected), but in pairwise disagreements ISR wins only 1 of 2. |
| Speculative | Transfer from ω/radicals to IP/closed shells (different property, different Hessian structure). |
| Predictor | Retention (first-order) as predictor of QM ρ. |
| Validation | Within-molecule Spearman(\|ρ_QM\|, retention) in an unselected cohort; sign test across molecules. |
| Falsified if | Median within-molecule Spearman ≥ 0, or fewer than the critical number of molecules negative (`STATISTICAL_DESIGN.md`). |
| Extra derivatives | To measure ρ for many candidates cheaply: W_IP (derivative-only test). To validate: ± clamp QM for a subset. |
| From compliance theory | **No.** It would be an empirical property of molecules that makes compliance selection *practically* useful beyond strain minimization. |
| Verdict | The only hypothesis whose confirmation would add real practical value to compliance-based selection. The existing evidence is split and leans against it: positive in the 2 Stage-32 molecules, not replicated in 16 archived radicals. |

## Ranking and selection

| Hypothesis | Physical motivation | Measurable with first-order inputs | Prior evidence | Significance if confirmed | Overall |
|---|---|---|---|---|---|
| H-E | Strong | Yes | **Supportive** | Low (it is a limitation) | Best supported, low interest |
| **H-F** | Moderate | Yes (predictor); ρ needs W_IP or QM | **Mixed, leaning negative** | **Moderate** (practical value of compliance ranking) | **Selected for any future test** |
| H-C (curvature) | Strong | No | Supportive by construction | Low (established Taylor / ISR-2) | Method, not hypothesis |
| H-A | Guaranteed | Yes | Supportive | Very low | Not worth testing |
| H-D | Weak | No | One case | Low | Subsumed by H-F |
| H-B | Weak | Yes | One counterexample | Low | Reject strong form |

**Selected central hypothesis (H-F), stated falsifiably.** *In an unselected cohort of small closed-shell molecules and a bonded-coordinate actuator universe, the QM-measured curvature per unit strain of the vertical IP along ±clamp paths decreases with harmonic retention within molecules (Spearman < 0 in a majority of molecules beyond chance).* The null, which is most consistent with the archived radical data, is that retention is uninformative about ρ. Under that null, compliance selection's only systematic advantage is the strain factor (H-A), plus a loose minimax bound.
