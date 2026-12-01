# Integration map for the existing manuscript

**Target file (read only, not modified):**

`/Users/ddas/Downloads/Inverse Structural Response — Nature Manuscript — Numbered Rendered LaTeX Equations — 2026-10-23.docx`

- SHA-256 `6e7be4e56764eb3165c4259cc707e41b008ff0c78d02d6a7c0eecc53df4dc34d` at the time of reading (2026-10-26).
- File modification time 2026-10-26 14:37. It is the most recent ISR manuscript found locally.

**Revised copy** (new file, original untouched): `manuscript_integration/ISR_Nature_Manuscript_REVISED_COPY_2026-10-26.docx`. It applies every REPLACE and REVISE action below automatically. KEEP sections are carried over verbatim.

Actions: **KEEP** (verbatim), **REVISE** (targeted edit, text given), **REPLACE** (by a deliverable), **DELETE**, **ADD**.

## 1. Front matter

| Current element | Action | Detail |
|---|---|---|
| Title "Inverse structural response maps prescribed electronic changes onto molecular deformation and energetic accessibility" | KEEP (option offered) | Accurate. Optional sharper alternative: "Inverse structural response: from a prescribed electronic change to the nuclear motions that pay for it" |
| Author line placeholders | KEEP | author to complete |
| **Summary** | REPLACE | `REVISED_SUMMARY.md`. The current Summary describes only the Stage-31 transfer result and omits the full-ISR closure, the mechanism and the failure analysis |

## 2. Introduction (six paragraphs)

| ¶ | Opening words | Action | Detail |
|---|---|---|---|
| 1 | "The coupling of electronic structure to nuclear motion…" | KEEP | |
| 2 | "The reverse question is not solved by inverting a single scalar derivative…" | KEEP | anticipates the Case-2 result well |
| 3 | "The inverse problem also has a physical boundary…" | KEEP | anticipates Case 3 |
| 4 | "Inverse molecular design has developed through several distinct traditions…" | REVISE | Add citations: "…mapping of quantum properties to structures reported by Fallani and colleagues⁵, earlier inverse and alchemical design in composition space⁷⁻¹¹, …and electronic-structure response methods evaluate derivatives and susceptibilities⁶." |
| 5 | "We formulate this last task as inverse structural response (ISR)…" | KEEP | the equivalence statement is correct and sufficient |
| 6 | "The present work assembles the theoretical framework with a staged computational programme…" | REVISE | Replace with the text below: it announces the evidence structure actually used and drops the "radical atlas" phrase |

**Replacement for Introduction ¶6:**

> We test the formulation in three ways, each of which could have failed. For 1,2,4-triazine we predict, from reference derivatives alone, the full multidimensional displacement that changes a condensed reactivity index by a prescribed amount, and verify the result by independent quantum-chemical calculations at the predicted geometry. For the same molecule we decompose the response into normal modes and internal coordinates and test the resulting single-coordinate picture with constrained calculations. For an open-shell radical we identify, and explain mechanistically, a case in which the second-order inverse prediction fails although the first-order one succeeds, and we test a failure diagnostic frozen before an independent cohort. Finally, a prospective study of nitrogen heterocycles asks whether geometric energetics along an ISR-selected coordinate transfer to new compositions; there, ISR selects the coordinate but does not generate the geometries. Successes and failures are reported together, and every number is traceable to archived calculations.

## 3. Results

The current Results (seven subsections, five figure placeholders) are **REPLACED in full** by `REVISED_RESULTS.md` (five subsections). The table shows where each current paragraph's content goes, so nothing valid is lost.

| Current subsection / ¶ | Content | Destination in revised Results | Correction needed |
|---|---|---|---|
| "A local electronic target defines an energy-weighted nuclear response", ¶1–6 + Eqs. (1)–(6) | first-order theory | §1, Eqs. (1)–(6) | none |
| same, ¶7 "These relations make an important distinction…" | interpretation | §1 (condensed) | none |
| same, ¶8 "This solution is mathematically the constrained quadratic-model solution…" | equivalence | §1 | none |
| same, ¶9 "The reference-state qualification is essential…" | stationarity and curvature caveats | Methods "Derivatives" (move) | none |
| Figure 1 placeholder | — | Fig. 1 (now produced) | — |
| "Normal modes expose the structural mechanism…", ¶1–2 + Eq. (7) | modal compliance | §1 (Eq. 7) and §3 (data) | none |
| same, ¶3 "The modal decomposition converts…" | interpretation | §3 | Its sentence "a projected single-angle trend is not identical to the complete multidimensional inverse solution" is now quantified (r = 0.796) |
| same, Eqs. (8)–(10) and ¶4–5 | multiple targets | §1 (Eqs. 8–10) | none |
| same, ¶6 "These relations identify a useful physical asymmetry…" | soft-mode asymmetry | §4 opening (now demonstrated by methylaminyl) | none |
| Figure 2 placeholder ("populate from Stage 0–30 outputs") | — | Fig. 3 (triazine modes, verified) | — |
| "Higher-order inverse response distinguishes…", ¶1 + Eq. (11) | second-order expansion | §1 (Eqs. 11–13) | add the stationarity and pole equations (new Eqs. 12, 13) |
| same, ¶2 | second-order construction | §1 | none |
| same, ¶3 "Second-order information does not automatically improve…" | worsened predictions | §5 | **Error:** "worsened all five examined *geometry* predictions" → "worsened all five geometry-associated *energy* predictions (A_pred)" |
| same, ¶4 "Nonlinear inverse equations may admit multiple local solutions…" | poles | §4 (now demonstrated) | none |
| same, ¶5 "We therefore separate three claims…" | three claims | §1 closing + Fig. 1c | none |
| "Independent calculations benchmark local prediction…", ¶1 | closure definition | §2 | none |
| same, ¶2 "…ratio of naïve-gradient to minimum harmonic strain…1.10 to 2.24, median 1.27" | metric comparison | §3 (with the triazine value 1.417) | add "harmonic model; not evaluated by QM" |
| same, ¶3 "…8/9 versus 7/9…" | CCO comparison | §2 closing | none |
| same, ¶4 "The result is instead an interpretive one…" | positioning | Discussion | none |
| Figure 3 placeholder | — | Fig. 2 (closure) and Fig. 4 (failure); CCO stays in text | — |
| "Molecular breadth and prospective certification…", ¶1 (418 atlas) | population | **DELETE** from Results; optional SI S11 | **Error:** "418 … 417 high-confidence" is not reproducible (417 by name, 414 high-confidence); see `SUBMISSION_READINESS.md` §2.1 |
| same, ¶2–4 + Eq. (12) | prospective freeze, certification, provenance of predictions | §5 (Eq. 15) | "seven pyrimidines Q01–Q07" → "Q01–Q06 and the matched reference Q07" |
| Figure 4 placeholder (evidence hierarchy, 418 atlas) | — | **DELETE**; the hierarchy is in Fig. 1c, the freeze timeline in text | — |
| "Prospective triazines reveal transferable…", ¶1–5 | T01, T02, T03, L21 | §5 | numbers verified (T01, T02, T03, L21, PBE0, ρ, γ) |
| "Negative controls, thermal checks and pyrimidines…", ¶1–4 | T06, thermal, pyrimidines, replay | §5 + ED Fig. 1 | numbers verified |
| Figure 5 placeholder | — | Fig. 5 (produced) | — |

**New content not in the current manuscript** (added by `REVISED_RESULTS.md`):
- §2: the Stage-23 full 21-mode triazine closure, the Stage-28 replication and the radical closure cohorts;
- §3: the triazine mechanism (symmetry, modes, PED, retention, angle-only vs clamped, IP odd/even);
- §4: the methylaminyl pole breakdown, the conformational branch, and the out-of-sample diagnostic test;
- Eqs. (12)–(14).

## 4. Discussion

| Current ¶ | Action |
|---|---|
| ¶1–7 | **REPLACE** with `REVISED_DISCUSSION.md`. The current ¶2 (equivalence), ¶5 (complementarity) and ¶6 (longer-term motivation) are absorbed. The biological-context paragraph (¶6) is shortened to a single sentence in the final paragraph, because no biological system was studied |

## 5. Methods

| Current subsection | Action |
|---|---|
| "Definition of the reference response problem" | REVISE: merge with "Derivatives" and "Inverse solutions" of `METHODS_SI_INTEGRATION.md` Part A |
| "Higher-order analysis and independent closure" | REPLACE with Part A "Inverse solutions", "Independent closure and certification", "Nonlinear constrained QM" |
| "Prospective prediction freeze and molecular cohorts" | REVISE with Part A "Heterocycle decomposition and certification" |
| "Energetic decomposition and certification" + Eq. (13) | KEEP; renumber the equation to (16); add the V1–V7 definitions from Part A |
| "Electronic-structure comparisons and thermal analyses" | REPLACE with Part A "Electronic-structure levels". Delete the sentence "Detailed basis sets… require direct transcription…", which is now done |
| "Benchmark interpretation and dataset provenance" | REVISE: delete the 418/417 sentence; keep the D1 statement ("not executed") |
| ADD | Part A "Observables", "Clamped-coordinate calculations", "Pole/locality diagnostic", "Mode characters", "Statistics", "Notation", "Reproducibility" |

## 6. Table 1: revised

The current Table 1 lacks L21's frozen A_pred, T04 and T05, and the Δc/ρ columns. Replacement (all energies kJ mol⁻¹; values from `RELEASE1_REPORT.md`, `RELEASE2_RESULTS.json`, `RELEASE3_RESULTS.json`, `P4_OPTION3_RESULTS.json`):

| System | Role | Δc obs (°) | ρ | A_pred | A | N | γ | Frozen outcome |
|---|---|---|---|---|---|---|---|---|
| L21 | development (retrospective) | +1.691 | 0.660 | −8.97 | −9.33 | −17.28 | 0.540 | E1 (PASS) |
| T01 | hypothesis | +3.140 | 1.226 | −16.65 | −17.18 | −22.91 | 0.750 | E1 (PASS) |
| T02 | hypothesis | +1.366 | 0.533 | −7.24 | −7.59 | −13.42 | 0.565 | E1 (PASS), kept conformer pair |
| T03 | hypothesis | +1.846 | 0.721 | −9.79 | −10.05 | −23.37 | 0.430 | NOT_E1 (V4) |
| T04 | open question | +1.214 | 0.474 | −6.44 | — | −13.81 | — | not eligible (ρ < 0.5) |
| T05 | geometry control | +0.322 | 0.126 | −1.71 | — | −1.58 | — | target not met (PARTIAL) |
| T06 | chemistry control | +0.734 | 0.287 | −3.89 | −3.77 | −15.46 | 0.244 | decomposition INDETERMINATE |

Table note: A_pred = s_B·Δc is a parent-calibrated first-order sensitivity; Δc of new molecules was predicted by empirical additivity, not by inverse solutions. A, N and γ are signed reaction-energy quantities, not deformation energies. The A_pred column uses the observed-geometry values (T01 −16.65 etc.); the frozen pre-QM values (−16.49, bracket −8.97 to −7.26, −9.76) are given in SI S9.

## 7. Figure legends, references and end matter

| Element | Action |
|---|---|
| Figure legends (5 placeholders) | REPLACE with `FINAL_FIGURE_CAPTIONS.md` |
| References 1–5 | KEEP (numbering preserved) |
| Reference 6 (placeholder) | REPLACE with refs. 6–32 of `NOVELTY_AND_PRIOR_ART.md` §5 (verification required) |
| Data availability, Code availability | REVISE with the reproducibility statement (Part A "Reproducibility"); repository identifier to be supplied |
| Acknowledgements, Author contributions, Competing interests | KEEP (author to complete) |

## 8. Equation renumbering

| Current | Revised | Note |
|---|---|---|
| (1)–(11) | (1)–(11) | unchanged; (3) re-rendered |
| — | (12) | second-order stationarity (new) |
| — | (13) | spectral branch with poles (new) |
| — | (14) | single-coordinate retention and price (new) |
| (12) A_pred = s_B Δc | (15) | |
| (13) N = A + C + R | (16) | |
