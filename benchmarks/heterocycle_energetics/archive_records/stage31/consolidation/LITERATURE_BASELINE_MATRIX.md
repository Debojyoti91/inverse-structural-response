# ISR-CDFT — literature and baseline comparison matrix

Written 2026-10-23, zero QM. References were verified against DOI or publisher records in earlier stages (Stage 25: 13 references; Stage 29: RL precedents; Stage 30: composition-space precedents). **They were not re-verified today.** Entries without a DOI are marked "citation not DOI-verified" and must be checked before submission. This is a targeted, not a systematic, review.

## 1. Methods compared with ISR-CDFT (conceptual matrix)

Columns:
- **Space**: what is varied.
- **Metric/prior**: what makes the solution unique.
- **Prop.**: property classes handled.
- **Cert.**: is every output certified by an independent QM evaluation?
- **Mech.**: does the method attribute the outcome to a mechanism?
- **Fail-pred.**: does it predict its own failure before QM?
- **Data**: does it need training data?

| Method (verified reference) | Space | Metric / prior | Prop. | Cert. | Mech. | Fail-pred. | Data | Relation to ISR-CDFT |
|---|---|---|---|---|---|---|---|---|
| **ISR-CDFT (this work)** | nuclear coordinates of a fixed molecule (L1/L2); composition via an actuator (L3) | energy Hessian K (minimum harmonic strain) | ω, η, gap, IP, f⁻; site basicity via the actuator | **yes** (endpoint QM; V1–V7) | **yes** (actuator; N = A + C + R) | **yes** (ΔE = Δ²/2κ, cross-talk, ½QᵀWQ, 1/(1−cos²)) | no | — |
| Inverse MO design: Kuhn & Beratan, *J. Phys. Chem.* 100, 10595 (1996), doi:10.1021/jp960518i | Hamiltonian / wavefunction | property optimum | transition dipoles etc. | no | no | no | no | founding inverse-design idea in composition space |
| LCAP: Wang, Hu, Beratan & Yang, *JACS* 128, 3228 (2006), doi:10.1021/ja0572046 | continuous composition | property gradient | general | partial | no | no | no | gradient-driven composition design; no strain metric |
| Alchemical variational design: von Lilienfeld, Lins & Rothlisberger, *PRL* 95, 153002 (2005), doi:10.1103/PhysRevLett.95.153002; APDFT: von Rudorff & von Lilienfeld, *Phys. Rev. Res.* 2, 023220 (2020), doi:10.1103/PhysRevResearch.2.023220 | nuclear charges at fixed geometry | alchemical derivatives | energies, deprotonation | partial | no | no | no | **closest response-guided composition precedent**; ISR uses a geometric response coefficient plus relaxation |
| Quantum-alchemy inverse design: Shiraogawa & Hasegawa, *JPCA* 127, 4345 (2023), doi:10.1021/acs.jpca.3c00205 | composition at equilibrium | property | general | partial | no | no | no | composition at equilibrium vs geometry away from equilibrium |
| QIM: Fallani, Medrano Sandonas & Tkatchenko, *Nat. Commun.* 15, 6061 (2024), doi:10.1038/s41467-024-50401-1 | learned property → structure map | data distribution | general (small molecules) | no | no | no | **yes** | global/learned vs local/derivative-exact; complementary |
| Forward COGEF + conceptual DFT: Bettens, Alonso, Geerlings & De Proft, *Chem. Sci.* 11, 1431 (2020), doi:10.1039/C9SC04507D | imposed angular strain | — (forward) | electrophilicity/nucleophilicity | n/a | yes (forward) | no | no | **closest precedent to the actuator**; ISR is the inverse map |
| COGEF: Beyer, *J. Chem. Phys.* 112, 7307 (2000), doi:10.1063/1.481330; EFEI: Ribas-Arino, Shiga & Marx, *Angew.* 48, 4190 (2009), doi:10.1002/anie.200900673; FMPES: Ong et al., *JACS* 131, 6377 (2009), doi:10.1021/ja8095834; review: Ribas-Arino & Marx, *Chem. Rev.* 112, 5412 (2012), doi:10.1021/cr200399q | constrained / force-modified PES | — | energies, paths | n/a | forward | no | no | constraint and force tools reused conceptually |
| Nuclear reactivity indices: Cohen, Ganduglia-Pirovano & Kudrnovský, *J. Chem. Phys.* 101, 8988 (1994), doi:10.1063/1.468026 | — | — | nuclear Fukui couplings | n/a | forward | no | no | the forward coupling of electronic and nuclear responses is established theory |
| Compliance / relaxed force constants: Brandhorst & Grunenberg, *Chem. Soc. Rev.* 37, 1558 (2008), doi:10.1039/B717781J | — | K⁻¹ | geometric response | n/a | yes | no | no | same K⁻¹ metric used for forward response |
| Distortion/interaction: Bickelhaupt & Houk, *Angew.* 56, 10070 (2017), doi:10.1002/anie.201701486 | — | — | energies | n/a | yes | no | no | the counterfactual-clamp decomposition is of this family |
| Ipso-angle substituent deformation: Domenicano, Murray-Rust & Vaciago, *Acta Cryst. B* 39, 457 (1983) (citation not DOI-verified) | — | — | ring angles | n/a | yes | no | no | the C3 lever is classical structural chemistry |
| Annulation and azine basicity: Hunter & Lias, *J. Phys. Chem. Ref. Data* 27, 413 (1998), doi:10.1063/1.556018; Markgraf et al., *J. Org. Chem.* 44, 3261 (1979) (not DOI-verified); Eckert-Maksić et al., *J. Chem. Soc. Perkin Trans. 2*, 1091 (2001), doi:10.1039/b101985f | — | — | PA, pKa | experiment | yes | no | no | strain-modulated basicity is known; used for Gate A |
| Descriptor-guided selection / BO: Gensch et al., *JACS* 144, 1205 (2022), doi:10.1021/jacs.1c09718; Shields et al., *Nature* 590, 89 (2021), doi:10.1038/s41586-021-03213-y | discrete candidates | surrogate model | general | via experiment/QM | no | no | yes (small) | acquisition machinery is standard; the CHEM arm is of this type |
| Δ-learning: Ramakrishnan et al., *JCTC* 11, 2087 (2015), doi:10.1021/acs.jctc.5b00099 | — | physics model + correction | energies | — | no | no | yes | analogue of A_pred + remainder |
| RL-corrected optimisers and property-targeted RL: Ahuja, Green & Li, *JCTC* 17, 818 (2021), doi:10.1021/acs.jctc.0c00971; Barrett & Westermayr, *JPCL* 15, 349 (2024), doi:10.1021/acs.jpclett.3c02771; MolOpt, *JPCB* (2023), doi:10.1021/acs.jpcb.3c04771; MolDQN, *Sci. Rep.* 9, 10752 (2019), doi:10.1038/s41598-019-47148-x | coordinates / composition | learned policy | general | no | no | no | yes | Stage 29: TD3 on the ISR task judged not justified (Gate H passed only on H3) |
| Constrained optimisation: geomeTRIC, Wang & Song, *J. Chem. Phys.* 144, 214108 (2016), doi:10.1063/1.4952956 | coordinates | — | constraints | via QM | no | no | no | used for clamps; constrained optimisation is standard |
| Synthesis precedent for fused triazines: ChemistryOpen 2025, doi:10.1002/open.202400306; Paudler & Barton, *JOC* 1966, doi:10.1021/jo01344a013; Šlachtová et al., *Angew.* 2023, doi:10.1002/anie.202306828 (parent alkylates at N1) | — | — | — | experiment | — | — | — | realizability and observable context |

## 2. Baselines actually run in this project (same QM level, same validator)

| Baseline | Where | Task | Outcome vs ISR (frozen) |
|---|---|---|---|
| **Nonlinear constrained QM** (SLSQP in delocalised internals; the reference) | Stages 13–17 | radical ω ±0.05 eV | Realises targets ISR-2 cannot (Stage 17: 10/16 paths). Local; can fail to converge (2-fluoroethyl-oxidanyl, 10,430 evaluations). Shows ISR endpoint energy excess 0.007–137 % (Stage 15) and 0.03–30 % (Stage 17) |
| **ISR-1 vs ISR-2** | Stages 6–17, 22, 28 | radical and closed shell | ISR-2 cuts radical MAE (Stage 11: 4.9 → 3.0 meV) but has pole failures; in Stage 28 ISR-1 certified 26/36 single-shot, reduced ISR-2 recovered 5 more |
| **Conventional constrained optimiser (CCO**, SQP with model Hessian + BFGS, Broyden Jacobian seeded with ISR's R0 gradients) | Stages 23, 25, 28 | 9 coupled challenges | **CCO 8/9 vs ISR 7/9**; strain within ~3 %; CCO cheaper in 6/7 where both certify; ISR break-even 2.6–7.8 targets per molecule. The CCO is not independent of ISR (seeded with its gradients) |
| **Line-scan correction** | Stage 4 | hydroxymethyl | One radical only; not validated as a W substitute |
| **Reduced-mode W** | Stages 12, 17 | methylaminyl; cohort | Did not reproduce the constrained minimum (Stage 12); G2 INDETERMINATE (Stage 17) |
| **Actuator clamp vs Cartesian ISR structure** | Stage 25 | triazine, acrylonitrile | Actuator reaches the full target at 1/r times the strain (QM 1.24×/1.42× vs predicted 1.26×/1.40×), with more cross-talk |
| **TD3 policy (closed loop) and the trust-region controller** | Stages 18C, 19 | ω control from the original RL states | TD3 actions certified but stall 27–39 meV short; C2/TRA reach targets in one step where admissible. A separate question from the published TD3 work, which is not assessed |
| **Chemistry-only Bayesian (CHEM / A2)** | Stage 30 replay; Stage 31 replay | triazine design | Stage 30: best to first target (median 1.42 core-h vs ISR 8.81). Stage 31: first "hit" was the chemistry control T06 (E2); prior not frozen before Stage 31 (post hoc) |
| **Angle heuristic (GEOM / A3)** | Stages 30, 31 | triazine design | In the triazine, GEOM's angle **is** the ISR actuator, so ISR differs from GEOM only by the ρ gate and the guidance cost. In the pyrimidine, ISR chose a distance and GEOM the ring angle; neither found a target |
| **Random (RAND / A1)** and **exhaustive (EXH / A0)** | Stages 30, 31 | design | Stage 31 G1 (uncertified flags): ISR reaches the full flag count at 75 % of budget, as do EXH and CHEM, ahead of GEOM and RAND; slowest to the first hit. n = 6: descriptive only |
| **Experiment** (relative PA/GB) | Stage 27 Gate A | three azines | Relative PA/GB within ±4 kJ/mol (e.g. −9.53 vs −8.5); absolute offset +10–11 kJ/mol |
| **Second functional (PBE0)** | Stages 27, 28, 30, 31 | all certified endpoints | Stage 28: 5/6 inside the band (radical ω −2.3 meV vs 2 meV band). Stage 31: A within 0.17, N within 0.92 kJ/mol |

## 3. Positioning statement (evidence-limited)

- **Shared with prior art:** the inverse-design aim; pseudoinverse, Taylor and KKT mathematics; constraint/force tools; strain-modulated basicity; distortion/interaction-type attribution; Bayesian acquisition.
- **Specific to ISR-CDFT, demonstrated:**
  1. one Hessian-metric inverse formulation, certified endpoint by endpoint, across open-shell, closed-shell and atom-condensed descriptors;
  2. the same objects predict cost, cross-talk, coupling penalty and failure before QM;
  3. the inverse actuator map (descriptor change → minimum-strain clamp, force, retention);
  4. a prospectively validated transfer of the actuator's response coefficient within one scaffold family, with certified geometry-mediated designs and behaving controls.
- **Not shown against any baseline:** lower cost per target, higher robustness than CCO, or a higher yield of successful designs per core-h than chemistry-only acquisition.
