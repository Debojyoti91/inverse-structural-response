# ISR-CDFT — prior-art comparison and novelty assessment

2026-10-20. Every reference below was checked against its DOI record (Crossref and/or publisher/abstract page) during Stage 25. This is a **targeted** review: the five papers named by the PI plus directly relevant precedents found or recalled and then verified. It is not a systematic review. "Not found" below means not found in this search, not "does not exist".

## 1. Verified precedents and what they actually do

| # | Reference (verified) | What it does | Relation to ISR-CDFT |
|---|---|---|---|
| 1 | Kuhn & Beratan, *J. Phys. Chem.* **100**, 10595–10599 (1996), doi:10.1021/jp960518i | Inverse MO strategy: find wavefunctions that optimise a property (e.g. a transition dipole) subject to constraints, then construct a Hamiltonian that generates them. | Founding inverse-design idea, posed in **Hamiltonian/composition space**. ISR inverts in **nuclear-coordinate space of a fixed molecule**, with the energy Hessian as the metric. |
| 2 | Wang, Hu, Beratan & Yang, *JACS* **128**, 3228–3232 (2006), doi:10.1021/ja0572046 | Linear combination of atomic potentials (LCAP): continuous, gradient-based optimisation over chemical identity. | Gradient-driven inverse design in composition space; not geometric, no strain metric. |
| 3 | von Lilienfeld, Lins & Rothlisberger, *PRL* **95**, 153002 (2005), doi:10.1103/PhysRevLett.95.153002 | Variational particle-number (alchemical) approach to rational compound design. | Alchemical, composition-space inverse design. |
| 4 | Weymuth & Reiher, *Int. J. Quantum Chem.* **114**, 823–837 (2014), doi:10.1002/qua.24687 | Review of inverse quantum chemistry: finding structures with desired properties; concepts and strategies. | Frames the field ISR belongs to. Inverse design and property-gradient-driven construction are established. |
| 5 | Shiraogawa & Hasegawa, *J. Phys. Chem. A* **127**, 4345–4353 (2023), doi:10.1021/acs.jpca.3c00205 | Quantum-alchemy inverse design of general properties (dipole, atomization energy) by changing composition, with the molecule kept at its equilibrium geometry. | Closest "general property" inverse method. It changes **composition at equilibrium**; ISR changes **geometry away from equilibrium** and prices that departure. |
| 6 | Fallani, Medrano Sandonas & Tkatchenko, *Nat. Commun.* **15**, 6061 (2024), doi:10.1038/s41467-024-50401-1 | QIM: a variational auto-encoder with a property encoder learns an approximate property→structure mapping for small drug-like molecules; de novo generation with targeted properties and conformational transition paths. | Data-driven, approximate inverse mapping. ISR is first-principles, local and per-molecule, and every endpoint is QM-certified. They are complementary: global/learned vs local/derivative-exact. |
| 7 | Bettens, Alonso, Geerlings & De Proft, *Chem. Sci.* **11**, 1431–1439 (2020), doi:10.1039/C9SC04507D | Bends the C≡C in 2-butyne by angular constraints (extended COGEF), computes the bending forces and tracks conceptual-DFT electrophilicity/nucleophilicity; rationalises strained cycloalkyne reactivity. | **Closest precedent to the physical demonstration.** It is the forward map (imposed strain → descriptor change, with forces). ISR's actuator analysis is the inverse (prescribed descriptor change → minimum-strain actuator setting and force). |
| 8 | Beyer, *J. Chem. Phys.* **112**, 7307–7312 (2000), doi:10.1063/1.481330 | COGEF: constrained geometries simulate external forces. | The mechanical-constraint protocol used conceptually in Task 2. |
| 9 | Ribas-Arino, Shiga & Marx, *Angew. Chem. Int. Ed.* **48**, 4190–4193 (2009), doi:10.1002/anie.200900673 | EFEI: external force explicitly included in the electronic-structure optimisation. | Force-modified potential energy surfaces. |
| 10 | Ong, Leiding, Tao, Virshup & Martínez, *JACS* **131**, 6377–6379 (2009), doi:10.1021/ja8095834 | First-principles dynamics and minimum-energy paths for mechanochemical ring opening (FMPES). | Same family. |
| 11 | Ribas-Arino & Marx, *Chem. Rev.* **112**, 5412–5487 (2012), doi:10.1021/cr200399q | Review of covalent mechanochemistry concepts and tools. | Context for "maintainable" constraints and nN-scale forces. |
| 12 | Cohen, Ganduglia-Pirovano & Kudrnovský, *J. Chem. Phys.* **101**, 8988–8997 (1994), doi:10.1063/1.468026 | Electronic and nuclear chemical reactivity (nuclear Fukui-type couplings between electron number and nuclear forces). | The forward coupling between nuclear and conceptual-DFT responses is established theory. |
| 13 | Wang & Song, *J. Chem. Phys.* **144**, 214108 (2016), doi:10.1063/1.4952956 | geomeTRIC (TRIC coordinates; constrained optimisation). | Constrained QM geometry optimisation with internal-coordinate constraints is standard. |

## 2. What is not new (and must not be claimed)

- The weighted minimum-norm pseudoinverse Q = K⁻¹Jᵀ(JK⁻¹Jᵀ)⁻¹Δ, second-order Taylor/KKT corrections, and Lagrangian/SQP constrained optimisation are textbook mathematics.
- Inverse molecular design as a goal (refs 1–6).
- Imposing mechanical constraints and reading off conceptual-DFT reactivity changes (refs 7–11), including COGEF forces in the nN range.
- Coupling of electronic and nuclear responses within conceptual DFT (ref 12).
- Constrained geometry optimisation with internal-coordinate constraints (ref 13).
- The original published TD3 reinforcement-learning work is a separate contribution, evaluated under its own published criteria. Stages 18–19 tested a different question (closed-loop QM certification of TD3 actions on a fixed protocol). Those results do not make the published TD3 work a failure and are not part of the ISR novelty claim.

## 3. What the unified ISR-CDFT formulation adds (claims, each with its evidence status)

| Claim | Status (evidence) |
|---|---|
| C1. One energy-metric inverse formulation works unchanged for open-shell global reactivity (ω, η), closed-shell frontier gap and ΔSCF IP, and an atom-condensed Hirshfeld Fukui index. Only the property layer differs; every endpoint is certified by independent QM with explicit electronic-state continuity. | **Demonstrated at pilot scale.** Stage 23: 24 challenges, 6 molecules, 14 full / 4 partial / 6 rejected as first executed; scalar closed-shell 8/8. Stage 24: +2 recoveries. Breadth is n = 2 molecules per application. |
| C2. The same objects that give the inverse step also give a quantitative, pre-QM account of its cost and failure: ΔE = Δ²/2κ, cross-talk J_other·Q, strain amplification 1/(1−cos²_K) under coupling, and second-order errors ½QᵀWQ. | **Demonstrated.** Stage 23 A: predicted ISR-1 ω misses of 9.6/11.9 meV vs QM 9.3–9.6/11.7–11.9 meV. Stage 24: directional curvature from the ±Q₁ endpoints reproduced by a 3-D subspace model to ≤ 1 %. Acrylonitrile coupled strain 0.087 → 1.73 kcal/mol (×20 = 1/(1−0.975²)). |
| C3. A low-rank, subspace second-order correction recovers coupled constraints without full property-curvature tensors when the joint response is well conditioned, and the frozen conditioning safeguards correctly refuse it when it is not. | **Demonstrated for 2/4 challenges** (imidazole recovered; acrylonitrile refused). One molecule recovered: a pilot observation, not a general result. |
| C4. Electronic targets map to physically interpretable actuators. Retention under clamped relaxation r = cos²_{K⁻¹}(J, ∇c) and the minimum-strain actuator setting are the inverse counterpart of the forward COGEF/conceptual-DFT analysis (ref 7). | **Tested in Stage 25** (1,2,4-triazine ring angle at the reactive N; acrylonitrile C=C). Outcome in `STAGE25_REPORT.md` / `PHYSICAL_CONTROL_RESULTS.json`. Before those results the claim is a hypothesis. |
| C5. ISR is cheaper than conventional constrained optimisation. | **Not established in general.** It depends on the number of targets (amortisation), on curvature, and on whether W is affordable. See `BASELINE_COMPARISON.csv`. |

## 4. Remaining hypotheses (not demonstrated)

- Transferability beyond 2 molecules per application, and to larger, flexible or charged systems.
- That minimum harmonic strain is a useful proxy for experimental realisability (synthesis, strain-inducing scaffolds, mechanical actuation). No experiment has been done.
- That the actuator mapping (C4) identifies coordinates a chemist could actually lock, for example by ring fusion, bridging or coordination. The calculations impose the constraint mathematically.
- Accuracy relative to higher-level electronic structure: all values are B3LYP-D3(BJ)/aug-cc-pVDZ, and the f⁻ values are Hirshfeld-partitioned.
