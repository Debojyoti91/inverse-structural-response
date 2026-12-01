# Stage 30 — Literature and novelty assessment

Targeted, not systematic. References were checked against publisher, DOI or index records on 2026-10-21, or in earlier stages where stated. "Not found" means not found in this search.

## 1. Closest existing work

| Area | Work (verified) | What it does | Relation to Stage 30 |
|---|---|---|---|
| Composition-space inverse design by property gradients | Wang, Hu, Beratan & Yang, *JACS* 128, 3228 (2006), doi:10.1021/ja0572046 (LCAP) | Continuous optimisation over atomic potentials, creating a property landscape over discrete molecules | Gradient-guided chemical selection already exists. It optimises the property directly, with no geometric mechanism. |
| Alchemical perturbation | von Rudorff & von Lilienfeld, *Phys. Rev. Res.* 2, 023220 (2020), doi:10.1103/PhysRevResearch.2.023220 (APDFT); von Lilienfeld et al., *PRL* 95, 153002 (2005) | Property derivatives with respect to nuclear charges predict many compositions from one reference, including deprotonation energies | **Closest "response-guided composition" precedent.** It uses composition derivatives at fixed geometry; Stage 30 uses a geometric response coefficient plus relaxation. |
| Quantum-alchemy inverse design | Shiraogawa & Hasegawa, *JPCA* 127, 4345 (2023), doi:10.1021/acs.jpca.3c00205 | Inverse design of general properties at equilibrium geometry | Same contrast |
| Descriptor-driven chemical selection | Gensch et al., *JACS* 144, 1205 (2022), doi:10.1021/jacs.1c09718 (kraken) | DFT steric and electronic descriptors of a large ligand library, used to select ligands | Physics-derived descriptors guiding structure selection are established |
| Bayesian optimisation in chemistry | Shields et al., *Nature* 590, 89 (2021), doi:10.1038/s41586-021-03213-y | BO with descriptor features outperforms human selection | The acquisition machinery is standard |
| Multi-fidelity BO | Sabanza-Gil et al., arXiv:2410.00544 (2024) | Best practice for multi-fidelity BO in molecules and materials | Two-tier acquisition is standard |
| Δ-learning | Ramakrishnan et al., *JCTC* 11, 2087 (2015), doi:10.1021/acs.jctc.5b00099 | ML correction on top of a cheap physical model | Physics model plus learned correction is standard; it is the analogue of A_pred + remainder |
| Scaffold-constrained generation | Langevin et al., *JCIM* 60, 5637 (2020), arXiv:2009.07778 | Generation around a fixed scaffold | Constrained graph editing is standard |
| Substituent-induced ring deformation | Domenicano, Murray-Rust & Vaciago, *Acta Cryst. B* 39, 457 (1983) | Ring angles of substituted benzenes track substituent electronegativity (ipso-angle range ~113–126°) | **The C3 lever is classical structural chemistry**, not an ISR discovery |
| Annulation strain and bond localisation | Mills–Nixon literature; Eckert-Maksić et al., *J. Chem. Soc. Perkin Trans. 2*, 1091 (2001), doi:10.1039/b101985f (methyl-cation affinities of cycloalkabenzenes; cited in Stage 26/decision_post26) | Annulation alters site basicity and affinity | **Strain-modulated basicity is known** |
| Strain and azine basicity, experiment | Hunter & Lias, *J. Phys. Chem. Ref. Data* 27, 413 (1998), doi:10.1063/1.556018; Markgraf et al., *J. Org. Chem.* 44, 3261 (1979), cited in decision_post26 (not re-opened here) | Cycloalkeno-pyridine PAs; cyclobuta-quinoline pKa drop | Experimental precedent that ring strain shifts azine basicity |
| Strain/interaction decomposition | Bickelhaupt & Houk, *Angew. Chem. Int. Ed.* 56, 10070 (2017), doi:10.1002/anie.201701486 | Energies split into distortion and interaction | **The counterfactual-clamp decomposition is of this family** |
| Compliance / relaxed force constants | Brandhorst & Grunenberg, *Chem. Soc. Rev.* 37, 1558 (2008), doi:10.1039/B717781J | Linear response of geometry to forces | Basis of the deferred Δθ ≈ ∇θᵀH⁻¹f estimate |
| Mechanochemistry, forward | Bettens et al., *Chem. Sci.* 11, 1431 (2020) (Stage 25) | Imposed bending → conceptual-DFT reactivity | Forward analogue of the actuator idea |

## 2. Not novel, and not to be claimed

- Bayesian or multi-fidelity acquisition, class-offset or Δ-type correction models, scaffold-constrained enumeration.
- That substituents deform aromatic rings (ipso-angle rules) or that annulation strain changes basicity.
- Distortion/interaction-type energy decomposition.
- Combining these familiar algorithms. Putting BO, DFT descriptors and a decomposition together is not a contribution.

## 3. What could be novel (conditional on the results)

1. **A mechanism-specified inverse design chain, verified prospectively.**
   - Functional target → ISR actuator coordinate and transferable response coefficient (from one parent Hessian and property response) → composition search for molecules whose relaxed geometry encodes that coordinate.
   - Each realised effect is then split exactly into a predicted geometric part and a measured chemical part, by same-composition counterfactuals.
   - Existing composition-space methods (LCAP, APDFT, BO with descriptors) optimise the property and cannot say *why* a molecule works. Distortion analyses explain but do not design.
   - The novelty would be the **closed, falsifiable loop**: specification → design → certified mechanistic attribution. It counts only if E1 molecules exist.
2. **A physical transfer law.** The geometric coefficient s_B, measured on the clamped parent, predicts the geometric term in other compositions (P5: 2 %). If H_A holds across families (C3 substituents, other annulations), one parent calculation predicts a quantitative, composition-independent term from a neutral geometry alone. That is a reusable physical result, not an algorithm.
3. **Quantified cancellation.** A measured relation between encoded deformation and the opposing remainder, by modification class, would show when structural encoding can and cannot beat ordinary substitution. This is useful even if negative.

**Novelty criterion.** Only result 1, with a demonstrated yield advantage (`BENCHMARK_AND_BASELINES.md §5`), is a design-method advance. Results 2 and 3 are physical-chemistry findings. Without E1 molecules, Stage 30 would add an analysis, not a capability.

## 4. Main threat to significance

- **The functional target can be reached by ordinary electronics** (EWG next to N1). If chemistry-only acquisition finds E2 molecules more cheaply than ISR finds E1 molecules, the honest conclusion is that structural encoding is not the efficient route to this property, whatever the mechanistic elegance.
- **Gas-phase site protonation differs from the experimental alkylation site** (N1 for the parent). Any flagship framing needs an experimentally testable observable, such as gas-phase basicity bracketing or solution protonation-site NMR, measured on a realizable molecule.
