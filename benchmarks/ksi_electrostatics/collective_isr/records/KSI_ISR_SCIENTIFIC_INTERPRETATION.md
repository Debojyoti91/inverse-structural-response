# KSI–ISR scientific interpretation

Workflow status: **RUNNING**. Quantitative interpretation below is conditional on completed numerical and target gates.

## Structural softness

The recovered analytical Hessian's softest Cartesian mode has curvature 0.000141900855 Eh/bohr². Its largest tested structural overlap is rotor_Asp103_methyl (squared overlap 0.8101). Asp103 accounts for 99.37% of its squared Cartesian displacement. The methyl hydrogen and carboxyl motions, together with fixed C39, support a boundary-coupled local rotational interpretation. This is not by itself evidence of strong electric-field control. Exact atomic weights, hydrogen-bond tangents and competing motion overlaps are tabulated.

Compliance, residue controllability and ISR mechanism: **UNVERIFIED** until numerical derivative gates pass.

## Manuscript use decision

Independently validated inverse-prediction pilot: **UNVERIFIED**. A pass supports a qualified quantitative application of ISR to this constrained cluster. It does not establish a new KSI cooperative mechanism or a general optimization advantage. A failure precludes presenting the present pilot as validated quantitative manuscript evidence.

## Independent quantum verification and controls

ISR target predictions are independently evaluated with fresh displaced-geometry SCFs, gap and occupied-subspace diagnostics, internal/external stability, network metrics and actual energies. Comparisons against conventional structural changes use equivalent achieved field changes, not nominal targets. Full-dimensional harmonic equality-constrained optimization must reproduce the ISR harmonic optimum. The nonlinear QM control is explicitly limited to a two-dimensional structural subspace; it is not evidence that ISR outperforms a fully optimized nonlinear 147-coordinate constrained calculation.

## Novelty and manuscript decision

Previously established KSI cooperative electrostatic effects are background, not a novel ISR result. The potentially new result is an independently validated inverse-response prediction linking field sensitivity, structural energetics, mode coupling and residue-restricted controllability in this particular constrained cluster. A successful local calculation would establish only a pilot; transfer to the full enzyme, boundary robustness after re-equilibration and comparable experimental observables remain unverified. If derivative or target gates fail, the present pilot does not establish quantitative ISR controllability and must not be presented as validated manuscript evidence.

The Tyr32–Tyr57 geometry departure is retained explicitly. Formal release of originally fixed coordinates at a reference with nonzero fixed-atom forces is not a new equilibrated model; such a calculation cannot validate boundary independence without separate re-equilibration. Added-freezing and mode-exclusion results are labeled diagnostics and do not replace the production Hessian.

## Primary-literature context

Earlier QM/MM work analyzed electronic inductive effects and coupling in the KSI hydrogen-bond network; cooperative hydrogen bonding is not an ISR novelty claim. [Hydrogen-bond coupling is established background](https://pmc.ncbi.nlm.nih.gov/articles/PMC2996240/).
Vibrational Stark measurements connected KSI carbonyl electric fields with catalysis. The present constrained-cluster bond-average property is not automatically the same experimental observable. [Electrostatic catalysis and observable comparability](https://pubmed.ncbi.nlm.nih.gov/25525245/).
Experimental and computational tests using noncanonical KSI residues predate this pilot; residue electrostatics should not be presented as newly discovered here. [Noncanonical mutations and electrostatic effects](https://pubs.acs.org/doi/10.1021/jacs.6b06843).
Earlier KSI dynamics calculations investigated cooperative side-chain motions and modulation of active-site fields. A new ISR contribution must be its independently verified inverse energetic prediction, rather than the general existence of structural cooperation. [Cooperative motions can modulate fields](https://pubs.acs.org/doi/10.1021/jacs.9b05323).
## Origin dependence of rotation diagnostics

Centering the full-system rotation generators reduces the largest raw rotational residual from 0.01455885 to 0.002469492 Eh/bohr. The residual remains above the stated formal precision limit. The change reflects coupling of translation error into an origin-dependent rotation generator; it must not be interpreted as a physical improvement of the Hessian. Generator-normalized residuals and all axes are in `sum_rule_origin_analysis.csv`.

