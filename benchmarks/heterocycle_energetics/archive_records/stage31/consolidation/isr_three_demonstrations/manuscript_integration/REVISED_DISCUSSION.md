# Discussion

<!-- Replaces the current Discussion. ≈ 1,400 words. Claim IDs in comments. -->

The inverse question of this paper is which nuclear motion produces a prescribed electronic change, and at what cost. It has a precise local answer. That answer is not a new minimisation principle: Eqs. (3)–(10) are the constrained harmonic minimum familiar from numerical optimisation⁴ and from compliance analysis of vibrational response⁶. Read as an inverse map, however, the same equations turn an electronic request into three quantities that can be checked independently:
- a collective displacement;
- a price in energy;
- a decomposition over modes and internal coordinates.

Read together with their second-order extension, Eqs. (12)–(13), they also predict where the answer stops being local. The three demonstrations test these four elements separately, and each test could have failed.

<!-- D-1 -->

The first test is whether the map is quantitatively right. In 1,2,4-triazine, a full 21-mode first-order solution reached two prescribed changes of a condensed reactivity index with errors of 0.55 % and 1.57 %. The predicted deformation energy agreed with the QM energy of the unrelaxed displaced structure to better than 0.1 %. Two features make this more than an internal consistency check:
- the criteria were frozen before the displaced-geometry calculations, and the closure was recomputed from raw charges and energies;
- an independent, seeded cohort of other heterocycles reproduced the result.

The test is deliberately local. The target is a 5 % change of f⁻, reached with atomic displacements below 0.02 Å, which is the regime the harmonic model describes. In that regime ISR-1 is identical to the first step of an exact-Hessian constrained optimiser, and on matched coupled targets the converged optimiser was slightly more robust (8/9 against 7/9 certified) and cheaper for a single target. ISR's practical value is therefore not that it optimises better. It provides, before any displaced-geometry calculation, the information an optimiser only reveals by running: the displacement, its cost, its mode content and its likely failure.

<!-- D-2, D-3 -->

The second test concerns the physics. The triazine decomposition shows how a molecule distributes an electronic demand over its nuclear degrees of freedom, and the picture is not the obvious one.
- **Symmetry removes half of the problem exactly.** For a planar molecule and a reflection-invariant observable, no out-of-plane motion contributes, including the two softest modes.
- **The remainder is distributed.** Six in-plane modes are needed for 90 % of the compliance, and no single mode exceeds 29 %.
- **The distributed response is nonetheless chemically local in internal coordinates.** The Hessian weighting combines asymmetric and trigonal ring deformations with smaller ring stretches into a counter-rotation of the two adjacent nitrogens. The angle at the reactive nitrogen opens by 2.05° while its neighbour closes by 1.70°.
- **One coordinate retains most of the response.** That single angle, held fixed while everything else relaxes, retains 79.6 % of the response; the QM value is 78.9 %. Using it alone to reach the full target costs exactly 1/0.796 of the minimum.

The second-ranked angle retains only 52 %, and opening the reactive angle without relaxing the ring would cost 47 % more for a different property change. The response is therefore organised: it is selected by symmetry, distributed over soft collective modes, and expressed through one coordinate at the reactive site.

The appropriate language for this result is compliance. A property responds through the motions that are both coupled to it and cheap, and the H⁻¹ metric makes that trade-off quantitative. That is a statement about electronic–nuclear coupling, and it is testable mode by mode. The tested regime here is a single small heterocycle at one level of theory, analysed through approximate potential-energy distributions.

<!-- D-4, D-5 -->

The third test concerns failure, and here the inverse view is most informative. The methylaminyl radical breaks the expectation that more terms mean a better answer: the first-order solution closed both targets and the second-order solution failed both. The archive excludes the usual explanations. There was no electronic event, no finite-difference error and no root-selection error.

What remains is a structural mechanism. The methyl torsion is almost invisible to the property at first order but strongly curved at second order. It creates mirror-antisymmetric response poles inside the multiplier the target requires. The second-order model can then meet the target only next to a pole, where it prescribes a large torsional displacement that the expansion cannot support. At one target sign, a full constrained QM search found a different answer altogether: a methyl rotation of 60° at less than half of the first-order energy.

This is a general lesson about local inverse problems. Their reliability is governed not by the size of the requested change alone but by the position of the required multiplier relative to the poles of the generalised problem K_P v = ΛHv. Soft modes with negligible first-order coupling are precisely the ones that can bring those poles close. Such modes are common in molecules with internal rotors and should be expected wherever conformational flexibility is present; we have tested this only in small radicals.

<!-- D-6, D-7 -->

That lesson is useful only if failures can be recognised in advance. The pole rule frozen after the methylaminyl diagnosis was applied unchanged to an independent cohort. It caught all four pole-type failures and six of nine failures overall; it missed two curvature- or locality-driven failures just inside its thresholds and one electronic-state change. We regard this as the right kind of result for a diagnostic. It identifies the mechanism it was designed for, it fails transparently on mechanisms it was not designed for, and the misses are named. It is not a universal failure predictor. Combined with locality and electronic-event checks, and with nonlinear constrained QM where any check fires, it formed part of a classification in which no prospective failure escaped. That combined classification, not the pole rule alone, is the operational safeguard.

<!-- D-8 -->

The heterocycle application asks a different question and should be read differently. Composition-space inverse design⁵,⁷⁻¹¹ and forward strain–reactivity analysis¹² address neighbouring problems. There ISR did two things:
- it chose a coordinate, the reactive-site ring angle, the same coordinate that Case 2 identifies as carrying the response;
- it fixed that coordinate's scale.

A parent-calibrated slope then predicted the geometric part of protonation selectivity in new compositions to 2–5 %, and two prospectively designed triazines were certified to reach the target predominantly through that geometry. The geometries of the new molecules came from empirical additivity, not from inverse solutions. The geometric energy term is a first-order sensitivity identical to what a conventional analysis along the same coordinate would give. In the pyrimidine family, where ISR chose a different coordinate from the obvious ring angle, no design reached the target, and on this small library the heuristic angle correlated with the outcome at least as well.

The heterocycle results therefore support transfer within a family, not a design method that outperforms chemical intuition. A direct test of whether ISR's coordinate choice adds predictive power would require the paired-coordinate experiment we describe in the Supplementary Information. That experiment was not performed.

<!-- D-9, D-10 -->

Several limitations frame these conclusions.
- **Level of theory.** All quantities are gas-phase density-functional results. PBE0 cross-checks agree to within a few per cent, but there are no correlated-wavefunction or solvent calculations.
- **Observables.** The observables are conceptual-DFT descriptors (ω, f⁻, frontier gaps, ionization potentials). A change in a descriptor is not a measured change in reactivity.
- **Optimality.** The inverse solutions are local and upper-bound the constrained minimum. They do not locate it, as the methylaminyl conformer shows.
- **Sample size.** The validated cohorts are small and purposively stratified, so the success fractions describe these cohorts rather than chemical space.
- **Radical populations.** The larger radical populations assembled during this work characterise descriptors and harmonic compliances. They are not independent inverse validations.

<!-- D-11 -->

Within those limits, the results suggest a concrete use for inverse response. In any problem where an electronic property must change and the question is how a structure should accommodate it, ISR supplies three things:
- the minimum structural price and its mode-by-mode composition;
- the single coordinate, if any, that carries most of the effect;
- a pre-computation warning when the request lies beyond the reach of a local description.

Examples include tuning a reactive site by strain, rigidifying a scaffold, or interpreting how an environment perturbs a chromophore or a protonation site. The most interesting cases may be those in which the warning fires. There the electronic target is reachable only through a conformational change, and the inverse problem becomes a question about which conformational branch an electronic demand selects.

<!-- D-12 -->
