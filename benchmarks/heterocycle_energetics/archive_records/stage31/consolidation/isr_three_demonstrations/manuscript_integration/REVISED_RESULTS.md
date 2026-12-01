# Results

<!-- Manuscript-ready text. Equations are written as display lines "$$ … $$ (n)" and are rendered by scripts/build_revised_docx.py. Claim IDs in CLAIM_TO_EVIDENCE_MATRIX.csv are given in the HTML comments after each paragraph; delete the comments for submission. -->

## An electronic target fixes a minimum-cost nuclear response

Let P(R) be a differentiable electronic observable on a defined electronic state. R₀ is a verified minimum of the Born–Oppenheimer energy, and q = R − R₀ is a displacement in mass-weighted vibrational coordinates, with rigid translations and rotations removed. To first order the property responds as

$$ \Delta P = \mathbf{g}^{\mathsf{T}}\mathbf{q} + \mathcal{O}(\|\mathbf{q}\|^{2}) $$ (1)

where g is the nuclear gradient of P. Because R₀ is stationary, the deformation energy is

$$ \Delta E_{\mathrm{def}} = \tfrac{1}{2}\,\mathbf{q}^{\mathsf{T}}\mathbf{H}\,\mathbf{q} + \mathcal{O}(\|\mathbf{q}\|^{3}) $$ (2)

with H the energy Hessian on the vibrational subspace. A prescribed change ΔP is consistent with an (n − 1)-dimensional family of displacements. The physically distinguished member is the one that costs the least energy:

$$ \mathbf{q}^{\star} = \underset{\mathbf{q}}{\arg\min}\;\tfrac{1}{2}\mathbf{q}^{\mathsf{T}}\mathbf{H}\mathbf{q}\quad\mathrm{s.t.}\quad \mathbf{g}^{\mathsf{T}}\mathbf{q} = \Delta P $$ (3)

$$ \mathbf{q}^{\star} = \frac{\mathbf{H}^{-1}\mathbf{g}}{\mathbf{g}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g}}\,\Delta P $$ (4)

$$ \chi_{P} = \mathbf{g}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g} $$ (5)

$$ \Delta E_{\min} = \frac{(\Delta P)^{2}}{2\chi_{P}} $$ (6)

Equations (3)–(6) are the constrained quadratic minimisation of numerical optimisation⁴. They are also the first step of an exact-Hessian sequential quadratic programme started at a minimum, and the relaxed-compliance construction of vibrational response theory⁶. We use them as such. What they add here is a map from an electronic request to three physical quantities:
- a collective displacement, q*;
- a property compliance, χ_P;
- a closed-form energetic price, ΔE_min.

All three are computable before any calculation at the displaced geometry. Fig. 1a shows the geometry of the solution: the Hessian metric moves the response away from the steepest property gradient towards soft collective coordinates.

In the normal-mode basis {eᵢ, kᵢ} the compliance is a sum of independent channels:

$$ \chi_{P} = \sum_{i}\frac{(\mathbf{e}_{i}^{\mathsf{T}}\mathbf{g})^{2}}{k_{i}} $$ (7)

Mode i carries amplitude qᵢ* ∝ (eᵢᵀg)/kᵢ and receives exactly the fraction (eᵢᵀg)²/(kᵢχ_P) of the minimum energy. A mode therefore participates only if it both couples to the observable and is soft enough to be affordable. Neither a ranking of property derivatives nor a ranking of frequencies identifies the response.

For m simultaneous targets with gradients G = [g₁ … g_m] and requested changes Δp,

$$ \mathbf{M} = \mathbf{G}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{G} $$ (8)

$$ \mathbf{q}^{\star} = \mathbf{H}^{-1}\mathbf{G}\,\mathbf{M}^{-1}\Delta\mathbf{p} $$ (9)

$$ \Delta E_{\min} = \tfrac{1}{2}\,\Delta\mathbf{p}^{\mathsf{T}}\mathbf{M}^{-1}\Delta\mathbf{p} $$ (10)

Holding one property fixed while changing another raises the cost of the first target by 1/(1 − cos²θ_H), where θ_H is the angle between the two gradients in the H⁻¹ metric. Near-collinear gradients make M ill-conditioned and the joint target locally inaccessible.

When the target is large, the property's own curvature matters:

$$ \Delta P = \mathbf{g}^{\mathsf{T}}\mathbf{q} + \tfrac{1}{2}\mathbf{q}^{\mathsf{T}}\mathbf{K}_{P}\mathbf{q} + \mathcal{O}(\|\mathbf{q}\|^{3}) $$ (11)

K_P is the nuclear Hessian of P. Minimising Eq. (2) subject to Eq. (11) gives the second-order stationarity conditions

$$ (\mathbf{H} - \lambda\mathbf{K}_{P})\,\mathbf{q} = \lambda\,\mathbf{g},\qquad \mathbf{g}^{\mathsf{T}}\mathbf{q} + \tfrac{1}{2}\mathbf{q}^{\mathsf{T}}\mathbf{K}_{P}\mathbf{q} = \Delta P $$ (12)

with Lagrange multiplier λ. Writing K_P vᵢ = Λᵢ H vᵢ (with vᵢᵀHvᵢ = 1), the solution branch is

$$ \mathbf{q}(\lambda) = \lambda\sum_{i}\frac{\mathbf{v}_{i}\,(\mathbf{v}_{i}^{\mathsf{T}}\mathbf{g})}{1 - \lambda\Lambda_{i}} $$ (13)

It has poles at λ = 1/Λᵢ. Equation (13) makes the failure mechanism of second-order inversion explicit, and we return to it in the fourth section. A tuning mode vᵢ with large curvature Λᵢ but negligible first-order coupling vᵢᵀg places a pole close to the origin. If the multiplier required by the target lies beyond that pole, the second-order surrogate can satisfy Eq. (12) only near the singularity, with a displacement the expansion cannot support.

Finally, the response can be read in terms of a single internal coordinate c with mode-space gradient u_c. Clamping c and relaxing every other coordinate on the harmonic surface retains the fraction

$$ r_{c} = \frac{(\mathbf{u}_{c}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g})^{2}}{(\mathbf{u}_{c}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{u}_{c})\,(\mathbf{g}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g})},\qquad \Delta E_{c} = \frac{\Delta E_{\min}}{r_{c}} $$ (14)

of the property response at the same energy, and reaches the full target at energy ΔE_c. Here r_c is the squared cosine between u_c and g in the H⁻¹ metric. This is relaxed-compliance theory⁶ written in the inverse direction; the forward problem of clamped coordinates is familiar from force-modified potential-energy surfaces¹³⁻¹⁶.

Three claims follow from these equations and must be kept apart (Fig. 1c):
1. **Algebraic attainment.** Eqs. (4) and (12) satisfy their own constraints by construction.
2. **Independent closure.** A fresh quantum-chemical (QM) calculation at q* reproduces ΔP.
3. **Physical realizability.** The displaced structure is the relevant, lowest accessible solution.

Only the second and third are tests. The rest of this paper reports what each test showed.

<!-- claims T-1 … T-6 -->

## Full inverse predictions reach independently computed electronic targets

The cleanest test of Eq. (4) is a molecule in which the full vibrational space is used, the target is fixed before any QM at the displaced geometry, and the closure is checked against raw output. We took 1,2,4-triazine at the B3LYP-D3(BJ)/aug-cc-pVDZ minimum (21 vibrational modes, lowest frequency 319.6 cm⁻¹). The observable was the Hirshfeld²³ condensed Fukui function²⁴ for electrophilic attack at N2, f⁻(N2) = q_N2(N−1) − q_N2(N) = 0.19322 e. The targets were ΔP = +0.010 and −0.010 e, with a certification band of 8 % of the target.
- **Pre-registration.** The criteria were hash-frozen (2026-10-20 13:23:46) before the reference calculation and before either endpoint calculation (14:03:35 and 14:09:02). All 20 frozen files still match their recorded hashes.
- **Gradient.** The property gradient was assembled from central differences of raw eight-decimal Hirshfeld charges and reproduces Nᵀ∇f⁻ exactly.
- **Compliance.** χ_P = 0.10377 e² E_h⁻¹. Equation (6) therefore prices a change of 0.010 e at ΔE_min = 4.818 × 10⁻⁴ E_h (0.302 kcal mol⁻¹, 0.51 k_BT at 298 K).

<!-- claims C1-1 … C1-4 -->

The predicted displacement is small and strictly planar: largest atomic displacement 0.019 Å (on N2), out-of-plane component below 10⁻¹¹ Å (Fig. 2a). Fresh neutral and vertical-cation calculations were run at exactly this geometry; the coordinates in the QM outputs agree with R₀ + q* to 5 × 10⁻¹³ Å. They gave:
- Δf⁻ = +0.010055 e and −0.009843 e, errors of 0.55 % and 1.57 % of the target, or 7 % and 20 % of the band (Fig. 2b);
- QM deformation energies of 4.8173 × 10⁻⁴ and 4.8156 × 10⁻⁴ E_h, i.e. 0.99982 and 0.99947 of the prediction (Fig. 2c). Here the ratio is [E(q*) − E(R₀)] / ΔE_min, from the converged SCF energies.

A fresh-guess SCF at each endpoint converged to the same root within 10⁻¹² E_h. Both endpoints passed internal and external stability, cation spin, and orbital-continuity checks along the path. The unconstrained ionization potential moved by −18.85 and +5.26 meV, against a first-order prediction g_IPᵀq* = ∓12.09 meV; we analyse this cross-talk below.

<!-- claims C1-5 … C1-10 -->

These closures test the prediction, not structural optimality. The displaced triazine is not a stationary point: holding it requires up to 1.3 nN on individual atoms. The electronic change persists only while the geometry is held. When a clamped variant was released (see below) it relaxed back to R₀ (r.m.s. 0.0019 Å). No constrained QM optimisation was performed for this scalar target. The nearest available evidence is the coupled triazine target, where a converged constrained optimiser found a strain 2 % lower than first-order ISR (0.297 versus 0.304 kcal mol⁻¹). We therefore treat ΔE_min as an accurate local price and an upper bound, not as the global constrained minimum.

<!-- claims C1-11 … C1-13 -->

The 1,2,4-triazine was chosen for its chemistry, not drawn at random. Two other bodies of evidence bear on generality.
- **Prospective heterocycles (Stage 28).** In a later, seeded cohort that explicitly excluded this molecule, the same protocol was applied to 1,2,3-triazine and 1,2,5-thiadiazole (reactive atom S). All four f⁻ targets were certified, with errors of 0.19–5.67 % and energy ratios 0.998–1.002.
  - Across that cohort's three application domains, 31 of 48 prospective challenges were certified (65 %; Wilson 95 % interval 50–77 %).
  - Three of 12 molecules failed the predeclared electronic-state definition before any inversion, all through near-degenerate cations. Given a valid state, 31 of 36 were certified, including all 18 scalar targets.
- **Open-shell radicals.** In earlier prospective radical cohorts, the global electrophilicity ω was controlled at ±0.05 eV with the second-order equations. Second-order closure passed 8 of 10 paths in one cohort, and all 14 paths that had a quadratic root in another.

These results are consistent with the triazine closure. They are not a population-level accuracy estimate: the cohorts are small, purposively stratified, and limited to molecules of up to nine atoms with second-order validation.

<!-- claims C1-14 … C1-18 -->

The relevant baseline is conventional constrained optimisation, not a weaker method. Equation (4) is identical to the first exact-Hessian step of such an optimiser. On nine matched coupled targets, a seeded quasi-Newton constrained optimiser was compared with ISR:
- **certification:** the optimiser certified 8 of 9 and ISR 7 of 9;
- **cost:** the optimiser was cheaper in six of the seven targets both certified;
- **break-even:** ISR's reusable Hessian pays off only after 2.6–7.8 targets per molecule.

The advantage of ISR is different in kind. Before any displaced-geometry calculation it states the displacement, its cost, its mode content and its likely failure.

<!-- claims C1-19, C1-20 -->

## Symmetry and stiffness channel the response into a single ring coordinate

Why does the triazine respond as it does? Equation (7) decomposes the 21-mode solution exactly (Fig. 3a).
- **Out-of-plane modes are excluded by symmetry.** f⁻ is invariant under reflection through the molecular plane, so its derivative along any mirror-antisymmetric displacement vanishes at the planar minimum. The six out-of-plane modes (319.6–1015.1 cm⁻¹) have couplings below 2 × 10⁻¹¹ in mode units, against at least 2.5 × 10⁻³ for every in-plane mode. They carry 10⁻¹⁹ of the compliance.
- **The two softest modes are out of plane.** They therefore contribute nothing, which illustrates that compliance is not softness.
- **Six in-plane modes carry 90.0 % of χ_P.** The asymmetric in-plane ring deformation at 634.9 cm⁻¹ alone carries 28.7 %. It is followed by ring-stretching modes at 1600.7 cm⁻¹ (20.4 %), 1024.0 cm⁻¹ (11.2 %) and 1102.6 cm⁻¹ (8.6 %), and by the trigonal and second asymmetric ring deformations at 1068.9 cm⁻¹ (14.0 %) and 727.4 cm⁻¹ (7.2 %).
- **Mode characters.** These assignments come from a potential-energy distribution over 21 natural internal coordinates¹⁹. That PED uses the diagonal of the internal force-constant matrix, which captures 0.87–1.75 of each mode's force constant. The labels of the six dominant modes are unambiguous (leading category ≥ 64 %); the percentages are approximate.
- **By internal-coordinate class**, the compliance is:
  - ring-angle deformation, 45 %;
  - ring-bond stretching, 42 %;
  - in-plane C–H bending, 12 %;
  - C–H stretching, 0.4 %;
  - out-of-plane motion, 0.

<!-- claims C2-1 … C2-6 -->

In internal coordinates the collective response has a simple form (Fig. 3c,d). At ΔP = +0.010 e:
- the ring angle at the reactive nitrogen, ∠N1–N2–C3, opens by 2.05°;
- the adjacent angle at N1 closes by 1.70°;
- the other four ring angles change by 0.4–0.7°, and no ring bond changes by more than 0.0063 Å.

The response is thus an in-plane counter-rotation of the two adjacent ring nitrogens, built from several delocalised modes. The asymmetric deformation contributes 0.65° of the 2.04° (linear) opening at N2, and the trigonal and second asymmetric deformations 0.38° and 0.30°.

<!-- claims C2-7, C2-8 -->

This suggests asking how much of the electronic response a single coordinate can carry. For the angle at N2, Eq. (14) gives r = 0.796 (Fig. 3e). The meaning of r is precise:
- **The harmonic statement.** If only ∠N1–N2–C3 is held at the value it takes in the full solution (+2.04°), and all other coordinates relax to minimum energy, the property change is 0.796 × ΔP, and the energy is 0.796 × ΔE_min.
- **The QM test (independent).** Exactly this clamp was applied in an independent constrained QM optimisation, with only the angle fixed and the remaining 20 internal coordinates relaxed on the QM surface. It gave Δf⁻ = 0.007885 e, 78.9 % of the target, at 0.238 kcal mol⁻¹ against a predicted 0.2405.
- **The full target through the angle alone.** The angle must instead be set to ±2.561°. The predicted cost is ΔE_min/r = 0.380 kcal mol⁻¹, for the same Δf⁻ = ±0.010 e.
  - The QM constrained optima gave Δf⁻ = +0.00987 and −0.01000 e at 0.375 and 0.385 kcal mol⁻¹, i.e. 0.987 and 1.013 of the pre-QM prediction.
  - Measured against the harmonic energy of the QM-relaxed structure itself, the ratios are 0.995 and 1.004.
  - The predicted holding force, 0.0271 E_h rad⁻¹, matched the QM values 0.0265 and 0.0276 E_h rad⁻¹.

<!-- claims C2-9 … C2-13 -->

Two contrasts sharpen this picture.
- **The second-ranked angle carries much less.** The analogous angle at N1 has r = 0.519, so the reactive-site angle is not simply the largest internal coordinate.
- **Relaxation of the rest of the ring is essential.** A 2.56° opening applied to the three angle atoms alone, with nothing relaxed, is a different object from the clamped calculation. It would cost 0.557 kcal mol⁻¹ in the harmonic model and overshoot to Δf⁻ = 0.011 e (never computed by QM).

<!-- claims C2-14, C2-15 -->

The Hessian weighting also has a quantitative energetic consequence (Fig. 3d). The minimum-norm Cartesian step along ∇f⁻ that produces the same first-order change:
- costs 1.417 times ΔE_min (0.428 kcal mol⁻¹);
- overlaps the ISR solution with cos² = 0.706 in the H metric;
- opens the reactive angle by only 1.80°.

Across 25 property cases on ten molecules, the corresponding strain ratio ranges from 1.10 to 2.24 (median 1.27). Both figures come from the harmonic model; the unweighted steps were not evaluated by QM. The ratio is an expression of the minimisation in Eq. (3), not an advantage over any optimiser that is given the same Hessian.

<!-- claims C2-16, C2-17 -->

The cross-talk on the ionization potential separates cleanly by order. The odd part of the QM response, (ΔIP₊ − ΔIP₋)/2 = −12.06 meV, equals the first-order prediction of −12.09 meV. The even part, −6.80 meV, is the second-order curvature of the IP along q*, which first-order ISR does not model (Fig. 3f).

<!-- claim C2-18 -->

These results identify the structural channel through which f⁻(N2) responds to nuclear motion. They do not establish that f⁻ governs the chemistry of this nitrogen. For the protonation selectivity of the same ring, the measured dependence on the N1–N2–C3 angle (−5.30 kJ mol⁻¹ per degree) is accounted for, within 6 %, by the cations' own angle preferences (harmonic estimate −5.63 kJ mol⁻¹ per degree). f⁻ predicted its sign but not its magnitude.

<!-- claim C2-19 -->

## A torsional response pole and a conformational branch bound local inverse prediction

Local inversion must eventually fail. The question is whether it fails in a recognisable way. The methylaminyl radical CH₃NH• shows a clean case, and it was selected for a prospective cohort before any second-order tensor was computed. The observable was the global electrophilicity²⁵ ω = μ²/2η from the energy-ordered α frontier orbitals (UKS B3LYP-D3(BJ)/aug-cc-pVDZ; 12 modes), with targets ±0.05 eV and a 2 meV certification band. Recomputed from the stored final-SCF orbital energies:

| | ΔP = −0.05 eV | ΔP = +0.05 eV |
|---|---|---|
| First order, Eq. (4) | closure 0.35 meV | closure 1.84 meV |
| Second order, Eqs. (12)–(13) | 11.41 meV | 44.23 meV |
| QM / harmonic energy, second order | 1.54 | 5.29 |

The higher-order prediction is markedly worse (Fig. 4a).

<!-- claims C3-1 … C3-3 -->

Three routine explanations are excluded by the archived data.
- **No electronic event.** The paths show no electronic event: minimum frontier spacing 0.55 eV, adjacent occupied-subspace overlap ≥ 0.9992, ⟨S²⟩ range < 10⁻³.
- **No finite-difference error.** The property Hessian K_P is stable between finite-difference scales of 0.003 and 0.006 Å (relative difference 1.7 × 10⁻³). The QM endpoint predicted from the second tensor fails by the same 11.40 and 44.26 meV.
- **No root-selection error.** An independent enumeration of the real stationary points of the surrogate finds six per target sign, matching the archived analysis to 2 × 10⁻¹². The selected solutions are the lowest-energy ones.

The failure therefore belongs to the second-order model itself.

<!-- claims C3-4 … C3-6 -->

Equation (13) locates it (Fig. 4b,c).
1. **The torsion barely moves ω at first order but is strongly curved.** The C–N torsion at 257 cm⁻¹ carries only 0.07 % of χ_P, because ω is nearly even in mirror-antisymmetric coordinates. Its curvature-to-stiffness ratio, (K_P)₁₁/k₁ = 0.21, is 4.7 times that of any other mode.
2. **It sets the nearest poles.** The torsion dominates the two tuning modes with poles closest to the origin, at λ = +2.20 and −3.92. Both are mirror-antisymmetric, with parity −1.000, and together carry 0.08 % of χ_P.
3. **The first-order solution lies beyond both.** It requires λ = ±6.83.
4. **The second-order solution is therefore pinned near the poles.** It can reach the target only within 0.7–2 % of the poles (pole margins 0.0070 and 0.0204; condition numbers of H − λK_P of 1.5 × 10⁴ and 3.9 × 10³). There the torsional amplitude diverges.
   - The resulting displacements are 2.2–2.6 times larger than the linear ones.
   - They rotate the methyl group by 30–40° along rectilinear normal coordinates, an extrapolation that also distorts covalent bonds by up to 0.30 Å.

The Taylor expansion was locally correct; it was being evaluated far outside its range.

<!-- claims C3-7 … C3-10 -->

What is the physically correct answer? Full-dimensional constrained QM minimisation was run from four starting structures for each target, and all four converged consistently. Its results differ by sign (Fig. 4d,e):
- **At −0.05 eV**, the lowest-energy constrained solution found is a different conformer: the methyl group rotated by 60.4°, a conformational change outside the local displacement envelope. Its energy, 2.705 × 10⁻³ E_h, is 42.5 % of that of the first-order ISR structure.
- **At +0.05 eV**, the solution is local and symmetric (methyl rotation 0.5°). The first-order structure lies only 11 % above it.

The second-order surrogate places a torsional global minimum at both signs, so it cannot distinguish these cases. First-order ISR closes both targets but does not find the lower conformational branch at −0.05 eV. This is consistent with the general result that an accepted ISR energy bounds the constrained minimum from above. The multistart search is local; we do not claim the rotated conformer is the global constrained minimum.

<!-- claims C3-11 … C3-13 -->

Can such failures be recognised before the displaced-geometry calculation? After the methylaminyl diagnosis, a pole/locality rule was frozen. A second-order solution is labelled unsafe if any of the following holds:
- its pole margin minᵢ|1 − λΛᵢ| is below 0.10;
- the condition number of H − λK_P exceeds 1000;
- its displacement exceeds 1.5 times the first-order displacement.

In the next prospective cohort the rule never fired, so its sensitivity remained untested. We therefore applied it, unchanged and after locking the decision criteria in a read-only record, to an independent set of 16 second-order paths from a later radical cohort:
- 6 true positives, 3 false negatives, 1 false positive and 5 true negatives;
- 1 path without a quadratic root, which is not classifiable;
- sensitivity 6/9 and specificity 5/6 (Fig. 4f).

All four failures attributed to response poles were flagged, with margins between 10⁻⁸ and 10⁻². The three missed failures were:
- two non-local or curvature-driven failures whose metrics lay just inside the thresholds (condition number 848; displacement ratio 1.16);
- one electronic-state change, which is the responsibility of a separate event check.

The diagnostic therefore recognises pole breakdown reliably but does not detect every nonlinear failure. In practice it must operate alongside structural-locality and electronic-event gates, followed by nonlinear constrained QM where it fires. With those gates in place, no failure escaped classification in the prospective radical cohorts.

<!-- claims C3-14 … C3-18 -->

## Prospective heterocycles separate transferable geometric energetics from chemical effects

The final question is whether the structural picture of the preceding sections has measurable chemical consequences in new molecules. We address it with a separate, prospectively frozen application in which **ISR enters only through the choice of coordinate and its scale, not through full inverse geometries.**

The functional target was the N2-over-N1 protonation selectivity of 1,2,4-triazines.
- **Coordinate and scale.** Equation (14) singled out ∠N1–N2–C3 as the coordinate with the largest retention, and fixed the clamp change Δc* = 2.561° required for Δf⁻ = 0.010 e.
- **Slope.** A clamp ladder on the parent molecule gave the slope of the selectivity, s_B = −5.303 kJ mol⁻¹ deg⁻¹.
- **Target scale.** τ = −6.66 kJ mol⁻¹, half the selectivity change at Δc*.
- **New compositions.** Six new triazines (T01–T06) and seven pyrimidines were frozen with their predictions before any QM. The pyrimidines are Q01–Q06 plus the matched reference Q07, which was not counted. Predictions were frozen on 2026-10-22 at 10:34; the first QM followed at 11:46.
- **Provenance of the predictions.**
  - The predicted angle changes Δc were empirical sums of increments measured on development molecules; they were not ISR solutions.
  - The predicted geometric energy term is the parent-calibrated first-order sensitivity

$$ A_{\mathrm{pred}} = s_{B}\,\Delta c $$ (15)

**This application therefore tests transfer of a parent-derived sensitivity along an ISR-selected coordinate. It is not a prospective test of full inverse-geometry prediction.**

<!-- claims H-1 … H-3 -->

The observed geometric term was obtained from same-composition counterfactuals: protonated species with the actuator clamped at the parent value. The net selectivity N decomposes exactly as

$$ N = A + C + R $$ (16)

into a geometry-associated term A, a chemistry term C and a residual R, in the spirit of distortion/interaction analysis¹⁸. These are signed reaction-energy differences. They are distinct from the positive deformation energies of Eqs. (6) and (14).

<!-- claim H-4 -->

**Geometry and transfer.**
- The empirical angle predictions held to within 0.031° for the five molecules with a prediction.
- For the three determinate prospective triazines (Fig. 5a), A_pred and the counterfactual A agreed within 2.7–4.8 %:

| | A_pred | A | error |
|---|---|---|---|
| T01 | −16.65 | −17.18 | 3.2 % |
| T02 | −7.24 | −7.59 | 4.8 % |
| T03 | −9.79 | −10.05 | 2.7 % |

(kJ mol⁻¹)

- Two development molecules behaved the same way: P5, −5.20 vs −5.30, and L21, −8.97 vs −9.33.
- In all five cases the measured slope is steeper than the parent's by 2–5 %. Adding the parent's own second-order curvature makes every one of these predictions worse, so the residual is a composition dependence of the slope, not curvature along the coordinate.

<!-- claims H-5 … H-7 -->

**Certification.** Whether the functional target was reached through geometry was decided by seven frozen clauses. They cover:
- the actuator setting reached, ρ = Δc/Δc* ≥ 0.5;
- agreement of A with A_pred;
- the net target;
- a geometric share γ = A/N ≥ 0.5;
- PBE0 consistency;
- the free-energy sign over 250–400 K;
- verified minima with replicate reproducibility.

The thresholds are operational conventions, not physical boundaries. Outcomes:

| Molecule | Outcome | Key values |
|---|---|---|
| **T01** | **passed every clause** with wide margins | N = −22.91 kJ mol⁻¹; A = −17.18, C = −5.53, R = −0.20; γ = 0.750 (PBE0: N = −23.69, γ = 0.732); ΔΔG(298 K) = −22.00, within −22.11 to −21.78 over 250–400 K; quasi-RRHO −22.13 |
| **T02** | **passed every clause for its kept conformer pair**, with thin margins | ρ = 0.533 (0.084° above threshold); γ = 0.565 (0.88 kJ mol⁻¹ inside); PBE0 γ = 0.534 |
| T03 | met the selectivity target, but chemistry-dominated: frozen verdict NOT_E1 | N = −23.37 kJ mol⁻¹; γ = 0.430. A declared boundary case: its two frozen prediction variants straddled the threshold |
| T04 | not E1 (Tier 2) | ρ = 0.474, below threshold |
| T05 (geometry control) | did not meet the target, as designed for a geometry control | — |
| T06 (chemistry control) | decomposition **indeterminate** | clamped-neutral strain −0.069 kJ mol⁻¹ against a −0.05 floor; not counted, despite A agreeing with A_pred to 3 % |

**T02 conformers.** Its two N2-protonated rotamers lie 0.58 kJ mol⁻¹ apart (electronic populations 56:44). Every cation pairing still meets the target:
- N ranges from −12.84 to −14.95 kJ mol⁻¹;
- the electronic Boltzmann value is −13.80 kJ mol⁻¹.

The geometric share was measured only for the kept pair, so the ensemble mechanism of T02 is unresolved (Fig. 5d).

<!-- claims H-8 … H-13 -->

**The pyrimidines delimit the transfer.**
- **Reference.** The pyrimidine reference passed its own gate. ISR selected a cross-ring distance rather than the ring angle at the target nitrogen, with s_B = −145.7 kJ mol⁻¹ Å⁻¹ and τ = −3.22 kJ mol⁻¹.
- **No candidate reached the target.** The closest, Q02, missed by 0.07 kJ mol⁻¹. In the alkyl members the chemistry term opposed the geometric lever (Fig. 5c).
- **Q06, the methoxy control.** It exposed a conformational artefact: the neutral rotamer window excluded the cation-relevant rotamer. A separately labelled sensitivity calculation moved its net value from +43.6 to +29.7 kJ mol⁻¹, while A stayed at −0.96 to −0.98 kJ mol⁻¹. The artefact sits entirely in the chemistry term.

**No selection advantage.** In a replay of candidate selection with certified outcomes (n = 6, descriptive):
- ISR-guided ordering reached the second certified E1 molecule after 52.6 allocated core-hours, against 48.1 for chemistry-only ordering and 38.2 for the library order;
- geometric and sensitivity heuristics took 68.8 and 72.2 core-hours (Extended Data Fig. 1).

The heterocycle study therefore shows two things. First, a parent-calibrated geometric sensitivity along an ISR-selected coordinate transfers quantitatively within one ring family. Second, two prospectively designed molecules achieved a protonation-selectivity target predominantly through that coordinate. It does not show:
- prospective inverse-geometry generation;
- transfer to a second scaffold family;
- an efficiency advantage in choosing which molecules to compute.

<!-- claims H-14 … H-17 -->
