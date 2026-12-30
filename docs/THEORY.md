# Theory of inverse structural response (ISR)

This page summarises the relations implemented in `src/isr`. Derivations are in Supplementary
Section S1 of the manuscript. Notation follows the manuscript: `H` is the energy Hessian on the
active vibrational subspace (`K` when it is diagonal in normal modes), `g` is the gradient of an
electronic property `P` (`J` or `b` in mode coordinates), and `W` is the property Hessian.

## Domain of validity

ISR is a **local** construction around a verified minimum `R0` of the Born–Oppenheimer energy for
one specified electronic state. It requires:

- translations and rotations projected out, so that `H` is **positive definite** on the active subspace;
- a differentiable observable `P` evaluated on the *same* electronic-state branch along the displacement;
- harmonic energetics and a linear (first-order) or quadratic (second-order) property expansion.

Satisfying an expanded constraint is not the same as reaching the target in an independent QM
calculation, and neither guarantees a physically realisable constrained structure (Fig. 1c). The
manuscript tests the second of these separately at every predicted geometry.

## First-order scalar inverse map (Eqs. (3)–(5))

Minimise `E(q) = ½ qᵀHq` subject to `gᵀq = ΔP`:

```
χ      = gᵀ H⁻¹ g                     property-specific compliance  (property² / energy)
q*     = H⁻¹ g ΔP / χ                 minimum-energy displacement
ΔE_min = (ΔP)² / (2χ)                 harmonic energetic cost
λ      = ΔP / χ                       Lagrange multiplier (conjugate source)
```

Because `H` is positive definite, `q*` is the unique global minimum of the quadratic model on the
linear constraint surface. This is the equality-constrained quadratic minimum of numerical
optimisation and the Hessian-weighted (relaxed) compliance of Brandhorst and Grunenberg.

**Conjugate-source correspondence.** A formal source `λ` coupled to `P` gives `q = λ H⁻¹g` and
`ΔP = λχ`. Eliminating `λ` returns `q*`. For a dipole component, `λ` is a physical field and `χ` is
the nuclear-relaxation response. For a general descriptor (e.g. a condensed Fukui function), `λ` is a
mathematical device, not a laboratory field.

**Mode decomposition (Eq. (6)).** In mass-orthonormal normal modes, `χ = Σᵢ Jᵢ²/Kᵢ`. Each mode carries
the share `(Jᵢ²/Kᵢ)/χ` of both the compliance and the deformation energy, so a mode contributes
according to its electronic coupling *and* its stiffness. `isr.mode_compliance_shares`.

**Symmetry selection rule.** If a point-group operation leaves `R0`, the observable and the
electronic-state branch invariant, the first-order coupling `Jᵢ` of every antisymmetric mode
vanishes. `q*` then lies in the symmetric subspace. This is an exact first-order result, not an
imposed exclusion. Higher-order terms may still contain products of antisymmetric displacements.
`isr.symmetry_parity`, `isr.symmetry_restricted_response`.

## Structural constraints and relaxed-coordinate compliance (Eq. (7))

**Linear displacement constraints** `Cq = 0` (fixed atoms, linearised bond lengths) are solved
exactly in the null space `N` of `C`:
`χ_C = (Nᵀg)ᵀ (NᵀHN)⁻¹ (Nᵀg) ≤ χ`. Constraints can only reduce compliance, so the same target
costs more. `isr.constrained_response`.

**Single-coordinate clamp.** For an internal coordinate `c` with gradient row `u`, let
`a = uᵀH⁻¹u`, `b = uᵀH⁻¹g`, and

```
r = b² / (a χ)                        retention (metric overlap, 0 ≤ r ≤ 1)
```

- Clamping `c` at its value in the full ISR response, `bΔP/χ`, and relaxing all other coordinates
  retains the fraction `r` of the target.
- Reaching the full target through the relaxed clamp requires `c = ΔP a/b` and costs `ΔE_min / r`.
- At equal deformation energy the property response is `√r` of the full response.

`isr.coordinate_retention`. An *angle-clamped* calculation (all other coordinates relax) differs
from an *angle-only* displacement (nothing relaxes). The manuscript evaluates the latter only in
the harmonic model.

## Multiple properties and selective control (Eqs. (14)–(16))

For gradient matrix `G = [g₁ … g_m]` and request vector `ΔP`:

```
X      = Gᵀ H⁻¹ G                     compliance matrix (Gram matrix in the H⁻¹ metric)
q*     = H⁻¹ G X⁻¹ ΔP
ΔE_min = ½ ΔPᵀ X⁻¹ ΔP
```

Changing `P₁` while holding `P₂` at its reference value raises the single-property cost by
`1/(1 − cos²θ)`, where `cos θ = X₁₂ / √(X₁₁X₂₂)`. Near-collinear gradients make independent control
expensive. At exact rank deficiency only target vectors in the range of `X` are reachable. Such
requests are solved in the range of `X`; incompatible requests raise `UncontrollableTargetError`.
`isr.multi_property_response`, `isr.selective_cost_factor`.

The manuscript's paired-property endpoint tests change one property while holding a second at its
reference value (Supplementary Section S17). They validate *selective control* endpoints. They do
not validate arbitrary nonzero target vectors or the full energy law quantitatively.

## Second-order response, poles and stationary roots (Eqs. (8)–(11))

With `ΔP(q) = bᵀq + ½ qᵀWq`, stationary points of `½ qᵀKq` on the constraint satisfy
`(K − λW) q = λ b`. In the generalised eigenbasis `W vᵢ = Λᵢ K vᵢ` (`vᵢᵀK vᵢ = 1`), with `c = Vᵀb`:

```
q(λ) = V [ λ c / (1 − λΛ) ]
F(λ) = Σ cᵢ² λ/(1 − λΛᵢ) + ½ Σ Λᵢ [cᵢ λ/(1 − λΛᵢ)]² − ΔP = 0
poles at λ = 1/Λᵢ
```

`isr.second_order_analysis` reproduces the archived algorithm. It brackets every real root on
40,001 points in each interval between consecutive poles and in both outer intervals, refines each
root by Brent's method, and classifies it by the inertia of `K − λW` on the constraint's tangent
space (Morse index 0 = constrained local minimum). The production root is the lowest-harmonic-energy
real root on the *principal branch*, the pole-free interval containing `λ = 0` (Methods 4.4).

A mode with negligible first-order compliance can still create a nearby pole through a large
curvature-to-stiffness ratio. This is the methylaminyl torsion (Fig. 4). At a singular multiplier
the inverse expression alone is insufficient: stationary solutions then need a compatible
right-hand side and a separate null-space analysis. The package reports such roots with small pole
margins and large condition numbers but does not construct null-space solutions.

**Second-order error bound (Eq. (11)).** By Rayleigh–Ritz, `|½ qᵀWq| ≤ max|Λ| · ½ qᵀKq`. The bound
depends on the full generalised curvature spectrum; directional curvatures for a few clamps do not
give its global value. `isr.second_order.quadratic_term_bound`.

**Pole/locality diagnostic (Methods 4.8).** A second-order root is flagged unsafe if the pole margin
`min|1 − λΛᵢ|` is below 0.10, `cond(K − λW)` exceeds 1,000, or `|q₂|/|q₁|` exceeds 1.5. The rule
was predefined and applied unchanged to an independent cohort (TP 6, FN 3, FP 1, TN 5, plus one
path with no quadratic root). It is a mechanism-specific warning, not a universal classifier.
`isr.pole_locality_rule`.

## Classical harmonic fluctuation–response identities

In one classical harmonic basin on a fixed electronic-state surface, the canonical density is
Gaussian with covariance `Σ = k_B T H⁻¹`. For the linearised observable `δP = gᵀq`:

```
Var(P)              = k_B T χ
E[q | δP = ΔP]      = Σ g ΔP / (gᵀΣg) = q*
ΔA(ΔP)              = −k_B T ln[p(ΔP)/p(0)] = k_B T (ΔP)² / [2 Var(P)] = (ΔP)²/(2χ)
```

So the minimum-energy inverse displacement is the most probable (conditional-mean) thermal
fluctuation producing the same property change. Its harmonic cost equals the relative fluctuation
free energy of the observable.

These are **analytical consequences** of the harmonic model, verified in `tests/test_fluctuation.py`
by exact algebra and by Monte Carlo sampling of the model Gaussian. They exclude anharmonicity,
other basins and conformers, electronic-state changes, nuclear quantum effects, and direct
electronic response to external perturbations. **No molecular-dynamics or ensemble variance was
computed in the manuscript studies**, and none is reported here. A proposed extension using
machine-learned polarisable potentials (MACE-POLAR) is a future direction, not completed work.

## Directional expansion (KSI Wu–Boxer benchmark)

For a prescribed one-coordinate translation `s`, `ΔF(s) = k s + ½ k₂ s²` (ISR-1 uses `k` only;
ISR-2 adds `k₂`). The derivatives are central differences of independently evaluated fields (a
Richardson combination of two steps for `k`). They are fixed before the endpoint evaluations and
never fitted to them. `isr.directional`.

## v2 additions (Science manuscript)

### Energy-metric overlap and selectivity (Eqs. 2–4)

For gradients `a`, `b` on the allowed subspace, `c(a,b) = aᵀH⁻¹b / √(χ_a χ_b)`. Driving `a` through a single
restrained coordinate with gradient `b` costs `ΔE*/r` with retention `r = c²` (Eq. 3). Changing `a` by `d`
while holding `b` fixed costs `ΔE_{A|B} = ΔE_A / (1 − c²)` (Eq. 4): the selectivity penalty `Π`. The
residual gradient `a − (aᵀH⁻¹b / χ_b) b` is H⁻¹-orthogonal to `b`; its susceptibility is `χ_a(1 − c²)`.
Signed mode contributions to the cross term are `J_a,k J_b,k / K_k` and sum to `aᵀH⁻¹b`.

### Gradient transfer (Eq. 5)

The least-strain displacement for target `a` changes `b` by `c(a,b)·√(χ_b/χ_a)` per unit of `a`. Cartesian
alignment of `a` and `b` does not imply energy-metric alignment (KSI: Cartesian cosine 0.978, energy-metric
cosine 0.638).

### Constrained stationary points

At a constrained DFT endpoint with constraint Jacobian `A` (rows: gap and IP gradients), the projected
Lagrangian Hessian is `B = Zᵀ(H_E − λ_gap H_G − λ_IP H_I)Z` with `Z` an orthonormal basis of `ker A`.
The endpoint is a local minimum if `λ_min(B) > 3u`, a saddle if `λ_min(B) < −3u`, otherwise unresolved;
`u` is the archived curvature resolution `max(step spread, |assembled − direct|, |vᵀ(H_E − H_E^val)v|,
‖asym‖₂ bound, 2e-5 Eh/bohr²)`. At a saddle the observed strain ratio is an upper bound on the minimum.

### Matrix-free solution

`H⁻¹g` is obtained by conjugate gradients with Hessian–vector products from central differences of the
energy gradient (`Hv ≈ [∇E(x+hv) − ∇E(x−hv)]/2h`, archived `h = 0.005` bohr). The direction is then normalised
to the target (Eq. S7) and closed against the full property by a secant loop (at most four closures).
The residual `ρ = Hu − g` is reported as the force imbalance of the normalised step.

### Vibronic analysis of a vertical ionisation (Table 2)

With mass-weighted normal modes `L`, curvatures `K_k` and IP gradient `g`, `J = Lᵀ(g/√m)`,
`λ_k = J_k²/(2K_k)`, `S_k = λ_k/ħω_k`; the 0 K band is the product of independent Poisson progressions in `S_k`.

