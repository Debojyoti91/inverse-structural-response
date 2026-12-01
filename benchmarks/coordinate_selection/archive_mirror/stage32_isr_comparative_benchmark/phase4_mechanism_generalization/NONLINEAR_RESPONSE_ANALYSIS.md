# Nonlinear response analysis — first-order prediction, actual IP change, valid curvature estimates

Source: `ACROLEIN_RESPONSE_DATA.csv`, `VINYLACETYLENE_RESPONSE_DATA.csv` (columns named below). All values are VERIFIED, recomputed from Phase-III raw energies and geometries. No new QM.

## 1. What is being estimated, and when a ± construction is a curvature estimate

Along a realized displacement Δx (mass-weighted mode amplitudes q), the IP change is

ΔIP = Jᵀq + ½ qᵀW_IP q + O(q³) + (gradient-error term (J_true − J)ᵀq).

Two quantities must be kept apart:
- the **raw even part** ½(ΔIP₊ + ΔIP₋) of the two target signs;
- the **electronic residual** r = ΔIP − Jᵀq_actual, which removes whatever linear response the delivered geometry carries.

The raw even part equals the curvature only if q₋ = −q₊ exactly. If the two relaxed endpoints are not exact mirror images, part of the raw even part is a linear response to the asymmetric component of the geometry. The residual r corrects for this to first order.

Validity conditions checked from the archived geometries (VERIFIED):

| Family | Antiparallel K-cosine of q₊ and q₋ | Amplitude ratio ‖q₋‖/‖q₊‖ | Half-point projection / endpoint | Assessment |
|---|---:|---:|---:|---|
| Acrolein C1···C3 (ISR) | 0.9871 | 1.0048 | 0.4991 / 0.5003 | nearly symmetric; small asymmetric component → use residual |
| Acrolein C2–C3 (gradient) | 0.99976 | 1.00028 | 0.49996 / 0.50003 | symmetric |
| Acrolein C3=O4 | 0.99974 | 0.9995 | 0.4999 / 0.5001 | symmetric |
| Acrolein C1···O4 | 0.99611 | 1.0004 | 0.4999 / 0.4999 | symmetric |
| Vinylacetylene C1=C2 (ISR) | 0.999996 | 0.999995 | 0.5000 | symmetric |
| Vinylacetylene C2–C3 (gradient) | 0.999992 | 1.000006 | 0.5000 | symmetric |
| Vinylacetylene C3≡C4 | 0.999996 | 0.99991 | 0.5000 | symmetric |
| Vinylacetylene C1···C3 | 0.97905 | 1.0115 | 0.4990 / 0.5004 | least symmetric; large sign-even *structural* component |

The half-point geometries are exact Cartesian midpoints (R0 + R_end)/2 and project onto q_end/2 to ≤10⁻³. They therefore give a second point on each straight chord.

## 2. Four estimators of the quadratic coefficient b = ½ΔxᵀW_IPΔx

1. **Endpoint even residual:** ½(r₊ + r₋), valid when the pair is antiparallel and of equal amplitude.
2. **Half-point even residual × 4:** quadratic scaling at s = ½.
3. **Per-sign chord fit:** r(s) = b s² + c s³ through s = ½ and 1 for each sign, giving b = 8r(½) − r(1) and c = 2r(1) − 8r(½). This uses one sign only and needs no symmetry.
4. **4-point line fit:** r(s) = a s + b s² + c s³ + e s⁴ through both signs' half and endpoint (s = 1, ½, −λ, −λ/2). It also estimates an effective linear-gradient error a. Condition number 11.3–11.4.

| Family | ① endpoint even | ② 4×half even | ③ chord b (−/+) | ④ fit b | ④ fit a (gradient error) | ④ fit c (cubic) | Raw ΔIP even | Linear-model (structural) even |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| A C1···C3 (ISR) | **−0.534** | −0.530 | −0.490 / −0.562 | −0.533 | −0.011 | +0.148 | +0.312 | +0.846 |
| A C2–C3 (gradient) | **−4.445** | −4.450 | −4.512 / −4.400 | −4.452 | +0.019 | −0.060 | −4.230 | +0.215 |
| A C3=O4 | −19.023 | −19.104 | −19.045 / −19.326 | −19.146 | −0.891 | −0.835 | −18.221 | +0.802 |
| A C1···O4 | −7.095 | −7.086 | −7.134 / −7.021 | −7.109 | +0.671 | +0.672 | −6.348 | +0.747 |
| V C1=C2 (ISR) | +0.011 | +0.011 | +0.011 / +0.011 | +0.011 | −0.001 | −0.001 | +0.004 | −0.007 |
| V C2–C3 (gradient) | −0.212 | −0.212 | −0.212 / −0.212 | −0.212 | −0.002 | −0.002 | −0.242 | −0.031 |
| V C3≡C4 | −0.035 | −0.035 | −0.034 / −0.035 | −0.035 | −0.002 | −0.002 | −0.073 | −0.038 |
| V C1···C3 | −7.890 | −7.887 | −7.781 / −7.986 | −7.963 | −0.003 | +0.084 | −1.402 | +6.488 |

All values in meV. Figure P4-2 plots the four estimators.

**Recovery of the reported numbers.**
- The −4.2 meV figure reported for C2–C3 is the *raw* ΔIP even part (−4.230). The electronic curvature estimate is **−4.45 ± 0.06 meV** (range of the four estimators). The two differ by the +0.215 meV linear response of the slightly asymmetric delivered geometries. Both numbers are recovered.
- The +0.3 meV figure reported for C1···C3 is also the raw even part (+0.312). It is the sum of a **+0.85 meV structural (linear) term** and a **−0.53 ± 0.04 meV electronic curvature**. Both components are well inside the 2 meV tolerance, and the conclusion (small nonlinearity) is unchanged. But the Phase-III description "nonlinear correction +0.3 meV" mixed the two components; −0.53 meV is the valid curvature estimate.
- Cubic terms are ≤0.15 meV for the two frozen acrolein selections. The effective linear-gradient error is ≤0.02 meV for both. The archived analytic J is therefore accurate along these directions, even though no FD IP gradient was archived.
- For C3=O4 and C1···O4 the fitted a and c are 0.7–0.9 meV, so the line-fit assumptions are less exact. Their curvatures are still determined to about ±0.3 meV.
- In vinylacetylene C1···C3 (control), the target was attained only through cancellation of a +6.5 meV sign-even **structural** response and a −7.9 meV electronic curvature. This success is not evidence of model linearity.

## 3. Curvature per unit strain (ρ) and the strain/curvature decomposition

Define ρ = b / E_harm(q_actual), with both in eV: the directional Rayleigh quotient of the property-curvature/stiffness pencil, ρ = ½qᵀWq / ½qᵀKq. Then |b| = |ρ|·E exactly.

| Family | E_harm at realized geometry (meV) | ρ (−/+) | \|b\| (meV) |
|---|---:|---|---:|
| A C1···C3 (ISR) | 16.4 / 16.2 | −0.030 / −0.035 | 0.53 |
| A C2–C3 (gradient) | 20.4 / 20.4 | −0.221 / −0.215 | 4.45 |
| A C3=O4 | 83.9 / 84.0 | −0.227 / −0.230 | 19.0 |
| A C1···O4 | 61.6 / 61.6 | −0.116 / −0.114 | 7.1 |
| V C1=C2 (ISR) | 2.62 / 2.62 | +0.004 / +0.004 | 0.011 |
| V C2–C3 (gradient) | 3.81 / 3.81 | −0.056 / −0.056 | 0.21 |
| V C3≡C4 | 6.66 / 6.66 | −0.005 / −0.005 | 0.035 |
| V C1···C3 | 23.3 / 22.7 | −0.335 / −0.351 | 7.9 |

**Acrolein, ISR vs gradient:** |b| ratio 8.4 = E ratio 1.25 × |ρ| ratio 6.8. ln(1.25)/ln(8.4) = 0.11, so strain accounts for about 11% of the contrast on a log scale and curvature direction for about 89%.

**Vinylacetylene, ISR vs gradient:** |b| ratio 19 = E ratio 1.46 × |ρ| ratio 13. Both terms are far below tolerance, so the contrast has no primary consequence.

Within each molecule the ISR choice has the smallest |ρ| of the four candidates (2/2 molecules), and Spearman(|ρ|, retention) = −0.8 in both (n = 4 each). This is a suggestive post hoc pattern. It is tested against archived data in `PHYSICAL_HYPOTHESIS_MATRIX.md` §H-F and does **not** replicate in 16 archived radicals (ω property, model level).

## 4. What theory guarantees (established mathematics)

For any symmetric W and positive-definite K, the Rayleigh–Ritz bound gives |½qᵀWq| ≤ Λ_max · ½qᵀKq, with Λ_max = max|eig(K^{-1/2}WK^{-1/2})| (the generalized eigenproblem Wv = ΛKv, the same pencil as the manuscript's ISR-2 poles). For a single-coordinate clamp with target d:

|second-order error| / |d| ≤ Λ_max · E_b / |d| = Λ_max · |d| / (2χ r_b).

So compliance selection (maximizing r_b) **minimizes the worst-case second-order target error over all W with a given Λ_max**. This is the only rigorous link between low compliance-weighted strain and response linearity. It is a bound, not a prediction:
- In acrolein, Λ_max ≥ 0.23 (the largest observed |ρ|, C3=O4). The bound therefore allows up to 0.23 × 16.3 = 3.7 meV of second-order error for the ISR actuator, which exceeds the 2 meV tolerance. The bound cannot guarantee the observed success. The actual value (0.53 meV) is 7× below it because ρ along C1···C3 happens to be small.
- Among competitive candidates (within a factor 2 of the minimum strain), the bound changes by at most 2×, while measured |ρ| varies 6.8× (acrolein) and up to 88× (radicals, model level). The bound is therefore weakly informative where selection decisions are actually made.

## 5. Conclusions

1. VERIFIED: the acrolein selector difference is a second-order electronic-response difference, recovered with four consistent estimators. It is not a delivery, numerical or state effect.
2. VERIFIED: it is dominated by direction-specific curvature per strain (ρ), which first-order ISR does not contain.
3. Established math: compliance selection minimizes a worst-case bound on second-order error. That bound is loose and does not explain the observed success.
4. Testing curvature directly needs W_IP (an IP Hessian or Hessian–vector products), i.e. additional derivatives (`COMPUTATIONAL_BUDGET.md`).
