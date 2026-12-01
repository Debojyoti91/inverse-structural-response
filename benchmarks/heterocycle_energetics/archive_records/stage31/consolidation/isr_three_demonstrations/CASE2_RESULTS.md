# Case 2 — Collective nuclear response and mechanism (1,2,4-triazine, f⁻(N2))

Written 2026-10-26.
- **Zero QM.** Script: `analysis/a2_case2.py`. Results: `results/case2.json`, `results/mode_characters.csv`. Table: `CASE2_NUMERICAL_DATA.csv`. Figure: `figures/Figure2_triazine_mechanism.{pdf,png}`. Mode assignments: `MODE_CHARACTER_ANALYSIS.md`.
- **Established theory.** The modal decomposition below is constrained compliance theory applied inversely: relaxed compliance K⁻¹ (Brandhorst & Grunenberg 2008), the cos²-in-K⁻¹-metric retention of a clamped coordinate, and the Pulay–Fogarasi potential-energy distribution. Nothing here is a new theorem. The empirical content is that the archived QM data confirm these closed-form statements quantitatively.

## 1. The 21-mode response, reconstructed (all VERIFIED)

ISR-1 for Δ = +0.010 e. Units: K in Eh bohr⁻² amu⁻¹, J in e bohr⁻¹ amu^-½, Q in bohr amu^½.

| Quantity | Formula | Value |
|---|---|---|
| Hessian eigenvalues | K_i (21 vibrational) | 0.003865 … 0.38896 (319.6–3205.9 cm⁻¹), all positive |
| Modal gradient projections | J_i = N_iᵀ∇f⁻ | \|J_i\| = 0.00246–0.0453 (in-plane); ≤ 1.8×10⁻¹¹ (out-of-plane) |
| Mode-resolved compliance | c_i = J_i²/K_i | per-mode table in `source_data/fig2_modes.csv` |
| Total compliance | κ = Σc_i | 0.103774 e² Eh⁻¹ |
| Modal displacement | Q_i = (Δ/κ)·J_i/K_i | stored Q reproduced to 2.8×10⁻¹⁷ |
| Harmonic deformation energy | ΔE = ½ΣK_iQ_i² = Δ²/2κ | 0.30234 kcal mol⁻¹ (0.51 k_BT at 298 K); QM 0.30229 |
| Energy partition | E_i/ΔE = c_i/κ (identity of the harmonic minimum-norm solution) | equals the stored Stage-23 energy shares |

**Leading modes**, ranked by compliance share (characters from the PED, `MODE_CHARACTER_ANALYSIS.md`):

| Mode | ν (cm⁻¹) | c_i/κ | Cumulative | Character (PED ≥ 50 %) | Contribution to Δθ(N1–N2–C3) |
|---|---|---|---|---|---|
| 3 | 634.9 | 0.2868 | 0.287 | in-plane ring deformation (def asym 84 %) | +0.651° |
| 18 | 1600.7 | 0.2036 | 0.490 | ring bond stretching (ring stretch 67 %, C–H bend 25 %) | +0.125° |
| 10 | 1068.9 | 0.1396 | 0.630 | in-plane ring deformation (def trig 64 %, ring stretch 32 %) | +0.382° |
| 9 | 1024.0 | 0.1119 | 0.742 | ring bond stretching (90 %; breathing index 0.67) | +0.168° |
| 11 | 1102.6 | 0.0864 | 0.828 | ring bond stretching (66 %) + C–H bend (32 %) | +0.181° |
| 4 | 727.4 | 0.0721 | 0.900 | in-plane ring deformation (def asym′ 88 %) | +0.301° |

**Six in-plane modes carry 90.0 % of the compliance** (cumulative 0.9003 after the sixth). VERIFIED.

## 2. Symmetry: exact zeros vs small numbers

R0 is planar (maximum out-of-plane coordinate 0 Å), so every normal mode has a definite parity under reflection in the molecular plane. The parity was computed as the mass-weighted overlap of each mode with its reflection and equals ±1 to 1.8×10⁻¹⁵.

| | Out-of-plane (parity −1) | In-plane (parity +1) |
|---|---|---|
| Modes | 1, 2, 5, 6, 7, 8 (319.6, 385.4, 793.6, 860.2, 991.2, 1015.1 cm⁻¹) | the other 15 |
| \|J_i\| | ≤ 1.8×10⁻¹¹ | ≥ 2.46×10⁻³ (smallest: mode 19, 3176 cm⁻¹) |
| Compliance share | total 1.0×10⁻¹⁹ | smallest 2.1×10⁻⁴ |
| Cartesian gradient component normal to the plane | exactly 0 (max \|g·n\| = 0.0 e bohr⁻¹; in-plane max 0.165) | — |

**Classification.**
- **Symmetry-enforced zeros.** f⁻ is invariant under reflection in the molecular plane, so its first derivative along any antisymmetric displacement vanishes at the planar minimum. In the archive this is exact in the Cartesian gradient: the ±h displaced points along z are mirror images and give identical charges. In mode space it survives as 10⁻¹¹ from projection round-off. That is 10⁸ times below the smallest in-plane coupling, and 10⁵ below the finite-difference resolution of an 8-decimal charge at a 0.003 Å step (≈ 2.6×10⁻⁶ in mode units).
- **Small but real.** The C–H stretch modes (19–21) carry 0.02–0.3 % of the compliance through genuinely non-zero in-plane gradients. They are small, not symmetry zeros.

## 3. The actual Cartesian displacement

Δ = +0.010 e; the geometry is r0 + N·Q, the one the QM endpoint used, matching to 5×10⁻¹³ Å.

| Internal coordinate | Change (finite) |
|---|---|
| ∠C6–N1–N2 (vertex N1) | −1.699° |
| **∠N1–N2–C3 (vertex N2, reactive atom)** | **+2.046°** (linearised +2.038°) |
| ∠N2–C3–N4 | −0.744° |
| ∠C3–N4–C5 | −0.546° |
| ∠N4–C5–C6 | +0.513° |
| ∠C5–C6–N1 | +0.430° |
| ring bonds | −0.0061 (N1–N2), −0.0047 (N2–C3), +0.0009, +0.0044, −0.0052, +0.0063 Å |
| C–H bonds | ≤ 0.0014 Å |
| largest atomic displacements | N2 0.0187 Å, N1 0.0132 Å, H8 0.0082 Å, N4 0.0072 Å |

The reported 2.04° opening is VERIFIED: linear sum of the 21 modal contributions 2.0378°, finite-geometry angle 2.0464° (+) and −2.0288° (−).

**Physical picture.** The response is an in-plane counter-rotation of the two adjacent ring nitrogens. The angle opens at N2 and closes at N1 (−1.70°). Small ring-bond changes (≤ 0.006 Å) and in-plane C–H bends accompany it, and nothing moves out of plane. The angular part is carried mainly by the asymmetric ring deformation (mode 3, 635 cm⁻¹, contributing 0.65° of the 2.04°) and the trigonal deformation (mode 10). The bond-length part comes from the ring stretches (modes 18, 9, 11).

## 4. The 79.6 % retention, resolved exactly

| Question | Answer (VERIFIED) |
|---|---|
| What was constrained? | Only the valence angle N1–N2–C3. In the QM calculation, a geomeTRIC `$set angle 1 2 3` constraint at the target value (Stage 25, `s25_qm.demo`) |
| What remained free? | All other 20 internal degrees of freedom. QM: optimised on the B3LYP-D3(BJ)/aug-cc-pVDZ surface from R0 (11–12 optimiser steps). Harmonic model: relaxed to the minimum of ½QᵀKQ at fixed angle |
| Reference response | the full ISR-1 property change at that angle: Δ = 0.010 e (the target) |
| Constrained response | angle held at its ISR-1 value (+2.0378°), rest relaxed. Harmonic: r·Δ = 0.0079558 e. QM: **0.0078852 e** (raw Multiwfn) |
| What 79.6 % is | the harmonic fraction of the **prescribed property change** retained by the one-coordinate clamp: r = (uᵀK⁻¹J)²/[(uᵀK⁻¹u)(JᵀK⁻¹J)] = 0.795581 (recomputed; screen 0.795581). The same number is (i) the cos² between J and the angle gradient u in the K⁻¹ metric, (ii) the ratio of the compliance available on the clamped manifold to the full compliance (0.082560 / 0.103774), and (iii) the ratio of the harmonic energies at the clamp, r·ΔE_ISR. It is not a QM ratio and not a fraction of the energy budget |
| QM counterpart | 0.0078852 / 0.010 = **78.9 %** of the target; 78.4 % of the QM ISR-1 response (0.010055 e); QM / harmonic 0.991 |
| Energy at the ISR-1-value clamp | harmonic r·ΔE_ISR = 0.2405 kcal mol⁻¹; QM 0.2380 kcal mol⁻¹ |

## 5. The 0.38 vs 0.30 kcal mol⁻¹ comparison, resolved exactly

| Route | Target | Energy definition | Harmonic | QM | QM Δf⁻ |
|---|---|---|---|---|---|
| Full 21-mode ISR-1 | ±0.010 e | min ½QᵀKQ subject to J·Q = Δ; QM = single point at the predicted, unrelaxed geometry | 0.3023 | 0.3023 (+), 0.3022 (−) | +0.010055 / −0.009843 |
| Angle clamped at the full-target value ±2.5614°, rest relaxed | ±0.010 e | min ½QᵀKQ on the clamped manifold = ΔE_ISR/r; QM = constrained optimum on the QM surface | **0.3800** | **0.3750 (+), 0.3848 (−)** | +0.009872 / −0.010004 |
| Angle moved by 2.5614° with **nothing** relaxed | not a target route | ½qᵀKq of the minimum-norm Cartesian angle displacement (only N1, N2, C3 move) | 0.557 (model only) | never computed | 0.0110 (model) |

- **Same target, comparable energy definitions.** The first two rows share the target (±0.010 e) and both report positive deformation energies above E(R0) at the same level of theory. The harmonic values differ by exactly 1/r = 1.2569 because the clamped manifold is a one-dimensional subset of displacement space.
- **The QM procedures differ.** The ISR-1 value is a single point at a predicted geometry. The actuator value is a QM constrained optimum. Ratios:
  - against the pre-QM prediction 0.3800: 0.987 and 1.013 (VERIFIED);
  - the Stage-25 **certification** ratios 0.995 and 1.004 instead divide by ½qᵀKq of the **realised** structure (q = Eckart mode projection of the QM-relaxed geometry; 0.3771 and 0.3832 kcal mol⁻¹). Rebuilt here as 0.99456 and 1.00425, against records 0.99457 and 1.00424 (VERIFIED).
- **The angle-clamped calculation is not an angle-only displacement.** The third row shows why relaxation matters. Opening the angle without letting the ring respond costs 47 % more energy (0.557 vs 0.380) and gives a different property change (0.0110 e). It is a harmonic illustration only.
- **Constraint force.** QM 0.02653 (+) and 0.02763 (−) Eh rad⁻¹, against the harmonic prediction 0.02709 Eh rad⁻¹ (record values in `demo.json`, VERIFIED).

## 6. Why the Hessian-weighted solution differs from an unweighted gradient step

ISR-1 sets Q_i ∝ J_i/K_i: each mode is weighted by its compliance 1/K_i. A minimum-norm step along the property gradient (Cartesian metric, within the vibrational subspace) sets q ∝ (NᵀN)⁻¹J, with no stiffness weighting. For the same first-order Δf⁻ = +0.010 e:

| | ISR-1 | Unweighted gradient step |
|---|---|---|
| Harmonic energy | 0.3023 kcal mol⁻¹ | 0.4285 kcal mol⁻¹ (**1.417×**, = Stage-31 M4 record) |
| K-metric cos² with ISR-1 | 1 | 0.706 (= 1/1.417) |
| ∠N1–N2–C3 opening | 2.04° | 1.80° |
| Mass-weighted variant | — | 1.587× |

The unweighted step spends more of its displacement on stiff coordinates (ring-bond stretches and C–H motions near the steepest gradient). The Hessian-weighted solution moves along soft collective ring deformations instead: 45 % of the compliance is ring-angle deformation, against 42 % ring stretch (§1 and `MODE_CHARACTER_ANALYSIS.md`).

This is the Cauchy–Schwarz minimality of the K⁻¹-metric solution. It is a harmonic-model statement; the unweighted step was never evaluated by QM.

## 7. What governs the electronic response

**Supported by the archive.**
1. Only in-plane motions can change f⁻(N2) at first order. This is symmetry, and it is exact.
2. The compliance is dominated by soft, delocalised in-plane ring deformations (45 %) and ring stretches (42 %), with in-plane C–H bending at 12 %, and C–H stretching (0.4 %) and out-of-plane motion (0) negligible.
3. These motions combine into one chemically local coordinate, the ring angle at the reactive nitrogen. That angle alone carries 79.6 % of the response (QM 78.9 %). The next single coordinate, the angle at the neighbouring N1, carries 51.9 %.
4. The energetic price is closed-form and QM-confirmed within 1.3 %: Δ²/2κ, or Δ²/(2rκ) when only the angle is held.

**Not supported (preserved from Stage 27).** The f⁻ inverse response does not quantitatively explain the triazine's N2/N1 protonation selectivity. Stage 27 found the ladder slope (−5.30 kJ mol⁻¹ deg⁻¹) is reproduced by the cations' own angle preferences (harmonic −5.63). The f⁻ descriptor gave the sign, not the magnitude (SOURCE-REPORTED).

**Energy bookkeeping.** All energies in this case are positive harmonic or QM deformation energies of the neutral molecule above E(R0). They must not share an axis with the signed protonation-energy differences of Stage 27 (Δδ = −13.31 / +13.86 kJ mol⁻¹ at ±2.561°), or with the Stage-31 A/C/R decomposition terms.

## 8. Limitations

- The PED uses the diagonal of F in a 21-coordinate natural internal set (cond(A) = 6.5). The diagonal captures 0.87–1.75 of each mode's force constant, so off-diagonal coupling is substantial for some modes. Category shares are robust in ranking; individual percentages are approximate.
- Mode characters describe the R0 harmonic modes. The response amplitude is small (0.019 Å), so the harmonic description is adequate here (energy ratio 0.9998).
- Retention and the actuator energy are confirmed by QM for one coordinate in one molecule (plus acrylonitrile in Stage 25, not reanalysed here).
