# Mode-character analysis: 1,2,4-triazine R0 normal modes (Case 2)

Written 2026-10-26.
- **Zero QM.** Inputs: the archived Stage-23 normal modes N (27×21), K, R0 geometry and masses (`stage23/setup/triazine124/system.npz`). Code: `analysis/a2_case2.py` (`natural_internals`, `ped`, `mode_character`). Output: `results/mode_characters.csv`, `results/case2.json`.
- **Rule.** A character is assigned only from the structural evidence below, never from frequency alone.

## 1. Evidence used for every mode

1. **Plane parity.** The mass-weighted overlap of the mode with its reflection through the best-fit molecular plane. R0 is exactly planar. Parities are ±1 to 1.8×10⁻¹⁵.
2. **Potential-energy distribution (PED)**, Pulay–Fogarasi form.
   - **Coordinate set.** A complete, non-redundant set of 21 natural internal coordinates for a planar six-membered ring (Fogarasi & Pulay, *JACS* 1992, 114, 8191):
     - 6 ring-bond stretches;
     - 3 ring deformations: trigonal, asymmetric and asymmetric′;
     - 3 C–H stretches;
     - 3 C–H in-plane bends, β = (∠H–C–X₁ − ∠H–C–X₂)/√2;
     - 3 C–H out-of-plane wags;
     - 3 ring torsions: trigonal, asymmetric and asymmetric′.
   - **Transformation.** A = ∂S/∂Q by central differences (ε = 10⁻⁵ Å); A is invertible, cond(A) = 6.5.
   - **Force constants.** F = A⁻ᵀ·diag(K)·A⁻¹.
   - **PED formula.** PED_jk = F_jj·A_jk² / Σ_j F_jj·A_jk².
3. **Kinetic share per atom.** m_a·|N_k,a|², which sums to 1 for each mode because NᵀMN = I.
4. **Breathing index.** 6·(mean Δr_ring)² / Σ Δr_ring². It is 1 for a uniform, in-phase expansion of all six ring bonds.
5. **Ring-angle and ring-bond changes per unit Q.** In `results/mode_characters.csv`.

## 2. Classification rule (applied identically to all 21 modes)

- **Out-of-plane:** parity −1. Subtype "ring torsion" if the torsion PED ≥ 0.5, else "C–H wag".
- **Otherwise:** the PED category with ≥ 50 % names the mode.
  - ring stretch → "ring breathing" if the breathing index ≥ 0.8, else "ring bond stretching";
  - ring deformation → "in-plane ring deformation (angle bending)";
  - C–H stretch → "C–H stretch";
  - C–H in-plane bend → "in-plane C–H bend".
- **If no category reaches 50 %:** "mixed" with the two leading categories. No mode needed this label.

A geometric, length-weighted classification was tried first and **rejected**: it assigned the 1601 cm⁻¹ mode as a C–H rock although only 13 % of its kinetic energy is on hydrogen. The reason is that geometric amplitudes ignore force constants. The PED weights each coordinate by its force constant and is the established method.

## 3. Results (all 21 modes; VERIFIED from archived eigenvectors)

| Mode | ν (cm⁻¹) | Parity | Compliance share | PED: ring str. / ring def. / C–H str. / C–H bend / oop | Leading PED terms | H kinetic share | Breathing index | Class | diag-F capture |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 319.6 | -1 | 0.0000 | 0.00 / 0.00 / 0.00 / 0.00 / 1.00 | tors asym' 0.46, tors asym 0.41, wag CH9 0.07 | 0.32 | 0.01 | out-of-plane (ring torsion) | 1.75 |
| 2 | 385.4 | -1 | 0.0000 | 0.00 / 0.00 / 0.00 / 0.00 / 1.00 | tors asym' 0.51, tors asym 0.36, wag CH8 0.06 | 0.06 | 0.12 | out-of-plane (ring torsion) | 1.31 |
| 3 | 634.9 | +1 | 0.2868 | 0.04 / 0.90 / 0.00 / 0.06 / 0.00 | def asym 0.84, def asym' 0.06, bend CH9 0.03 | 0.03 | 0.35 | in-plane ring deformation (angle bending) | 1.10 |
| 4 | 727.4 | +1 | 0.0721 | 0.07 / 0.92 / 0.00 / 0.01 / 0.00 | def asym' 0.88, def asym 0.04, str r(3-4) 0.04 | 0.05 | 0.25 | in-plane ring deformation (angle bending) | 0.93 |
| 5 | 793.6 | -1 | 0.0000 | 0.00 / 0.00 / 0.00 / 0.00 / 1.00 | tors trig 0.84, wag CH9 0.15, tors asym 0.00 | 0.28 | 0.09 | out-of-plane (ring torsion) | 1.43 |
| 6 | 860.2 | -1 | 0.0000 | 0.00 / 0.00 / 0.00 / 0.00 / 1.00 | wag CH8 0.33, wag CH9 0.32, wag CH7 0.19 | 0.73 | 0.16 | out-of-plane (C-H wag) | 1.43 |
| 7 | 991.2 | -1 | 0.0000 | 0.00 / 0.00 / 0.00 / 0.00 / 1.00 | wag CH7 0.46, wag CH9 0.32, tors trig 0.13 | 0.71 | 0.55 | out-of-plane (C-H wag) | 1.49 |
| 8 | 1015.1 | -1 | 0.0000 | 0.00 / 0.00 / 0.00 / 0.00 / 1.00 | wag CH8 0.49, wag CH7 0.30, wag CH9 0.15 | 0.64 | 0.60 | out-of-plane (C-H wag) | 1.31 |
| 9 | 1024.0 | +1 | 0.1119 | 0.90 / 0.08 / 0.00 / 0.02 / 0.00 | str r(1-2) 0.44, str r(5-6) 0.22, str r(3-4) 0.21 | 0.05 | 0.67 | ring bond stretching | 1.03 |
| 10 | 1068.9 | +1 | 0.1396 | 0.32 / 0.65 / 0.00 / 0.04 / 0.00 | def trig 0.64, str r(1-2) 0.14, str r(4-5) 0.08 | 0.09 | 0.01 | in-plane ring deformation (angle bending) | 1.11 |
| 11 | 1102.6 | +1 | 0.0864 | 0.66 / 0.03 / 0.00 / 0.32 / 0.00 | str r(1-2) 0.21, bend CH9 0.18, str r(4-5) 0.17 | 0.41 | 0.06 | ring bond stretching | 1.09 |
| 12 | 1152.3 | +1 | 0.0209 | 0.95 / 0.03 / 0.00 / 0.02 / 0.00 | str r(2-3) 0.37, str r(6-1) 0.21, str r(5-6) 0.13 | 0.12 | 0.05 | ring bond stretching | 1.66 |
| 13 | 1181.8 | +1 | 0.0226 | 0.61 / 0.17 / 0.00 / 0.22 / 0.00 | str r(3-4) 0.39, bend CH8 0.18, str r(6-1) 0.17 | 0.38 | 0.03 | ring bond stretching | 0.87 |
| 14 | 1311.7 | +1 | 0.0021 | 0.36 / 0.01 / 0.00 / 0.63 / 0.00 | bend CH9 0.33, bend CH7 0.27, str r(2-3) 0.21 | 0.65 | 0.01 | in-plane C-H bend | 0.87 |
| 15 | 1398.4 | +1 | 0.0008 | 0.27 / 0.01 / 0.00 / 0.71 / 0.00 | bend CH8 0.48, bend CH7 0.19, str r(3-4) 0.09 | 0.59 | 0.00 | in-plane C-H bend | 0.96 |
| 16 | 1468.2 | +1 | 0.0088 | 0.36 / 0.02 / 0.00 / 0.62 / 0.00 | bend CH7 0.39, bend CH9 0.22, str r(3-4) 0.13 | 0.47 | 0.00 | in-plane C-H bend | 1.12 |
| 17 | 1568.3 | +1 | 0.0411 | 0.72 / 0.11 / 0.00 / 0.17 / 0.00 | str r(4-5) 0.30, str r(6-1) 0.24, str r(3-4) 0.13 | 0.08 | 0.00 | ring bond stretching | 1.19 |
| 18 | 1600.7 | +1 | 0.2036 | 0.67 / 0.08 / 0.00 / 0.25 / 0.00 | str r(5-6) 0.27, str r(2-3) 0.14, str r(4-5) 0.14 | 0.13 | 0.00 | ring bond stretching | 1.26 |
| 19 | 3175.6 | +1 | 0.0002 | 0.00 / 0.01 / 0.99 / 0.00 / 0.00 | str CH8 0.91, str CH9 0.08, def trig 0.00 | 0.92 | 0.20 | C-H stretch | 1.01 |
| 20 | 3203.6 | +1 | 0.0004 | 0.00 / 0.00 / 0.99 / 0.00 / 0.00 | str CH9 0.51, str CH7 0.45, str CH8 0.04 | 0.92 | 0.02 | C-H stretch | 1.01 |
| 21 | 3205.9 | +1 | 0.0030 | 0.00 / 0.00 / 0.99 / 0.00 / 0.00 | str CH7 0.54, str CH9 0.40, str CH8 0.05 | 0.91 | 0.71 | C-H stretch | 1.01 |

"oop" = out-of-plane. The breathing index is meaningful only for in-plane ring modes. "diag-F capture" = Σ_j F_jj·A_jk² / K_k; values far from 1 indicate strong off-diagonal coupling between internal coordinates.

## 4. Answers for the dominant compliance modes

| Mode | ν (cm⁻¹) | Compliance share | Character (evidence) | Ring bending / breathing / stretching / torsion / collective? |
|---|---|---|---|---|
| 3 | 634.9 | 28.7 % | asymmetric ring deformation: PED def asym 84 %. Ring angles per unit Q +6.65 (N1), −4.84 (N2), −2.24 (C3), +7.44 (N4), −5.16 (C5), −1.86° (C6); bonds ≤ 0.016 Å; H kinetic 3 % | **ring bending**, collective over all six ring atoms |
| 18 | 1600.7 | 20.4 % | ring bond stretching: ring-stretch PED 67 %, largest C5–C6, then N2–C3 and N4–C5, plus C–H bend 25 %. Breathing index 0.00 (alternating, not uniform); H kinetic 13 % | **ring stretching** (alternating, Kekulé-like pattern) with C–H bend admixture |
| 10 | 1068.9 | 14.0 % | trigonal ring deformation: PED 64 %, alternating ±6–9° angle pattern, plus ring stretch 32 % | **ring bending** (trigonal) mixed with stretching |
| 9 | 1024.0 | 11.2 % | ring bond stretching: PED 90 %, led by N1–N2. Breathing index 0.67: largely in phase, but below the 0.8 breathing threshold | **ring stretching**, partly breathing-like; **not** a pure breathing mode |
| 11 | 1102.6 | 8.6 % | ring stretching 66 % + C–H bend 32 %; H kinetic 41 % | **ring stretching** with substantial C–H bending |
| 4 | 727.4 | 7.2 % | asymmetric′ ring deformation: PED 88 % | **ring bending** |

- **Torsion.** No in-plane mode contains torsion. All torsional and wagging character is confined to the six parity −1 modes, which carry exactly zero compliance.
- **Collectivity.** Every dominant mode is collective: kinetic energy spread over at least four ring atoms, no atom above 34 %. No single local mode dominates the response; its locality appears only after projection onto the ring angle at N2 (Case 2 §4).

## 5. Limitations

- The PED depends on the internal-coordinate set. The Pulay ring coordinates are standard but not unique.
- The diagonal-F approximation captures 0.87–1.75 of each mode's force constant. Category shares are approximate (± about 10–20 % for the most coupled modes, e.g. 1, 12). The assignments of the six dominant modes are unambiguous: each leading category is ≥ 64 %, and diag-F capture is 0.93–1.26.
- Analogies to benzene modes (e.g. the ~606 cm⁻¹ e₂g ring deformation) are qualitative literature context only. They were not computed here.
