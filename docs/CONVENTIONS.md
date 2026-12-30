# Conventions: coordinates, units, dimensions, tolerances

## Coordinates

| Quantity | Convention |
|---|---|
| Cartesian coordinates | bohr in the core algebra; Å in XYZ files and source data. Flattened vectors are ordered `x₁, y₁, z₁, x₂, …` (length `3N_atoms`). |
| Masses | amu. The archived molecular studies used **integer nominal masses** (PySCF `atom_mass_list()` default: C 12, N 14, O 16, H 1). `Nᵀ M N = I` holds to ≤ 2×10⁻¹⁵. |
| Mass-weighted coordinates | `y = M^½ Δx`. Normal modes `L` are orthonormal; Cartesian modes are `N = M^-½ L`, and `Δx = N Q`. |
| Mode amplitudes `Q` | bohr amu^½. Realised geometries map back by `Q = Nᵀ M Δx` after mass-weighted Kabsch alignment (archived analyses). |
| Translations/rotations | Projected out with the Eckart basis at `R0` (`isr.modes.translation_rotation_basis`). This leaves 3N−6 modes (3N−5 if linear). |
| KSI cluster | Cartesian (not mass-weighted) displacements of the 49 mobile atoms (147 coordinates). 13 boundary atoms are fixed. "Probe fixed" adds exact constraints on the 12 mobile probe atoms, so all 15 probe atoms are fixed. |

## Units

| Quantity | Unit in archive / package | Constant (`isr.units`) |
|---|---|---|
| Energy | Hartree (Eh); reported in kcal mol⁻¹ or kJ mol⁻¹ | 627.509474 kcal mol⁻¹ Eh⁻¹; 2625.499639 kJ mol⁻¹ Eh⁻¹ |
| eV | | 27.211386245988 eV Eh⁻¹ |
| Length | bohr; Å for output | 0.52917721092 Å (PySCF `lib.param.BOHR`, molecular studies); 0.529177210903 Å (CODATA 2018, KSI study) |
| Field | MV cm⁻¹ | 5142.20674763 MV cm⁻¹ per a.u. |
| Mode force constant `K` | Eh bohr⁻² amu⁻¹ | wavenumber = √K × 5140.487143715828 cm⁻¹ |
| k_B T (298.15 K) | kcal mol⁻¹ | archived constant 0.5924837. CODATA k_B gives 0.5924849 (2×10⁻⁶ relative difference). Both are kept. |
| Compliance χ | property² / energy, e.g. e² Eh⁻¹ (Fukui), (MV cm⁻¹)² Eh⁻¹ (KSI field), Eh (electrophilicity in Eh) | — |
| Fukui function | electrons (e), Hirshfeld charges from Multiwfn eight-decimal output | — |
| Electrophilicity, IP | eV (stored internally in Eh for ω derivatives) | — |

Changing the energy unit of `H` rescales `χ` inversely and leaves `ΔE_min` unit-consistent (`tests/test_validation_and_units.py`).

## Matrix dimensions

| Object | Shape |
|---|---|
| `H` (dense) | `(n, n)` symmetric; `n` = number of active coordinates |
| `K` (diagonal) | `(n,)`, all > 0 |
| `g`, `J`, `b` | `(n,)` |
| `G` (multi-property) | `(n, m)`, one column per property |
| `W` (property Hessian) | `(n, n)` symmetric |
| `C` (constraints) | `(k, n)`, one row per constraint; rank decided by singular values > 10⁻¹⁰ s_max |
| Cartesian modes `N` | `(3N_atoms, n_vib)` |

## Definiteness and numerical policy

- `H` must be positive definite on the active subspace. It is tested by Cholesky factorisation
  (`NotPositiveDefiniteError` otherwise). An optional eigenvalue floor reproduces the KSI policy
  (10⁻⁷ Eh bohr⁻²). Eigenvalues are never clipped.
- Asymmetry up to 10⁻⁶ relative is removed by `(H + Hᵀ)/2`, the archived convention. Larger
  asymmetry is an error.
- No explicit inverse is formed: dense `H` is Cholesky-factorised once and reused. Diagonal `K` is divided element-wise.
- A compliance ≤ 10⁻¹⁵ means the property is uncoupled (`UncontrollableTargetError`).
- Non-finite inputs raise `ISRError`.
- Second-order roots: 40,001-point bracketing per interval, Brent refinement to `xtol = rtol = 10⁻¹⁴`.

## Electronic-state assumptions

ISR derivatives refer to one electronic state at `R0`: closed-shell RKS neutral, UKS vertical
cation (Fukui, IP), or a UKS doublet (radical electrophilicity). The electrophilicity always uses
the *instantaneous energy-ordered* α HOMO and LUMO. Overlap-tracked orbitals only *detect*
frontier-identity events and never silently replace the descriptor. A descriptor-active identity
change or unresolved continuity prevents validation, regardless of numerical closure
(Methods 4.6; Supplementary Sections S2, S5, S7).

## Archived acceptance criteria (`isr.criteria`; never relaxed in tests)

| Study | Criterion |
|---|---|
| Closed-shell closure | \|QM − target\| ≤ 8 % of target; QM/harmonic energy in [0.5, 2] |
| Radicals | pass ≤ 2 meV; partial 2–10 meV; fail otherwise |
| KSI collective | \|ΔF − target\| ≤ max(1 MV cm⁻¹, 10 % \|target\|); \|ΔE − predicted\| ≤ 20 % of predicted |
| Pole/locality | margin < 0.10, cond > 1,000 or \|q₂\|/\|q₁\| > 1.5 ⇒ unsafe |
| Heterocycle certification | seven predefined criteria (Methods 4.10); recorded in the archived Stage-30/31 protocols |

## Software used for the original calculations (Level 3)

Python 3.11.17 (conda-forge, macOS arm64); PySCF 2.14.0 with pyscf-dispersion 1.5.0 (D3(BJ));
geomeTRIC 1.1.1; NumPy 2.4.6; SciPy 1.17.1; matplotlib 3.11.2; Multiwfn 2026.7.15 (Hirshfeld
populations; separate installation); RDKit 2024.09.6 (structure depictions only). The settings by
study are in Supplementary Table S1 and `source_data/manuscript_table_transcriptions/SupplementaryTableS1.csv`.

## v2 conventions

- Selectivity Hessians and gradients: hartree, bohr (Cartesian); curvature resolution floor 2e-5 Eh/bohr².
- KSI susceptibility χ in (MV/cm)²/(kJ/mol); fields in MV/cm (1 a.u. = 5142.20674763 MV/cm); MD/MM
  coordinates in nm in some archived records, field gradients per bohr.
- Spectroscopy: isotopic masses (¹H 1.00782503223, ¹²C 12.0 u); 1 Eh = 27.211386245988 eV; frequencies
  ω = √(K/1822.888486209) × 219474.6313632 cm⁻¹ with K in Eh/(bohr² u); sticks pruned below 1e-6 relative intensity, up to
  6 quanta per mode, 0.8 eV above the origin.
- Compliance unit conversion (Table 1, cm/N): bohr/(Eh/bohr) × 0.529177210903e-8 / 8.2387235038e-8.
- CG stopping: the archived prototype stops when the relative residual is strictly below the level; the
  QM runner stops at `<=`. `conjugate_gradient(strict=...)` reproduces either.

