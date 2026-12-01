# Frozen electronic observable: vertical ΔSCF ionization potential

At any nuclear geometry R,

\[
I_v(R)=[E_{UKS}^{N-1}(R)-E_{RKS}^{N}(R)]\times27.211386245988\ \mathrm{eV/E_h}.
\]

Both electronic energies are evaluated at **identical fixed nuclear coordinates**. The neutral may previously have been optimized under a geometric distance clamp; the cation is never geometrically optimized when defining this property. This is not adiabatic IP and not minus a Kohn–Sham HOMO energy. No zero-point, thermal, solvent or counterion corrections enter the target.

## States and reference values

| Parent | Neutral | Vertical cation | Archived reference IP |
|---|---|---|---:|
| Acrolein | Charge 0, singlet RKS, 30 electrons, 15 alpha/15 beta | Charge +1, doublet UKS, 29 electrons, 15 alpha/14 beta | 9.958322651585013 eV |
| Vinylacetylene | Charge 0, singlet RKS, 28 electrons, 14 alpha/14 beta | Charge +1, doublet UKS, 27 electrons, 14 alpha/13 beta | 9.329047972358063 eV |

The frozen cation is the lowest of the converged, spin-admissible reference solutions tested in the original minimum-guess/HOMO-hole/HOMO-1-hole search. The chosen state has the energy-ordered neutral HOMO hole (`hole_from_homo=0`); alternate-hole gaps are .92409 and 1.08861 eV. R0 cation S² is approximately .75886 and .76445. These checks do not prove a global electronic-state search.

The neutral configuration is the closed-shell Aufbau reference and the cation is its continuous tested HOMO-hole branch. At endpoints, adjacent-path orbital overlaps and fresh versus continued guesses must agree. If another root is found, the hole changes, spin is inadmissible or stability fails, the endpoint fails the declared state definition. It is not rescued by switching to an excited-state or adiabatic interpretation. No unverified assignment of HOMO atomic-orbital character is required.

The reference geometries are the exact atom order in `references/acrolein_R0.xyz` and `references/vinylacetylene_R0.xyz`, generated from the respective archived `system.npz:r0`. The primary target is **archived I_v(R0)±0.025 eV**. Fresh reference checks do not recenter targets after results are seen.

## Electronic-structure settings and numerical checks

- Gas-phase B3LYP-D3(BJ)/aug-cc-pVDZ, grid level 5, neutral RKS and cation UKS.
- SCF energy tolerance 1e-10 hartree, orbital-gradient tolerance 1e-7, maximum 200 SCF iterations; project nominal masses for nuclear-mode transformations.
- Neutral internal and external RKS stability and cation internal UKS stability must pass. Endpoint cation S²≤0.80; same HOMO hole, minimum occupied-subspace overlap .95 and hole overlap .90 on the connected reference→half→endpoint path.
- Independent fresh endpoint neutral/cation guesses must reproduce the continued neutral energy to 1e-6 hartree and IP to .0002 eV. SCF convergence flags alone are insufficient.
- Fresh R0 checks reproduce archived neutral energy within 1e-6 hartree and reference IP within .0002 eV, with alternate reference cation-state separation at least .25 eV. A mismatch blocks interpretation; the archived reference is not replaced opportunistically.
- Reference same-root and neutral alternative-guess differences must each be ≤1e-6 hartree. The reported archived numerical IP differences around 3e-11 eV characterize those repeat calculations only; they are not a global error bar on DFT, gradients or finite-amplitude prediction.

## Archived derivative consistency

`stage23/scripts/s23_setup.py:assemble` constructs

\[
g_I=27.211386245988(\nabla E_{N-1}-\nabla E_N),\qquad J_I=N^Tg_I.
\]

The gradients in `stage28/phaseB/setup/{acrolein,vinylacetylene}/r0_ref.npz` and the selected `system.npz` reproduce J_IP to 3.2e-17 and 1.2e-16 in stored mode units. Raw neutral and cation reference input geometries match R0. Their total-energy differences reproduce the stored IP values. `stage23/scripts/s23_core.py:eval_cs` uses the same energy difference at one common geometry; the Stage-28 wrapper redirects these implementations without changing that definition.

**Definition consistency: VERIFIED.** The archived “Koopmans” wording refers to a cation initial-guess/state-label procedure; it does not turn this ΔSCF observable into a Koopmans orbital-energy estimate. Neither an adiabatic cation relaxation nor a HOMO-energy derivative is substituted into this protocol. The B-domain setup has no independent finite-difference IP gradient check; that limitation remains explicit.
