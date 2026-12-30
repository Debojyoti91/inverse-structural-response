# Level 3 — original electronic-structure workflow

**DOCUMENT ONLY. DO NOT EXECUTE LEVEL 3** as part of installing, testing or reproducing this release.
No command in this repository launches an electronic-structure calculation, and the `isr` package does
not import any quantum-chemistry code.

## What Level 3 would regenerate

Hessians, property gradients (IP, EA, frontier gap, Fukui/Hirshfeld charges, global softness, electric
fields), constrained DFT optimisations, finite-difference Hessian–vector products, the KSI QM/MM pocket
calculations and the PySCF matrix-free scaling runs. These are the primary arrays from which Level 2 starts.

## Software recorded in the archived runs

| Software | Version | Use |
|---|---|---|
| PySCF | 2.14.0 | DFT energies, gradients, Hessians, CPKS (local campaigns) |
| pyscf-dispersion | 1.5.0 | D3 dispersion |
| geomeTRIC | 1.1.1 | geometry and constrained optimisation |
| Multiwfn | 2026.7.15 | Hirshfeld charges (external binary; not redistributed) |
| GPU4PySCF and HPC software | as recorded in the KSI campaign logs | KSI pocket (CPU-polished gradients) |

Electronic-structure settings (functionals, basis sets, grids, convergence thresholds) are listed in the
Supplementary Materials, Materials and Methods. Two conventions that matter:
M06-2X gradients require `grid_response=True`; Hessians for metal carbonyls are finite-difference
(the analytic PySCF Hessian violated the translational sum rule).

## Where the inputs come from

`reproduction/INPUT_PROVENANCE.csv` maps every released file to its original campaign record
(`original_relpath`) and SHA-256. The original campaigns, drivers and raw outputs (about 27 GB plus
later records) are not part of this repository; they are available from the author. Drivers refer
to the original archive layout and HPC environment and are provenance, not supported entry points.

## Recorded costs (orders of magnitude)

Single dense FD Hessian for C12H14: 6.27 core-h; matrix-free at 1e-3: 1.99 core-h (table S11). Constrained
selectivity optimisations and the KSI coupled pocket ran on CPU/GPU clusters for hours to days.
