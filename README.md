# Inverse structural response (ISR)

Software, data and reproduction records for the manuscript

> **Inverse structural response maps electronic targets onto molecular motion**
> (authors and journal reference to be added on publication; see [Citation](#citation))

ISR asks which collective nuclear displacement realises a prescribed change in an electronic property,
and at what harmonic energetic cost. At a verified energy minimum with positive-definite Hessian `H` on
the vibrational subspace and property gradient `g`, the minimum-energy displacement satisfying the
linearised target `gᵀq = ΔP` is

```
χ      = gᵀ H⁻¹ g              property-specific compliance
q*     = H⁻¹ g ΔP / χ          collective displacement
ΔE_min = (ΔP)² / (2χ)          harmonic energetic cost
```

The package also covers normal-mode decomposition, symmetry selection, structural constraints and
relaxed-coordinate retention, simultaneous and selective multi-property targets, the second-order
extension with response poles and stationary-root classification, and the classical harmonic identities
`Var(P) = k_B T χ` and `E[q | δP = ΔP] = q*`. See [`docs/THEORY.md`](docs/THEORY.md).

![ISR framework (manuscript Fig. 1)](figures/Figure1/Figure1_approved.png)

*Manuscript Fig. 1. Panel a is the computed triazine response. Panels b–c are schematics in model units.*

## Reproduction levels

| Level | What it does | Needs | Command |
|---|---|---|---|
| **1. Lightweight** | install the package, run unit tests and examples | Python ≥ 3.10, NumPy, SciPy | `pip install ".[test]" && pytest tests -m "not regression"` |
| **2. Manuscript numerical reproduction** | recompute reported numbers from released inputs, re-run frozen evaluators, verify frozen predictions, rebuild figures and tables | + matplotlib, pandas, Pillow; **no quantum chemistry** | `pytest` · `python tools/reproduce_manuscript_numbers.py` · `python figures/reproduce_figures.py` |
| **3. Full quantum-chemical rerun** | regenerate Hessians, property derivatives and endpoints | PySCF 2.14.0, pyscf-dispersion 1.5.0, geomeTRIC 1.1.1, Multiwfn 2026.7.15; the full 27 GB archive; hours to days of CPU | **not executed for this release**; see [Level 3](#level-3-full-quantum-chemical-rerun) |

Level 2 does not repeat any QM calculation. Archived QM endpoint values are read from the released
records, and the report labels each number as recomputed, re-derived or archived.

## Installation

```bash
git clone <repository-url> inverse-structural-response
cd inverse-structural-response
python -m venv .venv && source .venv/bin/activate
pip install ".[all]" pandas          # core: numpy, scipy; extras: pytest, matplotlib, pillow
pip install ".[structures]"           # optional: RDKit, for Fig. 5 panel g and Supplementary Fig. 1
```

Or with conda: `conda env create -f environment.yml && conda activate isr`.

## Quick start

```python
import numpy as np
import isr

H = np.array([[2.0, 0.3, 0.0], [0.3, 1.0, 0.2], [0.0, 0.2, 0.5]])   # Hessian (energy/length²)
g = np.array([0.4, -0.1, 0.8])                                      # property gradient

sol = isr.first_order_response(H, g, target=0.05)
sol.compliance, sol.displacement, sol.energy        # χ, q*, ΔP²/(2χ)
```

More in [`examples/`](examples): `quickstart.py`, `triazine_mode_decomposition.py` (manuscript Figs 2–3
from archived arrays), `multi_property_and_second_order.py`, `ksi_probe_fixed_response.py`.

## Repository layout

```
src/isr/            package: first_order, constraints, multiproperty, modes, second_order,
                    diagnostics, fluctuation, directional, criteria, units, linalg, io
tests/              analytical unit tests; tests/regression/ reproduces manuscript results
examples/           runnable examples
benchmarks/         archived inputs and records per study (verbatim; hashes in provenance/)
  molecular_response/  collective_modes/  nonlinear_response/
  heterocycle_energetics/  coordinate_selection/  ksi_electrostatics/
source_data/        source data for every figure and table
figures/            approved figure assets, original scripts, reproduce_figures.py
provenance/         archive-to-release map, frozen-prediction verification, number key, errata
docs/               theory, conventions, capabilities, reproducibility map, limitations, release notes
validation/         coverage table, numerical reproduction, scans, final release report
tools/              build and verification scripts
```

## Manuscript benchmarks

| Study | Manuscript | Outcome reproduced here |
|---|---|---|
| Full 21-mode triazine Fukui ISR | Figs 2–3 | 0.302 kcal/mol; six symmetry-forbidden modes; 90.0 % in six modes; 79.6 % angle retention; 2.561° clamp |
| Closure cohorts | §2.2, S5, S8, S17 | 31/48 (31/36 valid); CCO 8/9 vs ISR 7/9. All failures retained |
| Methylaminyl second order | Fig. 4, S6–S8 | poles +2.20/−3.92; six real roots per sign; archived ISR-2 roots |
| Pole/locality rule | Fig. 4f, S9 | TP 6, FN 3, FP 1, TN 5, one no-root path |
| Clamp-selection comparison (Stage 32) | ED Figs 2–10, S18–S25 | frozen evaluator re-scores 22 units: compliance 4/4 vs gradient 2/4 |
| Heterocycles | Fig. 5, Table 1, S9–S17 | frozen forecasts byte-identical; 2 of 4 candidates certified; 0/6 pyrimidines; L21 dependency audit |
| KSI collective ISR | Fig. 6b,c, S28 | χ 13,240 / 6,974 / 4,930; penalty 1.90 (model) vs 1.89 (DFT); 6/8 endpoints met, none certified as minima |
| KSI Wu–Boxer directional | Fig. 6d–f, S29 | errors 16.5/32.6 % → 0.7/3.3 %; strict and amended verdicts both kept |

Item-by-item mapping: [`docs/MANUSCRIPT_REPRODUCIBILITY_MAP.md`](docs/MANUSCRIPT_REPRODUCIBILITY_MAP.md).
Results of this release's checks: [`validation/FINAL_RELEASE_REPORT.md`](validation/FINAL_RELEASE_REPORT.md).

## Reproduction commands

```bash
pytest                                                  # unit + regression tests
python tools/reproduce_manuscript_numbers.py            # validation/NUMERICAL_REPRODUCTION_REPORT.md
python figures/reproduce_figures.py --out build/figures # regenerate and compare all figures
python benchmarks/heterocycle_energetics/l21_dependency_audit.py
python tools/release_check.py                           # manifest, coverage, scans
```

Byte-identical figures require matplotlib 3.11.2 (and Arial for Fig. 6). Other versions give visually
equivalent rasters. The manuscript renditions of Figure 5 (compound numbers, structure panel g) and
Supplementary Fig. 1 are regenerated with RDKit. Their data are verified identical to the approved figures,
but they are not pixel-identical to the hand-relabelled manuscript rasters (`figures/README.md`).

### Level 3: full quantum-chemical rerun

The archived stage drivers (e.g. `benchmarks/heterocycle_energetics/archive_records/stage31/isr31/`,
`benchmarks/ksi_electrostatics/ksi_release/validated/.../scripts/`) are included as provenance. They reference the
original archive layout, and some are authorisation-gated. A rerun needs PySCF 2.14.0 with pyscf-dispersion 1.5.0,
geomeTRIC 1.1.1, Multiwfn 2026.7.15 (separate installation, for Hirshfeld charges), the full research archive, and
substantial compute. Recorded costs include 2.95 core-h for the Stage-32 campaign, 20.25 core-h for the seeded cohort,
35.3 core-h for Stage-30 P4, and about 1–3 min per SCF plus 34 s per MK fit in the Wu–Boxer benchmark
(Supplementary Section S14). Electronic-structure settings are listed in Supplementary Table S1 and
[`docs/CONVENTIONS.md`](docs/CONVENTIONS.md).

## Assumptions and scope

- Local, harmonic, single electronic state, positive-definite Hessian on the active subspace. A satisfied
  expansion is not the same as independent QM target attainment, and neither guarantees a physically
  realisable structure.
- Electronic deformation energies are not activation free energies. The KSI fields are computed observables, not
  Stark measurements. The Wu–Boxer comparison is computational.
- The fluctuation identities are analytical consequences of the classical harmonic model. No ensemble, MD or
  MACE-POLAR study has been performed.
- ISR complements conventional constrained optimisation; it is not claimed to outperform it.

## Known limitations

See [`docs/KNOWN_LIMITATIONS.md`](docs/KNOWN_LIMITATIONS.md). Among them: incomplete KSI minimum-energy extension
(archived, not evidence); unresolved L21 matched-reference linkage; one manuscript rounding correction pending
([`docs/MANUSCRIPT_CORRECTION_LOG.md`](docs/MANUSCRIPT_CORRECTION_LOG.md)); historical absolute paths in verbatim
records: 34 sanitized under privacy Option 2, 211 hash-bound kept verbatim
([`docs/PRIVACY_ASSESSMENT.md`](docs/PRIVACY_ASSESSMENT.md)).

## Citation

Please cite the article (details to be added on publication) and this software; see [`CITATION.cff`](CITATION.cff).
Author names, affiliations and the archive DOI are **pending confirmation**.

## Data and code availability

Source data, frozen predictions, input structures, derivative arrays and validation records are in this
repository. Raw QM outputs (about 27 GB) are archive-only and listed with hashes. Third-party data (PDB 5KP4, CC0) and
cited values (Wu & Boxer 2016; NIST/Hunter–Lias) are attributed in [`docs/DATA_AVAILABILITY.md`](docs/DATA_AVAILABILITY.md).
Publisher PDFs and third-party software are not redistributed.

## License

Proposed, pending confirmation of ownership by all authors and institutions: MIT for code ([`LICENSE`](LICENSE))
and CC BY 4.0 for data ([`LICENSE-DATA`](LICENSE-DATA)). Both files are drafts.
