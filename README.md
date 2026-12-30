# Inverse structural response (ISR)

Software, released inputs and reproduction scripts for the manuscript

> **Inverse structural design through electronic response**
> Debojyoti Das (see [Citation](#citation)). Preprint: https://doi.org/10.26434/chemrxiv.15013610/v1

**Version 2.0.0.** The `isr` package is installable from this
repository. It is **not** distributed on PyPI.

ISR asks which collective nuclear displacement achieves a prescribed electronic change at minimum harmonic
strain. At a stationary reference with a positive-definite Hessian `H` on the allowed subspace and property
gradient `g`:

```
χ  = gᵀ H⁻¹ g            susceptibility (Eq. 1)
q* = H⁻¹ g d / χ         least-strain displacement for a target change d
ΔE* = d² / (2χ)          minimum harmonic strain
c(u, v) = uᵀH⁻¹v / √((uᵀH⁻¹u)(vᵀH⁻¹v))      energy-metric overlap (Eq. 2)
r = c(b, g)²,  ΔE_angle = ΔE*/r              driving a change through one coordinate (Eq. 3)
ΔE_{A|B} / ΔE_A = 1/(1 − c²_{A,B})            holding a second property fixed (Eq. 4)
bᵀq*(a)/d = c(a, b) √(χ_b/χ_a)                gradient transfer (Eq. 5)
```

## What the package provides

| Capability | Module | Evidence in this release |
|---|---|---|
| First-order ISR, compliance, minimum strain, collective displacements | `isr.first_order` | unit tests; triazine (Fig. 2) |
| Mode decomposition, symmetry and rigid-body projection | `isr.modes`, `isr.matrix_free.rigid_body_projector` | triazine out-of-plane modes; CuCO+ compliances |
| Restraints and retention | `isr.constraints`, `isr.directional` | triazine angle; acrolein/vinylacetylene distances (Fig. 3) |
| Multi-property targets, selectivity penalties, compatibility | `isr.multiproperty`, `isr.selectivity` | BD 6.42, VA 11.59, MMN 20.75; 15-pair cohort |
| Constrained stationary points: projected Lagrangian Hessian, 3u rule, curvature decomposition, KKT check | `isr.selectivity` | six selectivity endpoints; MMN saddle −0.00562 ± 0.00020 Eh/bohr² |
| Second-order ISR, poles, stationary-root classification, pole/locality rule | `isr.second_order`, `isr.diagnostics` | methylaminyl (table S6); 16-request rule (TP 6, FN 3, FP 1, TN 5) |
| Matrix-free ISR: finite-difference Hessian–vector products, CG with snapshots, Eq. S7 normalisation, secant closure | `isr.matrix_free` | replay of the archived linear-algebra prototype; QM cost records (table S11) |
| Gradient-transfer diagnostics | `isr.transfer` | KSI Stage C/D (0.978 vs 0.638; 46.5 % / 58.9 %) |
| Conditioning and validity diagnostics | `isr.diagnostics`, `isr.linalg` | Cholesky-gated solves; conditioning reports |
| Vertical-gradient vibronic analysis (Huang–Rhys, 0 K sticks, windowed moments) | `isr.spectroscopy` | butadiene PES (table S14, Fig. 2G–H) |
| Field and observable helpers (bond-axis field, Eq. S3; thermal RMS) | `isr.observables` | KSI field definitions |
| Uncertainty and trust-region handling | `isr.selectivity.curvature_resolution`, `isr.diagnostics.pole_locality_rule`, `isr.matrix_free.secant_closure` | archived resolution estimates; pole rule; closure loop |

The package performs **no electronic-structure calculation** and imports no quantum-chemistry code. The
QM/MM "interface" is a set of functions operating on Hessians, gradients and potentials supplied by the user.
See [`docs/CAPABILITIES.md`](docs/CAPABILITIES.md) for what is and is not implemented.

## Installation

```bash
git clone https://github.com/Debojyoti91/inverse-structural-response
cd inverse-structural-response
python -m venv .venv && source .venv/bin/activate
pip install ".[test]"          # core: numpy, scipy; test: pytest
pip install ".[figures]"       # optional: matplotlib, pillow
```

Python ≥ 3.10. The release was tested with Python 3.12.13, NumPy 2.6.0 and SciPy 1.18.1 (clean offline
environment), and the archival analyses used Python 3.11.17, NumPy 2.4.6 and SciPy 1.17.1.

## Three reproduction levels

| Level | What it does | Needs | Command |
|---|---|---|---|
| **1** | install, unit tests, examples | NumPy, SciPy, pytest | `pytest tests -m "not regression and not science"` · `python examples/selectivity_penalty.py` |
| **2** | recompute or re-derive every Science number that the released inputs support; verify the rest against archived values | as Level 1; **no QM, no HPC, no network, no external archive** | `python -m reproduction.run_all --out /tmp/isr_level2` · `pytest -m science` |
| **3** | the original electronic-structure workflow (PySCF, QM/MM, HPC) | the full research archive and substantial compute | **documented only; never executed by install, tests, imports or the default runner** — [`docs/LEVEL3_ELECTRONIC_STRUCTURE.md`](docs/LEVEL3_ELECTRONIC_STRUCTURE.md) |

Level 2 writes `RESULTS.csv` with one row per manuscript quantity: the printed value, the reproduced value,
the archived value where one exists, the tolerance and a status class (1 independently reproduced,
2 re-derived from primary outputs, 3 verified against an archived value, 4 literature or experimental reference,
5 schematic, 6 requires an expensive calculation, 7 unresolved, 8 limitation disclosed in the manuscript). Printing
an archived number again is never counted as reproduction. Locations follow the authoritative manuscript package.
See [`docs/SCIENCE_REPRODUCTION.md`](docs/SCIENCE_REPRODUCTION.md) and the item-by-item map in
[`docs/manuscript_map/`](docs/manuscript_map). The release run gives 559 rows: 534 PASS, 3 documented DISCREPANCY rows, 22 NOT_COMPUTED and 0 FAIL.
Each NOT_COMPUTED row states its reason: 9 cite archived values that Level 2 does not recompute, 9 are literature
values, 2 are schematic panels, 1 needs a Level-3 calculation and 1 is a limitation the manuscript discloses. The
three discrepancies concern one run family. Table S11A prints 0.630 core-h where the run record gives 0.6337 (0.634).
Data S1 displays 0.630 and 1.720 where the records give 0.634 and 1.719. See `docs/KNOWN_LIMITATIONS.md`.
No row is unresolved (class 7).

## Quick start

```python
import numpy as np
import isr
from isr import selectivity

H = np.diag([1.0, 2.0, 4.0])
gap, ip = np.array([1.0, 0.5, 0.2]), np.array([0.9, 0.6, 0.1])
sol = isr.first_order_response(H, gap, 0.1)                 # q*, chi, strain
Pi = selectivity.selectivity_penalty(H, gap, ip)           # cost of holding the IP fixed (Eq. 4)
```

Examples: [`examples/`](examples).

## Repository layout

```
src/isr/          package (v2 adds selectivity, matrix_free, transfer, spectroscopy, observables)
reproduction/     Level-2 Science reproduction: m01–m10 modules, run_all.py, inputs/ (released records)
tests/            unit tests; tests/regression/ (v1 Nature-era records and the v2 Science reproduction)
examples/         runnable examples
docs/             theory, conventions, API, capabilities, Level 3, third-party data, limitations
benchmarks/ source_data/ figures/ provenance/ validation/ tools/
                  v1.0.0 records for the earlier Nature-format manuscript (kept unchanged)
```

## Scope and limitations

- Local harmonic expansion about a stationary reference on a single electronic state. Harmonic agreement is
  not the same as independent QM target attainment.
- Selectivity: the hydrocarbon comparisons (BD, VA) are between constrained local minima. In MMN the paired
  structure is a constrained saddle, so 18.685 is an upper bound on the minimum strain ratio. Second-order ISR
  did not predict the MMN instability from the reference geometry.
- KSI: whole-complex MM mechanics with implicit solvent, plus a coupled QM/MM test of a 56-atom pocket with
  3857 atoms fixed. This is neither whole-protein coupled QM/MM nor an experimental validation.
- Butadiene PES: the 85 % figure is a windowed first-moment ratio within 0.63 eV of the origin, not the
  fraction of the complete relaxation energy. The ±0.007 eV is background sensitivity. The effect of line
  shapes and edge treatment is unquantified, as the manuscript states. The third-party trace is not
  redistributed; `tools/extract_butadiene_pes_trace.py` regenerates it from the publisher's file.
- Full list: [`docs/KNOWN_LIMITATIONS.md`](docs/KNOWN_LIMITATIONS.md).

## Earlier release (v1.0.0)

v1.0.0 (commit f47bdb6) accompanied an earlier, Nature-format manuscript. Its records, figures and tests
are unchanged in this tree (`benchmarks/`, `source_data/`, `figures/`, `docs/MANUSCRIPT_REPRODUCIBILITY_MAP.md`,
`docs/RELEASE_NOTES_v1.0.0.md`). Their numbering does not apply to the Science manuscript.

## Citation

See [`CITATION.cff`](CITATION.cff). The preprint is https://doi.org/10.26434/chemrxiv.15013610/v1.

## License

Copyright (c) 2026 Debojyoti Das. Code: MIT ([`LICENSE`](LICENSE)). Original scientific data: CC BY 4.0
([`LICENSE-DATA`](LICENSE-DATA)). Third-party material is excluded or attributed separately
([`docs/THIRD_PARTY_DATA.md`](docs/THIRD_PARTY_DATA.md)); CC BY 4.0 does not cover it.

