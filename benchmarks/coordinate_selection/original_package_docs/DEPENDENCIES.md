# Dependency specification

| Component | Version | Used for |
|---|---|---|
| Python | 3.11.17 (conda-forge, macOS arm64) | all analysis, figures, QC |
| PySCF | 2.14.0 | all QM (B3LYP-D3(BJ)/aug-cc-pVDZ; not needed for zero-QM reproduction) |
| pyscf-dispersion | 1.5.0 | D3(BJ) dispersion |
| geomeTRIC | 1.1.1 | constrained optimisations (Stage 32 clamps; Case 4) |
| NumPy | 2.4.6 | all |
| SciPy | 1.17.1 | linear algebra in analysis scripts |
| matplotlib | 3.11.2 | figures and equation images (mathtext, STIX fonts) |
| Node.js | 24.15.0 | document build only |
| docx (npm) | 9.14.0 | document build only |
| defusedxml, lxml | any recent | docx schema validation only |
| Multiwfn | 2026.7.15 (version string in archived Stage-18 logs) | descriptor cross-check in archived stages only; not needed here |

`requirements.txt` pins the Python packages. The original environment file recorded at run time is
`archive_mirror/stage32_isr_comparative_benchmark/phase3/ENVIRONMENT.json`.

Byte-identical figure reproduction (see `REPRODUCTION.md`) was verified only with the exact matplotlib version above;
other versions should give visually equivalent but not byte-identical PNGs.
