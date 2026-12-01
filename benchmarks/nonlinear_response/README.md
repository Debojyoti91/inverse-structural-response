# Nonlinear response: response poles, conformational branches, pole/locality rule

- `data/methylaminyl/`: Stage-10 mode force constants `K_modes.npy`, electrophilicity gradient `b_omega_modes.npy`,
  normal modes and Cartesian Hessian; Stage-11 property Hessians `W_omega_modes*.npy` (0.003 Å predictive,
  0.006 Å diagnostic); ISR-1/ISR-2 target records and event traces; W-scale sensitivity endpoints.
- `data/stage12/`: stationary-root enumeration and four-start nonlinear constrained-QM benchmark records
  (alternative 60.4° conformational branch).
- `data/pole_rule/`: independent Stage-17 cohort path table, the predeclared rule and its replay.

Reproduced with `isr.second_order`: poles +2.2031/−3.9193, six real roots per sign with Morse indices,
production roots equal to the archived ISR-2 roots (|ΔQ| < 1e-9); pole rule TP 6, FN 3, FP 1, TN 5 and one no-root
path. Electronic-state continuity events are documented in the archived records and Supplementary Section S7.
