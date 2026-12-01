# H···O / O–H orientation ISR analysis (probe fixed)

This is read-only linear algebra on existing arrays: `hb_proton_analysis.py` produces `hb_proton_table.txt` and `hb_proton_results.json`. No QM was run.

**Gates passed:** analytic internal-coordinate gradients match finite differences (< 1e-7); reference H···O, ∠O–H···O and r(O–H) match `reference_geometry.json`; χ_F reproduces 6973.99.

**Fraction of probe-fixed field compliance χ_F removed when coordinates are preserved to first order** (analytical [secant]):
- O···O ×4: 11.5% [11.8%]
- H···O ×4: 4.5% [5.0%]
- ∠O–H···O ×4: 11.6% [11.6%]
- τ(O–H) ×4: 2.3% [2.2%]
- r(O–H) ×4: 46.0% [46.0%]
- Tyr16 r(O–H) alone: 34.6% (ρ = −0.588)
- Proton-locked (H−O_donor fixed in Cartesian): all four donors 51.9%; Tyr16 37.0%; Asp103 11.6%; direct donors 49.2%; indirect donors 3.4%
- O···O + H···O: 54.3%
- Full D–H···A triangle: 65.9%
- Proton-locked + O···O: 67.3%
- All 24 coordinates: 86.1%

**DFT structures (probe fixed, −5 / +5 MV/cm; F₀ = −30.6 MV/cm, so −5 is the stronger field):**
- Tyr16 r(O–H) +0.0300 / −0.0295 Å (linear ±0.0298)
- Tyr16 O···O +0.035 / −0.028 Å
- Tyr16 H···O +0.001 / +0.011 Å
- Tyr16 ∠O–H···O +2.9 / −4.3°

**Limits:**
- Harmonic, classical, frozen-boundary 62-atom cluster.
- The Hessian is not certified: eig0–2 HVP fail. The secant correction leaves these results essentially unchanged, but it only corrects the four tested directions, so this is weak evidence.
- No independent field-gradient check exists: `effective_field_gradient.npy` is identical to the analytic gradient.
- The nuclear versus electronic split of the field gradient is not available.
