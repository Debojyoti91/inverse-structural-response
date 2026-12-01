# Erratum to Phase 1 (2026-10-26)

## E1. Stage-17 pole margins and the "2 of 4" detection claim — FAIL

**What Phase 1 said** (`CASE_SELECTION.md` §5, `GAP_ASSESSMENT.md` Case 3, `EVIDENCE_LEDGER.csv` C3-21, `POLE_RULE_PREDECLARATION.md` disclosure):
- methyloxidanyl +0.05 eV has pole margin 5.43, and ethyl +0.05 eV has 4.03;
- their roots lie "beyond a pole";
- the frozen margin rule (< 0.1) would therefore flag only 2 of the 4 pole-attributed Stage-17 failures.

**What the archived data say** (`stage17/G5/path_table.csv`, `stage17/run/radicals/*/candidates.json`; recomputed to 3×10⁻¹² in `results/pole_rule_stage17.json`):

| Path | Pole margin | `poles_between_zero_and_lambda` |
|---|---|---|
| methyloxidanyl +0.05 | 5.43×10⁻⁸ | 0 |
| ethyl +0.05 | 4.03×10⁻⁵ | 0 |
| cyanomethyl +0.05 | 3.44×10⁻⁴ | 0 |
| cyano(methyl)aminyl +0.05 | 5.63×10⁻³ | 0 |

All four margins are below 0.1, so **the frozen rule flags 4 of 4**. No selected root lies beyond a pole.

**Cause.** My Phase-1 one-line printout truncated each field to six characters (`r['ISR2_pole_margin'][:6]`). That cut off the `e-08` and `e-05` exponents. The archive is correct; the error is mine.

**Consequences.**
- The "2/4" statement and the "beyond a pole" explanation are withdrawn.
- The `POLE_RULE_PREDECLARATION.md` disclosure section repeats the wrong statement. The file is immutable, so the statement stands there as written. The predeclared rule, inputs and outcome definitions do not depend on it.
- The Phase-1 files are not rewritten. A banner at the top of `CASE_SELECTION.md` and `GAP_ASSESSMENT.md` points here.
- The corrected detection result is in `POLE_RULE_VALIDATION.md`:
  - sensitivity 6/9 and specificity 5/6 on the primary outcome;
  - 4/4 for the pole-attributed paths.
- The memory note for this project was updated.

## E2. Minor precision notes (no change of conclusion)

- **"43 %."** The −0.05 eV benchmark energy is 42.5 % of the ISR-1 QM energy (0.0027046 / 0.0063628 Eh). Stage 12 rounds this to 43 %.
- **Triazine displacement.** "rms 0.0093 Å, max atom 0.019 Å" are Eckart-frame values of N·Q. The Stage-23 records use an unweighted Kabsch alignment and give 0.00905 / 0.02069 Å. Both are valid under their own definitions (ledger P2-03).
- **Stage-25 certification ratio.** The denominator inferred in Phase 1 is now confirmed from code: ½qᵀKq of the realised, Eckart-projected structure (ledger C2-12).
