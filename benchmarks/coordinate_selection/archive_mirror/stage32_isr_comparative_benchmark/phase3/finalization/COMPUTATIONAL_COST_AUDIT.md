# Computational cost audit

Accounting convention (frozen): allocated core-h = measured unit wall time × 4 threads / 3600, including all failed, replicated and diagnostic work. Process CPU time is reported separately and never substituted. Sources: `data/COST_LEDGER.csv`, `phase3/runs/*/record.json`, `stage28/phaseB/run/ledger.jsonl` (historical inputs).

## 1. Stage-32 Phase-III validation campaign (VERIFIED)

| Component | Units | Allocated core-h | Share |
|---|---:|---:|---:|
| Fresh reference checks | 2 | 0.1873 | 6.3% |
| Candidate validations | 16 | 2.2069 | 74.7% |
| Numerical replicas | 4 | 0.5592 | 18.9% |
| **Total** | **22** | **2.9533606945** | 100% |

- Process CPU 2.707 core-h (CPU/allocation 0.917). Serial wall 0.738 h (01:18:49–02:03:11 UTC). 289 SCF solves (130 property, 150 optimizer, 9 atomic-guess).
- Per candidate unit: 0.119–0.157 core-h, 4–9 optimizer steps.
- Against plan: 65% of the 4.559 central estimate, 26% of the 11.398 conservative estimate, 23% of the 13 core-h ceiling. No watchdog, budget stop or technical failure occurred.
- By molecule: acrolein 1.573, vinylacetylene 1.380 core-h.

## 2. Per-method deployment replay (frozen definition: 2 references + the method's 4 selected units; excludes historical derivatives and the benchmark-only oracle and replica units)

| Method | Replay core-h | Successes | Core-h per success |
|---|---:|---:|---:|
| ISR / compliance | 0.7102 | 4 | **0.178** |
| Normalized gradient | 0.7445 | 2 | **0.372** |
| Chemistry-FG | 0.7285 | 2 | 0.364 |
| Chemistry alternative | 0.7403 | 2 | 0.370 |

The factor of about 2 per success is **entirely the success count**. The four ISR units (0.523 core-h) and four gradient units (0.557 core-h) cost almost the same.

## 3. End-to-end accounting including historical derivative inputs

Historical Stage-28 inputs, reused and not recomputed:

| Input | Acrolein | Vinylacetylene | Total | Needed by |
|---|---:|---:|---:|---|
| R0 optimization + R0 state (analytic neutral/cation gradients → J_IP) | 0.1451 | 0.1504 | **0.2955** | both selectors |
| Finite-difference neutral Hessian stencil (48 displaced gradients, 16 threads) | 0.3369 | 0.4487 | **0.7856** | ISR/compliance *selection*; in this experiment also the common setting calibration for every method |

| Accounting scenario (book-keeping, not a benchmark) | Core-h | Successes |
|---|---:|---:|
| ISR as run: inputs + Hessian + replay | 1.791 | 4 |
| Gradient as run: inputs + Hessian (used for its calibration) + replay | 1.826 | 2 |
| Gradient *selection* information only (no Hessian) + replay. **Not a tested pipeline** | 1.040 | (untested) |

**Interpretation.** For ISR the Hessian is the dominant information cost (0.786 core-h, more than its four validation units, 0.523). Gradient-only selection does not need it. But in this experiment every delivered clamp setting, including the gradient selector's, was calibrated with the same H/g model, so a Hessian-free gradient pipeline was **not tested**. Its target attainment without Hessian-based calibration is unknown. Therefore:

- **No lower total computational expense is established for ISR.** As run, the two pipelines cost the same (1.79 vs 1.83 core-h). A Hessian-free gradient pipeline might be cheaper by up to ~0.79 core-h for these two molecules, but its accuracy was not measured.
- The 2.9534 core-h validation cost is **not** the cost of the ISR method. It is the cost of an oracle-complete benchmark (all four candidates in each cell, plus references and replicas).
- Hessian cost grows with system size (an FD stencil needs 6N gradients). For 8-atom molecules it is small in absolute terms, but it is not free. No amortization or break-even point is measured.
