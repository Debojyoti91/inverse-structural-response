# Gap assessment: can the archive answer all three questions without new QM?

> **Erratum (2026-10-26, Phase 2).** The Case-3 statements below about Stage-17 pole margins (5.43 and 4.03, "roots beyond a pole", "the margin rule flags only 2 of 4") are wrong: the margins are 5.43e-8 and 4.03e-5, and the frozen rule flags 4 of 4 pole-attributed paths. See `ERRATUM_PHASE1.md` and `POLE_RULE_VALIDATION.md`. The text below is otherwise unchanged Phase-1 content.

Written 2026-10-26. Zero QM. Claim IDs refer to `EVIDENCE_LEDGER.csv`.

## Short answer

**Yes. All three questions can be answered from existing calculations.**
- The core evidence of each case is already VERIFIED: closures, energies, the pole structure, the benchmark minima and the retention test.
- What remains is zero-QM reconstruction:
  - mode characters;
  - an atom-resolved gradient map;
  - a recomputation of the retention screen;
  - re-reading of root and guard records;
  - figure assembly.
- **No missing calculation is indispensable.**
- One optional QM check would strengthen Case 1: a PBE0 single point at the two triazine endpoints, about 0.1–0.2 core-h. It addresses method-dependence, not whether ISR worked.

| Case | Question answerable now? | VERIFIED core | Still SOURCE-REPORTED or INCONCLUSIVE | New QM needed? |
|---|---|---|---|---|
| 1 | **Yes** | C1-01…C1-09, C1-12…C1-14 | C1-10 (single-scale f⁻ gradient), C1-11 (no cross-method endpoint check), C1-15…C1-17 (replicates not re-read), C1-03 hash check | No. PBE0 endpoint SPs are optional |
| 2 | **Yes for mechanism and energetics; mode labels pending** | C2-01…C2-03, C2-05, C2-07…C2-11, C2-13, C2-15 | C2-04 (mode characters), C2-06 (retention not recomputed), C2-12 (ratio definition) | No |
| 3 | **Yes** | C3-02…C3-10, C3-13…C3-16, C3-21, C3-22 | C3-11, C3-12, C3-18 (Stage-12 analyses not re-run), C3-20 (guard sensitivity) | No |

---

## Case 1 — does ISR work?

**Available and verified.**
- Full 21-mode ISR-1 solution reproduced from K and J to 3×10⁻¹⁷.
- Independent QM endpoints for both signs close at 0.55 % and 1.57 % of target.
- QM/harmonic energy 0.9998 and 0.9995.
- Pre-registration order confirmed by timestamps.
- Second-order counterpart available (hydroxymethyl ISR-2: KKT residual 3.5×10⁻¹⁸, QM closure −0.71 meV).

**Gaps.**

| Gap | Kind | Fix | QM? |
|---|---|---|---|
| Freeze-hash match of `STAGE23_CRITERIA.md` not checked today | provenance | compare its SHA-256 with `stage23/freeze/FREEZE_SHA256.json` | no |
| Endpoint f⁻ values read from result JSON, not from raw Multiwfn output | provenance depth | re-parse the endpoint charge files. Never rebuild orbital energies from PySCF iteration logs (DIIS-extrapolated LUMO gotcha) | no |
| f⁻ gradient at a single finite-difference scale (0.003 Å) | numerical | closure at 0.55–1.6 % already bounds its effect on this target. A two-scale J_f would need about 54 new stencil points | **optional** |
| No cross-method check at the 1,2,4-triazine endpoints | method | 2 neutral + 2 cation PBE0 SPs + Multiwfn | **optional, ~0.1–0.2 core-h** |
| Prospective replicates (Stage 28) not re-read | completeness | extract the 1,2,3-triazine and 1,2,5-thiadiazole scalar records | no |
| No conventional optimiser on the scalar target | comparison | not needed: ISR-1 ≡ first exact-Hessian SQP step (identity); the CCO comparison exists for the coupled target and the pooled 8/9 vs 7/9 | no |

**Risk to the conclusion:** low. The question "does the predicted displacement reach the target, at the predicted cost, under independent QM?" is answered for both signs. The honest scope is the linear regime of a purposively chosen molecule, with a prospective replication (Stage 28) in the same descriptor class.

## Case 2 — what does ISR teach?

**Available and verified.**
- Property gradient J, Hessian K, normal modes N and Cartesian Hessian are stored.
- Exact zero coupling of the 6 out-of-plane modes.
- Compliance distributed over 6 in-plane modes (90 %).
- Energy share = compliance share.
- The displacement projects onto ∠N1–N2–C3 (2.038°).
- QM retention 0.00789 vs 0.00796 e.
- Actuator energy and force within 1–4 %.
- IP cross-talk split into an odd part (= first-order prediction) and an even part (second order).

**Gaps.**

| Gap | Kind | Fix | QM? |
|---|---|---|---|
| Physical character of modes 3, 18, 10, 9, 11, 4 (which ring deformations) | interpretation | project each column of N onto redundant internal coordinates (ring angles, bonds); report PED-type weights | no |
| Which atoms carry the f⁻ gradient | interpretation | per-atom norms and in-plane directions of `gcart_fminus` | no |
| Retention r = 0.796 and the ranking read from the screen, not recomputed | verification | recompute r = (∇c·K⁻¹J)²/[(∇c·K⁻¹∇c)(JᵀK⁻¹J)] with Wilson B rows in mode space | no |
| Denominator of the Stage-25 certification energy ratio (0.995 / 1.004) | definition | read `stage25/s25_qm.py`; report both ratios with definitions | no |
| A "what is learned" comparison with hydroxymethyl (soft vs stiff compliance) | context | already VERIFIED; figure only | no |

**What Case 2 cannot answer with the archive.** Whether the f⁻ inverse response is the cause of any chemical selectivity change. Stage 27 showed it gives the sign only. This is a scope limit to state, not a gap to fill.

## Case 3 — when should we trust ISR?

**Available and verified.**
- ISR-1 pass / ISR-2 fail at both signs.
- No electronic event; W two-scale stable; poles stable to W(0.006).
- Pole structure (+2.203 / −3.919, beyond the linear multiplier 6.830).
- Root margins 0.0204 / 0.0070; condition numbers 3.9×10³ / 1.5×10⁴; inflation 2.15 / 2.60.
- The torsion's W/K ratio is 4.7× any other mode.
- Nonlinear constrained-QM minima: a conformational 60° rotation at −0.05 eV, local at +0.05 eV.
- ISR-1 energy excess +135 % / +11 %.
- Recurrence in Stage 17 (four pole/locality failures with nonlinear references).

**Gaps.**

| Gap | Kind | Fix | QM? |
|---|---|---|---|
| Mirror parity of the pole tuning modes (quoted −1.000) | verification | build the R0 mirror operation; project the tuning eigenvectors | no |
| "Global surrogate minimum" (6 Sturm roots, 329 SLSQP starts) | verification | re-read `stage12/model/stationary_roots.json` and `global_optimization.json`; optionally re-run the polynomial root count (pure algebra) | no |
| Separation of methylaminyl from the 17 passing cases | verification | recompute pole margin, cond and inflation for all 10 Stage-11 radicals from stored K, b, W | no |
| **Sensitivity of the frozen Stage-13 guard** | **open scientific point** | apply the frozen thresholds (margin < 0.1; cond > 1000; \|q₂\|/\|q₁\| > 1.5) to the 16 Stage-17 ISR-2 candidates (`stage17/run/radicals/*/candidates.json` store these metrics and `poles_between_zero_and_lambda`). This is an out-of-sample test: the guard was frozen 2026-10-09, Stage-17 QM came later | no |
| A guard that fails to flag beyond-pole roots (methyloxidanyl +0.05, margin 5.43; ethyl +0.05, 4.03) | possible negative finding | follows from the row above; must be reported whatever the result | no |

**Risk to the conclusion:** low for the mechanism and for "higher order is not automatically safer". It is moderate for any claim that a pre-QM diagnostic reliably flags such failures: that claim is INCONCLUSIVE until the Stage-17 guard check is done, and it may turn out negative.

---

## Is any missing calculation indispensable?

**No.** Each question can be answered at manuscript level with existing data plus zero-QM post-processing (`ANALYSIS_PLAN.md`).

Optional QM that would strengthen, but not decide, the cases:

| Optional item | Strengthens | Approx. cost | Recommendation |
|---|---|---|---|
| PBE0-D3(BJ)/aug-cc-pVDZ SPs + Multiwfn at the two triazine ISR-1 endpoints and R0 | Case 1 cross-method robustness (Stage 28 shows f⁻ shifts of 3–5 % between functionals) | ~0.1–0.2 core-h | worthwhile if a referee is likely to ask; not required |
| Two-scale (0.006 Å) f⁻ gradient for the triazine | Case 1 numerical provenance | ~1–2 core-h (54 points, each with neutral + cation SCF + Multiwfn; rough estimate from the Stage-23 rate of 0.0096 core-h per SCF, not measured for this task) | not needed: the closure already bounds the error |
| Stage-31 D1 actuator-selection test (prepared and frozen, not run) | a **different** question (does retention-ranked selection beat heuristics?) | 6.8 central / 17.3 UB | **not needed for these three cases**. It must not be presented as Case-2 evidence |

## Points that must not be overstated

1. Case 1 demonstrates the full first-order ISR solution in a linear regime. It does not show superiority over conventional constrained optimisation (CCO 8/9 vs ISR 7/9; ISR-1 ≡ first SQP step).
2. Case 2 is compliance analysis inverted. The QM-confirmed retention and actuator predictions are the empirical content; the mathematics is established.
3. Case 3's pre-QM detectability is descriptive (one fully diagnosed radical). The prospective guard has never been observed to fire.
4. No population claim is made. Case-level ISR-2 validations number tens of radicals. The 418 matched radicals are not ISR validations.
5. No Stage-31 number is used as full-ISR evidence.
