# Stage 31 — Streamlined ISR-CDFT molecular design: pipeline, historical validation and the prospective protocol

2026-10-22. **No QM has been run in Stage 31.** This document, the libraries, the frozen predictions and the code are hash-frozen in `freeze/FREEZE_SHA256.json` before any Stage-31 QM. The pipeline refuses to run any QM until `run/pilot/APPROVAL.json` (your release: ceiling, stop, groups) exists.

## 1. What is new, and what is not

**Not changed (reused verbatim, by import):**
- QM levels and functions: `stage30/g0` (verbatim Stage-27 `mol_rks`, `single_point`, `stability_lgeo`, geomeTRIC criteria);
- `p4.hessian_thermo` and `qrrho_dG`;
- the Stage-23 ISR setup (`s23_setup`) and the Stage-25 actuator analysis (`s25_actuator.analyse`);
- every E1 criterion (Stage-30 benchmark §3, with the P4 Amendment-3 stricter readings);
- the decomposition N = A + C + R.

No ML model is introduced. The only generalisation in the QM layer is the geomeTRIC constraint line, so that a second family can clamp its own actuator (angle or distance). For the triazine it is byte-identical to the frozen G0 text (regression R9).

**New, under `stage31/`:**

| Module | Role |
|---|---|
| `isr31/chem.py` | Tier 0 (isolated RDKit env): graph validation, atom map, protonation states, rotor-aware conformer starts, SA score, development-overlap guard |
| `isr31/units.py` | Unit runner, atomic results, checkpoint/restart, append-only ledger, budget-guarded scheduler |
| `isr31/cost.py` | Measured cost model (in-core vs direct SCF), strict reservation, `pmset` sleep accounting |
| `isr31/isr.py` | Adapters: actuator screen, family response (clamp ladder), Tier-1 prediction, reference gate |
| `isr31/decomp.py` | Exact decomposition with an identity check and physical-consistency checks |
| `isr31/certify.py`, `classify.py`, `evidence.py` | V1–V7, verdicts, outcome classes, continuous metrics, distinct-minimum populations |
| `isr31/workflow.py` | Tier 1/2/3 planning and gates |
| `isr31/reference.py` + `isr_setup_wrapper.py` | A new family's own ISR reference |
| `isr31/arms.py` | Fair-comparison replay |
| `isr31/cli.py` | Commands: `build`, `project`, `drive`, `report`, `dryrun` |
| `tools/integrity31.py` | Read-only integrity check (writes only under `stage31/run/integrity/`) |

## 2. Pipeline (Parts A and B)

| Tier | Units | Purpose | Gate to the next tier |
|---|---|---|---|
| 0 | none (RDKit) | Validity, mapping, protonation states, starts, development overlap, SA score, tautomers | valid, and no development overlap |
| 1 | `T1_<id>_s<k>`: L_geo optimisation of each start (no SP, no stability); `T1SP_*`: L_E SPs only for distinct starts within 3 kJ/mol | Relaxed neutral, actuator c_X; ISR prediction Δc, ρ, A_pred = s_B·Δc | always (the pilot is exhaustive through Tier 2) |
| 2 | `T2N_<id>`: neutral state checks. `T2_<id>_<site>_s<j>`: cations from every distinct neutral rotamer family within 10 kJ/mol | δ, N, Tier-2 class, uncertified E1/E2 flag | E1-eligible: target met and ρ ≥ 0.5; plus the predeclared negative control |
| 3a | `CFN_*`, `CS_*`, `CF_*` (L_E + L_M), all-or-nothing per candidate | Determinate A, C, R | determinate decomposition and V4 PASS → 3b |
| 3b | `PB_*`, `HS_*` (3 Hessians), `RP_*` (replica) | V3 RESOLVED, V5, V6, V7 | — |

**Efficiency rules** (each validated on saved data or frozen before data)

| Rule | What it does | Basis |
|---|---|---|
| E-1 | Tier-1 conformer ranking at L_geo; L_E SPs only for distinct starts within 3 kJ/mol | 12/12 Stage-30 pairs choose the same conformer. The largest L_geo-vs-L_E shift is 0.85 kJ/mol where the gap is small (R7) |
| E-2 | No L_geo stability or L_E on non-kept Tier-1 starts | Kept species get both at Tier 2 |
| E-3 | Tier-1 ISR evaluation needs only the relaxed neutral actuator value | — |
| E-4 | Tier 3 runs the counterfactual block first and gates certification on it | The Option-3 pattern: the cheapest decisive step comes first |
| E-5 | Completed QM is never repeated. Historical records satisfy units as REUSED (0 core-h); the triazine parent comes entirely from Stage 27 / P4 records | — |
| E-6 | Conformer families seed cations; starts that relax into the same minimum are deduplicated (permutation-invariant geometry, ΔE ≤ 0.05 kJ/mol) before any population | Fixes the A4 defect |

**Robustness**
- `result.json` is written atomically, once.
- An interrupted unit leaves no result. Its partial directory is moved to `run/_incomplete/`, and the unit restarts from its start geometry.
- FAILED_TECHNICAL is recorded and never retried automatically.
- Ledger: wall, CPU, threads, allocated core-h (binding), CPU core-h, CPU/wall, start/end times.
- Sleep: `cost.pmset_events` / `sleep_overlap_s` separate sleep-inflated wall time; units with CPU/wall < 3.0 are flagged.
- AC power is required for every launch.
- Strict reservation: spent + reserved + projection ≤ stop.

**Measured cost model** (`cost.fit_model`, 85–93 Stage-30 units)
- step ∝ nbf_svp^2.90;
- stability ∝ nbf_svp^3.34;
- in-core aug SP ∝ nbf_aug^3.07;
- direct-SCF SP: separate prefactor, 3.1× the in-core curve. The boundary is nbf_aug⁴ bytes ≤ 20 GB, i.e. 376 bf;
- Hessian ∝ nbf_svp^3.85;
- steps: relaxed 11 / p90 17; clamped 11 / 15.

It reproduces measured P4/P2 units with a median ratio of 1.02, every unit within 0.84–1.11 (R8).

## 3. Historical validation (Part C): `tests/test_regression.py`, 39/39 PASS, saved data only

| Quantity | Reproduced | Frozen |
|---|---|---|
| s_B (Stage-27 ladder, central difference) | −5.3034 | −5.3034 |
| Δδ⁺(+2.561°), τ | −13.31, −6.65 | −13.31, −6.66 (frozen rounding) |
| Triazine ISR actuator (Stage-25 analysis via the adapter) | ∠N1–N2–C3, r 0.7956, Δθ* 2.561° | same |
| L21 Δθ_par | +1.691° | +1.691° |
| L21 N / A / C / R | −17.279 / −9.329 / −7.577 / −0.373 | identical to 10⁻⁹ |
| L21 γ (B3LYP / PBE0) | 0.540 / 0.529 | identical |
| L21 frozen E1 | **E1 (PASS)**, class E1. All physical-consistency checks hold | E1 (PASS) |
| P5 (Stage 28, vs M) | A −5.302 (AGREE with −5.197), N −2.970, ρ 0.383 PARTIAL, Q3 PARTIAL → **GEOMETRIC_CONTRIBUTION_ONLY** | same |
| P5 C and R | **not identified**: no M clamp units exist. Only A, N and rest = N − A are reported | — |
| P2 19-candidate screen | all 19 N_par, Tier-2 classes and flags exact; E1 flag 0/19, E2 flag 7/19 | same |
| Invalid A4 population value | excluded (`EXCLUSIONS.json`). Distinct-minimum logic gives one N1H⁺ minimum and N −17.279; the frozen −15.56 is +RT ln 2 off | file preserved |

**Pipeline mechanics: `tests/test_pipeline_dryrun.py`, 35/35 PASS (mock backend, scratch directories)**
- refusal without approval;
- full Group-1 and Group-2 flows;
- re-run repeats nothing;
- an interruption preserves completed results byte-for-byte and resumes the partial unit;
- failure isolation without retry;
- strict reservation;
- the Group-2 reference gate, in both pass and fail paths;
- reuse at zero cost;
- sleep accounting;
- the decomposition identity and the inconsistency detector;
- certification for a σ = +1 family;
- the arms-replay accounting.

## 4. Prospective groups (Part D) — frozen

**Leakage guard.** Every Stage-31 molecule's InChIKey is checked against the Stage 26–30 registry (D0–D3, L01–L24). L21, P5, T6, M, the 19 P2 candidates and L15/L22/L24 are development evidence: they cannot appear and are never counted. All 14 Stage-31 molecules pass.

### 4.1 Group 1 — new 1,2,4-triazine designs (frame: parent, frozen Stage-30 constants)

| ID | Molecule | Role | Frozen prediction (additive development components; `library/group1/PREDICTIONS.json`) |
|---|---|---|---|
| T01 | 3-tBu-5,6-dihydrocyclobuta[e]-1,2,4-triazine | hypothesis | Δθ +3.11°, ρ 1.21, A_pred −16.5, N −18.5 (−22.1 with the L21 common-mode term), γ 0.89 → **E1** |
| T02 | 3-iPr-6,7-dihydro-5H-cyclopenta[e]-1,2,4-triazine | hypothesis | Δθ bracket 1.37–1.69°, ρ 0.53–0.66, N −8.5 to −13.7 → E1 if ρ ≥ 0.5 |
| T03 | 3-tBu-5,7-dihydrofuro[3,4-e]-1,2,4-triazine | hypothesis | Δθ +1.84°, ρ 0.72, A_pred −9.8, N −19.0, γ 0.51 → E1 additive / E2 with the common-mode term (boundary) |
| T04 | 3-cyclopropyl-6,7-dihydro-5H-cyclopenta[e]-1,2,4-triazine | open question | No prediction (cyclopropyl ipso sign unknown) |
| T05 | 3-Me-6,7,8,9-tetrahydro-5H-cyclohepta[e]-1,2,4-triazine | geometry negative control | Δθ +0.32°, ρ 0.13, N −2.0 → never E1 |
| T06 | 3-OMe-6,7-dihydro-5H-cyclopenta[e]-1,2,4-triazine | chemistry negative control (Tier 3a mandatory) | Δθ +0.75°, ρ 0.29, N −14.4, γ 0.27 → **E2** |

**Group-1 notes**
- Tier 0: all valid, with no tautomer issue (T02 lists only an exocyclic-methylene NH form). The T01 small fused ring is flagged.
- Realizability (PubChem): T01–T04 and T06 have no record; T05 is registered. T01 is class (iv); the others are (ii) by ring-system precedent (`library/REALIZABILITY.json`).
- **Matched reference:** L23 (Stage-30, reused) for the tBu–annulation members. This gives a labelled estimate only; no matched clamp set is planned.

### 4.2 Group 2 — pyrimidines (a genuinely distinct family)

**Why pyrimidine** (zero-QM comparison):

| Family | Two distinguishable sites? | Lever adjacent to a site? | Realizability | Function beyond the gas phase | Verdict |
|---|---|---|---|---|---|
| **Pyrimidine (4-substituted)** | N1 (para to C4) vs N3 (ortho); the parent is symmetric, so δ(parent) = 0 is an exact reference | Yes: a C4 substituent sits directly next to N3 | Every member is registered (CAS, patents; 4-Me-pyrimidine has PubMed links) | N1 vs N3 acceptor/protonation selectivity of 4-substituted pyrimidines (hinge binders, regioselective N-alkylation) | **chosen** |
| 1,2,3-Triazine | N2 vs N1/N3 | No: N2 is flanked by N1/N3, so only remote levers exist | Fewer derivatives | weak | rejected |
| Pyridazine / pyrazine | Equivalent in the parent; substitution confounds both the lever and the site | yes | good | moderate | rejected (no clean frame) |
| Quinazoline / cinnoline | yes | yes | good | good | rejected for the pilot (larger: about 2–3× the cost per unit) |

**No numerical transfer from the triazine.**
- The family's actuator, Δc*, s_B, τ and parent values come only from its own reference: `isr31/reference.py`, R1–R4, about 4.6 core-h.
- The ISR target is +0.010 e in f⁻ at N3 (the Stage-23 application-C definition). It is fixed at the target site by protocol; the automatic max-f⁻ atom is recorded.

**Reference gate (all clauses required)**
- the actuator screen's top single coordinate has retention ≥ 0.5;
- \|Δδ⁺\| ≥ 3 kJ/mol;
- PBE0 has the same sign, with u_meth < ½\|Δδ⁺\|;
- linearity Δδ⁺/(−Δδ⁻) lies in 0.5–2;
- \|Δδ⁺\| ≥ 3u_num;
- the parent symmetry \|δ_rel(N3−N1)\| ≤ 0.1 kJ/mol.

**If the gate fails, Group 2 stops.** No candidate is judged, and "no functional actuator in pyrimidine at this level" is the reported result.

| ID | Molecule | Role | Frozen prediction (sign of Δc only if the actuator is ∠C2–N3–C4) |
|---|---|---|---|
| Q00 | pyrimidine | family parent (reference only) | — |
| Q01 | 4-methylpyrimidine | hypothesis | + small |
| Q02 | 4-tert-butylpyrimidine | hypothesis | + largest |
| Q03 | 6,7-dihydro-5H-cyclopenta[d]pyrimidine | hypothesis | − (low confidence; Mills–Nixon) |
| Q04 | 5,6,7,8-tetrahydroquinazoline | geometry negative control | ≈ 0 |
| Q05 | 4-(trifluoromethyl)pyrimidine | geometry negative control (opposite) | − |
| Q06 | 4-methoxypyrimidine | chemistry negative control (Tier 3a mandatory) | −; not E1 |
| Q07 | 4,5-dimethylpyrimidine | matched reference for Q03/Q04 (never in Tier 3 or the counts) | + small |

### 4.3 What counts as independent validation (predeclared)

- **Primary:** a frozen-criteria **E1 (PASS)** in a Group-1 hypothesis molecule (T01–T04) or a Group-2 hypothesis molecule (Q01–Q03). Group 2 counts as cross-family generalisation only if its reference gate passed.
- **Mechanistic, continuous:** H_A accuracy \|A − A_pred\| for every determinate counterfactual, including the controls. A family's H_A is supported if AGREE holds in ≥ 2 counterfactuals, and is falsified if DISAGREE in ≥ 2.
- **Specificity:** an E1 in a negative control (T05, T06, Q04–Q06) counts **against** the design rule.
- **Never counted:** E2 successes, development molecules, matched references, post hoc additions, any molecule chosen after QM.
- **Failures are preserved.** Every candidate is reported with its Tier-2 class and, where run, its certification. Nothing is replaced.

## 5. Criteria and measurements

- **Frozen threshold outcomes:** Tier-2 classes and flags; V1–V7 and the E1 verdict (PASS / FAIL / NOT DETERMINABLE); the benchmark outcome class.
- **Group 2:** identical rules with the family's own τ = ½Δδ⁺ and σ = sign(Δδ⁺).
- **Continuous, always reported alongside:**
  - Δc observed vs predicted (sign, and additive value where frozen);
  - ρ;
  - A − A_pred and the relative error;
  - the effective slope A/Δc;
  - γ (B3LYP and PBE0);
  - N, C, R and rest;
  - method spread;
  - u_num;
  - thermal shifts;
  - conformer gaps.

  The 50 % geometric-share threshold is never the sole conclusion.

## 6. Fair comparison (Part E): `isr31/arms.py`, replay on the exhaustive Tier 1–2 data

| Arm | Information | Pays |
|---|---|---|
| CHEM | Hansch σ_m/σ_p and annulation features; conjugate Bayesian model, prior from Stage 26–30 development data only, updated on paid results | Tier 1 + 2 per pick, + 3a/3b for eligible picks |
| GEOM | Ring-angle opening at the target N (a chemist's heuristic, no ISR) | Tier 1 for all, Tier 2 in that order, + Tier 3 |
| ISR | A_pred, ρ, p₁ (P(target) × 1[ρ ≥ 0.5] × P(γ ≥ 0.5)); remainder prior 0 ± 6 kJ/mol, updated | **The ISR-guidance cost** (G1: the historical triazine setup + ladder, 3.43 core-h; G2: the measured reference) + Tier 1 for all + Tier 2 by p₁/c₂ + Tier 3 |
| RAND | none (conventional direct screening in random order) | Tier 1 + 2 per pick, + Tier 3 (expected over permutations) |
| EXH | — | everything (the reference) |

**Endpoints**
- functional-target successes and E1 successes, each against cumulative core-h;
- budget-matched yields at 25/50/75/100 % of the exhaustive cost;
- core-h to the first success;
- successes per candidate and per core-h.

**Leakage control**
- Priors are fitted only on development data frozen here.
- No arm sees a result before it has paid for it.
- Group-2 ISR uses only its own reference.

**What the pilot can and cannot show**
- With 6 + 7 candidates, the comparison is **descriptive only**; no superiority claim is possible.
- **Genuine superiority** requires a separately frozen prospective library large enough for about ≥ 10 E1 successes in total, with:
  - ISR E1 yield per core-h ≥ 2× CHEM, with the bootstrap lower 95 % bound > 1;
  - ≥ 2 E1 found by ISR;
  - H_A AGREE in ≥ 80 % of the counterfactuals;
  - replication in a second family.

  At the pilot's projected E1 base rate, that means roughly 60–120 candidates, decided after the pilot.

## 7. Execution plan, budget and stop / expansion rules

**Projection** (`run/PILOT_PROJECTION.json`; measured rates; central / high allocated core-h):

| Block | Central | High |
|---|---|---|
| G2 reference (setup + actuator + ladder + parent Hessians) | 4.6 | 6.0 |
| Tier 1, G1 + G2 | 9.6 + 3.3 = 12.9 | 15.4 + 5.2 = 20.6 |
| Tier 2, G1 + G2 (exhaustive) | 29.1 + 9.0 = 38.1 | 44.7 + 15.5 = 60.2 |
| **Release 1 total** | **55.6** | **86.8** |
| Tier 3a + 3b, G1 (4–5 blocks, 2–3 certifications) | 38.8 | 68.3 |
| Tier 3a + 3b, G2 (3–5 blocks, 1–3 certifications) | 8.3 | 19.5 |
| **Release 2 total** | **47.2** | **87.8** |

**Release 1 (proposed for approval).** Priority order: G2 reference → Tier 1 G2 → Tier 1 G1 → Tier 2 G2 → Tier 2 G1 (library order).
- Recommended ceiling **65**, strict stop **64.5** (central + 17 %).
- Under the strict reservation, any unit that does not fit is NOT_RUN_BUDGET and reported. It is never dropped silently and never retried with altered settings.
- Built-in stops:
  - G2 reference gate failure stops Group 2;
  - Tier 3 is **not** part of Release 1.
- After Release 1: a zero-QM report covering
  - geometric predictions vs observed (the first prospective test of the frozen Δθ predictions);
  - Tier-2 classes;
  - the arms replay on Tier 1–2;
  - the measured costs and the Release-2 projection recomputed at measured rates.

**Release 2** (a separate approval): Tier 3a for E1-eligible candidates plus T06/Q06; Tier 3b for gate passes.

**Stop rules**
- budget;
- the reference gate;
- the Tier-3a gate per candidate (indeterminate or V4 FAIL → no certification);
- unit failures are recorded, not retried.

**Expansion (only on your decision)** is proposed only if all three hold:
- (a) ≥ 1 independently certified E1 in a hypothesis molecule;
- (b) H_A AGREE in ≥ 2 counterfactuals with no DISAGREE majority;
- (c) the controls behave (no control E1).

Otherwise the report recommends stopping or redefining the target.

**Execution conditions**
- 2 lanes × 4 threads;
- AC power, lid open, `caffeinate -i -m -s`;
- post-run `pmset` sleep check and `tools/integrity31.py verify`.
