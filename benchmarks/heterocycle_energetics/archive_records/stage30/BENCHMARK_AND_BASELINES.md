# Stage 30 — Benchmark, baselines and predeclared validation

These rules become binding when hash-frozen at P0. Every number below is fixed before any Stage-30 QM. The Stage-30 criteria are **new**: the Stage-28 criteria remain frozen and are reused only as a labelled continuity benchmark (§3.3).

## 1. Acquisition arms (compared, not assumed)

All arms act on the same frozen core library (19 single-lever candidates). They share the QM protocol and cost accounting. Tier costs per candidate are in `COST_PROJECTION.json`.

| Arm | Information used | Fidelity use | Order rule |
|---|---|---|---|
| A0 Exhaustive | — | Tier 1 + Tier 2 for all | none (ground truth) |
| A1 Random | none | Tier 1 + 2 per pick | uniform random (10,000 permutations) |
| A2 **Chemistry-only Bayesian** | family, position, Hansch–Leo–Taft σ_m/σ_p, a size class; **no geometry, no s_B** | Tier 1 + 2 per pick | P(N ≤ τ)/cost under the conjugate class-offset model (`MATHEMATICAL_FORMULATION.md §7–8`), updated after each pick; 2-pick seeded maximin start; 1,000 seeds |
| A3 Actuator-angle heuristic | Tier-1 θ for all | Tier 1 all → Tier 2 | descending Δθ_par (uses ISR's choice of coordinate, not s_B or a remainder model) |
| A4 **ISR-informed** | Tier-1 θ, s_B, strain, class prior on the remainder, updated | Tier 1 all → Tier 2 | p₁/c₂ (§8 of the formulation) |
| A5 Chemistry + generic geometry | A2 features + Tier-1 Δθ as an ordinary feature, no s_B, no decomposition prior | Tier 1 all → Tier 2 | as A2 |

**Contrasts:**
- A4 vs A2 is the question "does ISR guidance help?".
- A4 vs A5 is "does ISR's coefficient and decomposition add beyond having geometry as a feature?".
- A3 vs A4 is "does the quantitative ISR model add beyond knowing which angle to watch?".

**Replay.**
- Because A0 measures every candidate prospectively under one protocol, every other arm is evaluated by replaying its decisions on the A0 data. No QM is spent on choosing.
- An arm sees a Tier-2 result only after it has "paid" for it in the replay ledger.
- This removes measurement selection bias. Arm rules and seeds are frozen at P0.

**Learned models.**
- A2 and A5 use the same deliberately small conjugate Bayesian linear model (≤ 5 parameters) as A4's remainder model.
- A Gaussian process on 19 points with 4 development anchors is reported as a sensitivity only.
- No neural network, generative model or RL is used. Justification: n ≤ 24, and Tier-1 + Tier-2 exhaustive measurement costs about 17 core-h, so a model cannot pay for itself at this scale.

## 2. Metrics

- **Yield curves:** cumulative E1 (and E2) successes against cumulative allocated QM core-h, including every Tier-1 cost an arm incurs.
- **Summary metrics:** core-h to the first E1; E1 found at 25 % and 50 % of the A0 budget; area under the yield curve.
- **Mechanism metrics** over all certified candidates, not only successes:
  - \|A_par − A_pred\| (H_A);
  - rest by class;
  - the correlation of Δθ with rest (systematic cancellation).
- **Statistics:** n is small, so the pilot reports these descriptively, with permutation distributions for A1/A2 seeds. Only the final test (§5) is powered.

## 3. Predeclared validation criteria (Stage 30)

### 3.1 Per-candidate quantities and checks

| ID | Criterion | Rule |
|---|---|---|
| V1 | Geometry retention | ρ_par = (θ_X − θ₀)/2.561. Classes: SUSTAINED ≥ 0.5; WEAK 0.2–0.5; NONE \|ρ\| < 0.2; OPPOSITE ρ ≤ −0.2. ρ_ref reported for matched pairs. |
| V2 | Geometric term | A_par (θ₀-clamp counterfactual, Tier 3) RESOLVED and AGREE with A_pred: \|A − A_pred\| ≤ max(1.0, 0.25\|A_pred\|), same sign if \|A_pred\| ≥ 1 |
| V3 | Net functional effect | N_par(N2−N1) ≤ **τ = −6.66 kJ/mol** and RESOLVED. RESOLVED: \|N\| ≥ 1.0 and ≥ 3u_num; PBE0 same sign with \|N_PBE0\| ≥ 1.0; u_meth < \|N\|; all species pass state checks. |
| V4 | Mechanism | Geometric share γ = A_par/N_par ≥ 0.5, with A and N negative |
| V5 | Method agreement | \|N_B3LYP − N_PBE0\| ≤ max(1.0, 0.25\|N\|) and the same for A |
| V6 | Thermochemistry | ΔδG₂₉₈ has the sign of N_el and \|ΔδG₂₉₈\| ≥ 0.5\|N_el\|. The sign is robust at 250/298/350/400 K and under qRRHO. Electronic, PA and GB numbers are reported separately and never mixed. |
| V7 | Certification | All species pass V-state: L_geo stability, L_E gap ≥ 1 eV, mapping, planarity, no imaginary frequency > 30i, lowest of the declared conformer starts. Replica P(X)H₂⁺ from a seeded ±0.05 Å start reproduces E to ≤ 0.05 kJ/mol (u_num floor). |
| V8 | Realizability | Class (i)–(iv), reported and not gating. Flagship use requires (i) or (ii). |

### 3.2 Outcome classes (per candidate; first matching row)

| Class | Requires |
|---|---|
| **E1 GEOMETRY_MEDIATED_FUNCTIONAL_CONTROL** | V1 SUSTAINED, V2 AGREE, V3, V4, V5, V6, V7 |
| **E2 FUNCTIONAL_TARGET_CHEMISTRY_DRIVEN** | V3, V5, V6, V7, but V4 fails or V1 < 0.5 |
| E3 GEOMETRIC_CONTRIBUTION_ONLY | V1 ≥ WEAK, V2 AGREE, V3 not met |
| F_SETUP | validity failure (`CANDIDATE_SPACE.md §4`) |
| F_NONE | otherwise |

Every attempted candidate is reported with its class, including failures.

### 3.3 Continuity with Stage 28 (labelled, separate)

- For the annulation family, the frozen Stage-28 verdicts are recomputed against M exactly as written: ρ ≥ 0.5 vs M, N(X) ≤ −6.66 vs M, Q4.
- They are reported in a separate table and do not enter E1/E2.
- P5 and T6 keep their Stage-28 verdicts (GEOMETRIC_CONTRIBUTION_ONLY, NOT_DEMONSTRATED). They are development evidence, never prospective successes.

## 4. Controls against ordinary substitution effects and selection bias

1. **Exhaustive measurement of the frozen core** (A0). Arms differ only in order, so no arm benefits from measuring what it chose.
2. **Electronic-control family** (L17–L20). These measure how large ordinary site effects are. If L19 (6-CF₃) reaches τ by chemistry alone, the target is chemically easy, and E2 makes that explicit.
3. **Same-composition counterfactuals** (Tier 3). These separate the geometric term from everything else in each hit.
4. **Matched pairs:** P5/M, L21/L23, L22/L24 (P4). These isolate the annulation lever with the C3 group held fixed.
5. **Predictions frozen before data:** sign of Δθ per lever, A_pred = s_B·Δθ, class priors on the remainder.
6. **No replacement:** a failed or invalid candidate is never swapped for a better one.

## 5. Final independent test (after the pilot; separate approval)

**Question.** Does ISR-informed acquisition (A4) yield more E1 molecules per QM core-h than chemistry-only acquisition (A2), on chemistry it has never seen?

**Library L2.**
- Enumerated and frozen before A4/A2 are re-tuned on pilot data, from rules written at that time.
- Planned frame: disubstituted 1,2,4-triazines combining the C3, annulation and C5/C6 classes, plus one second scaffold family with an analogous N–N–C actuator (for example pyridazine or 1,2,3-triazine; to be chosen by a zero-QM actuator screen).
- Target size 80–120 candidates.

**Protocol.**
- Both arms run prospectively, each with an equal budget B (e.g. 25 % of the exhaustive cost).
- Overlapping picks are computed once and shared.
- A seeded random audit sample of 15 % of the unpicked candidates gets Tier 1 + 2 to estimate missed successes (recall).
- Every E1/E2 claim needs Tier-3 certification.

**Primary endpoint.**
- Ratio of E1 yields per core-h (A4/A2), with a bootstrap interval over the audit-corrected library.
- **Advantage claimed** only if the lower 95 % bound exceeds 1.0 and A4 also finds ≥ 2 E1 molecules.
- Otherwise: NO_ISR_ACQUISITION_ADVANTAGE (reported).

**Scale.** Detecting a 2× yield ratio needs successes in the double digits. If the pilot base rate of E1 is below about 1/19, the final test is unaffordable at this level of theory. The pilot gate then recommends stopping or redefining the target.
