# Stage 30 P2 — Amendment 1 (pre-result operationalisation of the frozen core screen)

Written 2026-10-21 after your P2 release (ceiling 25.0 allocated core-h; strict reservation at 24.5) and **before any P2 QM**.
- No threshold, candidate, sign prediction, reference value or success definition of `PILOT_PLAN_AND_COST.md`, `BENCHMARK_AND_BASELINES.md` or `G0_CRITERIA.md` is changed.
- Items marked [OP] fix points those documents left open.
- Hash-frozen with the P2 and replay code in `p2/freeze/FREEZE_SHA256.json` before the first P2 unit.

## 1. Candidates and denominators

- **The 19 frozen core singles:**
  - C3: L01 Me, L02 tBu, L03 SiMe₃, L04 Ph, L05 F, L06 OMe, L07 Cl, L08 SMe, L09 NH₂, L10 CN, L11 CF₃;
  - annulation: L12 cyclobuta, L13 cyclohepta, L14 benzo, L16 5,7-dihydrofuro[3,4-e];
  - electronic controls: L17 6-Me, L18 5-Me, L19 6-CF₃, L20 5-CF₃.
- L15 and L21–L24 are not run.
- Every outcome class, including INVALID, FAILED_TECHNICAL and NOT_RUN_BUDGET, stays in the 19-candidate denominator.

## 2. Tier 1 (neutral) — G0 records reused, 11 new

- The neutral records of the eight G0 probes are reused unchanged: same protocol, frozen G0 code.
- New neutral units: L01, L06 (2 starts), L07, L08 (2 starts), L10, L11, L16, L17, L18, L19, L20. They use the identical L_geo + stability + L_E protocol and the G0 validity rules: stable, gap ≥ 1 eV, graph preserved, ring planarity ≤ 0.10 Å. The lowest-L_E start is kept.
- **[OP] L16 second start:** the only alternative envelope of the 5,7-dihydrofuro ring is the mirror image of the first, a symmetry-equivalent structure. One start is therefore used, and this is recorded.
- **[OP] Matched references:** C3 → parent (3-H); annulation (L12–L14, L16) → M (θ_M = 118.05659942°), with the parent view also reported; electronic controls L17–L20 → parent.

## 3. Tier 2 (cations N1H⁺, N2H⁺)

- **Start geometry** (frozen rule "from the lowest neutral conformer"): the kept neutral L_geo geometry, with the proton added by the Stage-27 `attach` rule (N–H 1.02 Å along the external bisector of the ring angle at the site).
- **[OP]** For L06 and L08, the second neutral start also seeds a second cation start, if its converged neutral differs from the kept one by more than 0.1 kJ/mol in L_E. Otherwise no distinct second start exists, and this is recorded. The lowest-L_E cation is kept.
- **Protocol:** charge +1, identical to Tier 1. Then L_geo stability and a B3LYP-D3(BJ)/aug-cc-pVDZ single point.
- **Cation validity (Stage-28 mapping rule):**
  - the heavy-atom bond graph is preserved;
  - the proton is on the intended N (d ≤ 1.10 Å, and closer to it than to any other heavy atom);
  - stable;
  - gap ≥ 1 eV;
  - triazine ring planarity ≤ 0.10 Å.
- **Observed quantities** (kJ/mol, electronic, L_E//L_geo; 2625.4996 kJ/mol per Eh):
  - δ(X; N2−N1) = E(XH⁺_N2) − E(XH⁺_N1);
  - **N_par(X) = δ(X) − δ(tz)**, with δ(tz) = −11.0721 from the Stage-27 tzH1/tzH2 records (reproduced in P0);
  - for annulation candidates also N_M(X) = δ(X) − δ(M), with δ(M) = −9.6747 from the Stage-28 MH1/MH2 records;
  - cation angles θ(XH⁺_N1) and θ(XH⁺_N2).
- **Labelled estimates, never decompositions:** A_pred = −5.3034 × Δθ_par, and rest_est = N_par − A_pred. Exact A/C/R needs the Tier-3 counterfactual clamps, which are not run.

## 4. Tier-2 outcome classes (no E1/E2 claim at this tier)

| Class | Rule (valid neutral and both cations) |
|---|---|
| APPARENT_TARGET_MET | N_par ≤ −6.66 |
| APPARENT_PARTIAL | −6.66 < N_par ≤ −1.0 |
| APPARENT_NONE | \|N_par\| < 1.0 |
| APPARENT_OPPOSITE | N_par ≥ +1.0 |
| INVALID_NEUTRAL / INVALID_CATION / FAILED_TECHNICAL / NOT_RUN_BUDGET | as named |

**Certification flags:**
- **E1_CANDIDATE (uncertified):** APPARENT_TARGET_MET and ρ_par ≥ 0.5 and A_pred/N_par ≥ 0.5.
- **E2_CANDIDATE (uncertified):** APPARENT_TARGET_MET otherwise.
- Neither flag is a certification. E1/E2 require V2 (clamp decomposition), V5 (PBE0), V6 (thermochemistry) and V7 of the frozen benchmark, i.e. Tier 3, which is **not run**.

## 5. Minimum check (your instruction for apparent successes) [OP]

- **Who:** every APPARENT_TARGET_MET candidate, in increasing N_par order.
- **What:** analytic L_geo Hessians (`hessian_thermo`, verbatim from Stage 27) of the neutral, N1H⁺ and N2H⁺.
- **VERIFIED_MINIMUM** if no imaginary frequency > 30i cm⁻¹ (one 0–30i mode is reported as noise, per the Stage-28 rule). Otherwise NOT_A_MINIMUM, which is reported and never reclassified as stable.
- **Lower-priority diagnostic block** (only if budget remains): neutral Hessians for L02, L03 and L12, the levers you singled out, when not already covered above.
- Thermochemistry from these Hessians is reported only as a diagnostic. It is not the V6 certification, which needs PBE0 and the full set.

## 6. Budget and order

- **Rule:** a unit launches only if spent (P2 ledger) + reserved (running units' projections) + its own projection ≤ **24.5**. The ceiling is 25.0. Two lanes × 4 threads.
- **Projections:**
  - neutrals: the Tier-1 model × the G0 measured/model median ratio;
  - cations: the Tier-2 model per cation, × the running measured/model median of completed cations (1.0 before the first);
  - Hessians: 0.90 × that species' own measured optimisation alloc.
- **Order:**
  1. Tier 1 (cheapest first);
  2. Tier 2 for all 19, cheapest candidate first (both cations of a candidate consecutively);
  3. minimum checks;
  4. the diagnostic block.

  A unit skipped for budget is NOT_RUN_BUDGET and is never retried with altered settings.

## 7. Frozen replay of the selection strategies (zero QM; code hashed now)

- **Endpoints:**
  - EP1 = APPARENT_TARGET_MET;
  - EP2 = E1_CANDIDATE (uncertified).
- **Costs:** each candidate's **measured** allocated core-h. Tier 1 = all its neutral starts (G0 or P2 ledger); Tier 2 = its cation units. Invalid or failed candidates cost what they spent and yield nothing.
- **A0 exhaustive budget:** the sum over all 19.
- **Leakage controls:**
  - (a) an arm sees a Tier-2 outcome only after it has paid for that candidate;
  - (b) only arms that pay Tier 1 for all 19 up front (A3, A4, A5) see θ before choosing;
  - (c) all priors, hyperparameters, descriptor values and seeds are fixed here;
  - (d) the only pre-pick data are the development species M, P5 and T6. A2 and A5 use them as training points; A4 uses only the frozen class priors that were derived from them.
- **Arms:**
  - **A1 random:** 10,000 seeded permutations (seed 20261030).
  - **A2 chemistry-only:**
    - Bayesian linear regression for N_par with features φ = [1, position one-hot (C3, C5, C6, C5–C6 fused), σ_m, σ_p, ring size, hetero-ring flag];
    - prior w ~ N(0, 6² I), noise σ 2.0 kJ/mol;
    - first pick uniform random (seed), second the maximin pick in standardised φ;
    - then order by P(N ≤ −6.66)/(c₁ + c₂), with c the model-projected cost;
    - 1,000 seeds.
  - **A3 angle heuristic:** pay all Tier 1, then Tier 2 in descending Δθ_par.
  - **A4 ISR-informed:**
    - pay all Tier 1; A = A_pred = −5.3034 × Δθ_par, σ_A = max(1, 0.25|A_pred|);
    - remainder by class, with conjugate normal updates per class from observed rest_est (noise σ 2.0): C3 μ 0 σ 6; saturated annulation μ +0.7 σ 2; aromatic annulation μ 0 σ 6; hetero annulation μ 0 σ 6; electronic controls μ 0 σ 8;
    - order by p₁ = P(2A ≤ N ≤ −6.66) × 1[ρ_par ≥ 0.5], i.e. the E1 proxy, per projected c₂;
    - when every remaining p₁ = 0, order by P(N ≤ −6.66)/c₂.
  - **A5 chemistry + geometry:** as A2 with Δθ_par added to φ; pays all Tier 1.
- **σ values** (Hansch, Leo & Taft 1991; taken from the published table as I recall them; not re-opened in this session):

  | Substituent | σ_m | σ_p |
  |---|---|---|
  | H | 0 | 0 |
  | Me | −0.07 | −0.17 |
  | tBu | −0.10 | −0.20 |
  | SiMe₃ | −0.04 | −0.07 |
  | Ph | 0.06 | −0.01 |
  | F | 0.34 | 0.06 |
  | OMe | 0.12 | −0.27 |
  | Cl | 0.37 | 0.23 |
  | SMe | 0.15 | 0.00 |
  | NH₂ | −0.16 | −0.66 |
  | CN | 0.56 | 0.66 |
  | CF₃ | 0.43 | 0.54 |

  Fused rings are assigned alkyl values (−0.07, −0.17) for saturated rings, 0/0 for benzo, and 0.10/0.00 for the oxa ring (assigned, labelled). M, P5 and T6 use the alkyl values.
- **Metrics:**
  - cumulative EP1 and EP2 vs cumulative cost;
  - cost to first EP1 and first EP2;
  - EP counts at 25 % and 50 % of the A0 budget;
  - A1/A2 as distributions over seeds.
- **The replay is descriptive (n = 19). It is not a powered test of acquisition advantage.**
