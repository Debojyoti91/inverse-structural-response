# Stage 30 — ISR-guided composition-space inverse molecular design (architecture)

**Status (2026-10-21): design package only.**
- No QM, no model training, no candidate screening, no package installation.
- Stages 0–29 untouched; every input read with `python -B` / `cat`.
- Written in this stage: `stage30/` only.
  - The cost projection (`tools/cost_projection.py` → `COST_PROJECTION.json`) is arithmetic on the measured Stage-28 ledger (read-only).

**Stage-29 branch closed.**
- Continuous structural-action TD3 is recorded here as **NOT JUSTIFIED FOR PROGRESSION**.
- The formal Gate-H pass (H3 only) was not robust: it failed under noise-off and under the corrected pool.
- Phase 1 is not opened. Stage-29 files are unchanged; this note lives in Stage 30 because Stage 29 is frozen.

| Document | Contents |
|---|---|
| `MATHEMATICAL_FORMULATION.md` | Inverse composition problem, exact decomposition, design condition, uncertainty, acquisition |
| `CANDIDATE_SPACE.md` + `CANDIDATE_LIBRARY_L1.csv` | Core atom map, modification classes, 24-candidate prospective library, validity rules, realizability |
| `BENCHMARK_AND_BASELINES.md` | Acquisition arms, matched cost accounting, predeclared validation criteria, final independent test |
| `NOVELTY_ASSESSMENT.md` | Literature (DOI-checked) and what could and could not be novel |
| `PILOT_PLAN_AND_COST.md` + `COST_PROJECTION.json` | Phases, gates, candidate sets, measured-rate costs, approvals |

---

## 1. The capability gap (evidence, Stages 25–29)

| Stage | Established | Not established |
|---|---|---|
| 25 | ISR identifies ∠N1–N2–C3 as the actuator of f⁻(N2): clamp +2.561° → +0.010 e, retention r = 0.80 | Any molecule that holds the clamp |
| 27 | The same clamp shifts the constrained N2−N1 protonation energy by **−13.31 kJ/mol** (PBE0 −13.41); s_B = −5.30 kJ/mol/deg. The mechanism is the cations' own preferred angles (N1H⁺ 115.1°, N2H⁺ 124.8°). | A real scaffold; thermochemistry of clamped species |
| 26/28 | P5 sustains +0.98° (ρ = 0.38). Geometric term A = −5.30 kJ/mol vs frozen prediction −5.20 (2 %). | **Net functional effect: −2.97 kJ/mol = 22 %.** The remainder (+2.33) cancels 44 % of A. T6: Δθ ≈ 0, net +1.41 (opposite). |
| 29 | Local structural control is already near-optimal with deterministic ISR/CCO | Any role for structural-action RL |

**The open capability.** Choose a chemical modification whose relaxed geometry sustains the actuator change and whose net functional effect, after full relaxation, still delivers the target. The cancellation by the modification's own chemistry is the obstacle.

**Critical framing, decided here.** The raw objective "make N2 more basic than N1" can be reached by ordinary electronic substitution. An electron-withdrawing group next to N1 (e.g. 6-CF₃) lowers N1 basicity with no geometric mechanism at all. A composition search judged only on the net N2−N1 shift would therefore test classical substituent chemistry, not physics guidance.

The capability Stage 30 tests is defined accordingly: **geometry-mediated (strain-encoded) functional control**.
- Primary endpoint E1: the relaxed molecule retains ρ ≥ 0.5 of the prescribed angle, meets ≥ 50 % of the functional target, **and** an exact same-composition counterfactual shows the geometric term supplying ≥ 50 % of the net effect.
- Chemistry-driven successes are counted and reported (E2) but are never credited to ISR.

## 2. Framework

```
Functional target T (Stage 27: Δδ(N2−N1) = −13.31 kJ/mol; success threshold −6.66)
        │  ISR (parent, frozen): actuator q = ∠N1–N2–C3, required Δθ* = +2.561°, coefficient s_B,
        │  strain price ½k_act Δθ², cation-angle mechanism
        ▼
Design specification: find graph X with θ(X) − θ0 ≥ (6.66 + rest_X)/|s_B| and small/cooperative rest_X
        │
        ▼
Prospectively enumerated chemical space (24 candidates, 6 families; atom map fixed)
        │  Tier 1 (cheap, ~0.06–1.4 core-h): relaxed neutral → θ(X), A_pred = s_B·Δθ, strain
        │  Tier 2 (~0.25–1.9 core-h): N1H⁺, N2H⁺ relaxed → net N(X) (electronic, B3LYP/aug)
        │  Tier 3 (~1.4–11 core-h): N4H⁺, Hessians/thermo, PBE0, counterfactual clamps,
        │         self-clamps, replica → exact decomposition N = A + C + R, certification
        ▼
Acquisition (compared, not assumed): exhaustive | random | chemistry-only Bayesian model |
actuator-angle heuristic | ISR-informed (A_pred + class-wise uncertainty on rest)
        ▼
Endpoints: E1 geometry-mediated success, E2 net success, per QM core-h
```

**Division of labour.**

| ISR supplies | ISR does not supply |
|---|---|
| The coordinate to encode and the required amplitude | The geometry a given modification produces. That comes from Tier-1 QM, guided by classical structural rules: ipso-angle (Bent/Domenicano) effects at C3, annulation strain at C5–C6 |
| s_B, validated out of sample on P5 within 2 % | The direct chemical and cation-relaxation terms (C + R). These are measured, with a stated prior uncertainty. |
| A cheap prediction of the geometric part from a neutral geometry alone | Experimental selectivity. Gas-phase protonation is not alkylation; the parent alkylates experimentally at N1. |

**Learned models.** None beyond a class-offset Bayesian linear model. With ~24 candidates and 4 development points, a GP is marginal and deep learning or RL is unjustified. Exhaustive two-tier screening of the frozen library is the simplest valid method, and the acquisition arms are compared by replay on the exhaustive data (`BENCHMARK_AND_BASELINES.md`).

## 3. Decisive recommendation

1. **Does ISR-guided composition-space optimisation address a genuine unsolved capability established by Stages 26–29?** Yes, provided it is defined as **geometry-mediated** functional control.
   - Stages 26 and 28 proved the geometric channel transfers quantitatively into a real scaffold, but that no tested molecule retains enough deformation or escapes the opposing chemistry (22 % net, ρ 0.38).
   - No method in Stages 0–29 can find such molecules.
   - If success is defined only by the net site shift, the problem is not unsolved: ordinary electron-withdrawing substitution solves it without ISR. The design therefore treats chemistry-only successes as a competing explanation, not as evidence.
2. **Simplest method capable of testing it.** A two-tier exhaustive screen of the frozen 19-member single-lever core library, preceded by an 8-probe actuator-reach gate (G0).
   - Tier 1: relaxed neutral and θ.
   - Tier 2: N1H⁺ and N2H⁺ only.
   - Tier 3: clamp-based decomposition and certification of at most 3 hits.
   - Acquisition strategies are then compared by replay on the complete data, so measurement selection bias is excluded.
   - No Bayesian optimisation engine, neural network or RL is needed at this scale.
3. **What prospective result would justify expanding towards a flagship Nature publication.** All of the following:
   - (a) ≥ 1 and ideally ≥ 2 independently certified E1 molecules from the frozen library. That means ρ ≥ 0.5, net Δδ(N2−N1) ≤ −6.66 kJ/mol (≥ ×15 change in the N2:N1 protonation ratio at 298 K in ΔG), a geometric share ≥ 50 % proven by same-composition counterfactuals, and robustness to PBE0, thermal corrections and a higher-level check;
   - (b) a realizability class of (i) or (ii) for at least one E1 molecule;
   - (c) in a separately frozen, larger prospective library, ISR-informed acquisition yielding ≥ 2× more E1 successes per QM core-h than chemistry-only acquisition, with an interval excluding 1;
   - (d) transfer to a second scaffold family or property;
   - (e) an experimental or high-level test of at least one predicted site-basicity change.

   Without (c) and (e) the result is a strong methods paper, not a flagship.

**Approval requested:** P0 (zero QM) and P1 = Gate G0 (≤ 6.0 allocated core-h). Nothing runs before you approve (`PILOT_PLAN_AND_COST.md §6`).
