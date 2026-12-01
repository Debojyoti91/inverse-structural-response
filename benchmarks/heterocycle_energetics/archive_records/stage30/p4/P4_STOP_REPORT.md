# Stage 30 P4 (L21/L23) — stopped at the cost re-projection after Tier 1

2026-10-21.

**Rules and execution**
- Rules: `P4_AMENDMENT_1.md`, hash-frozen with the code, starts, prediction and cost estimate before any P4 QM (`freeze/FREEZE_SHA256.json`, 21 files; unchanged after the run).
- QM ran 19:27–20:19: 4 units, 2 lanes × 4 threads, AC power throughout, no sleep event in `pmset -g log`, CPU/wall 3.81–3.83 for every unit.
- **Spent: 6.896 allocated core-h (CPU 6.59) of the 15.0 ceiling.**
- Records:
  - `run/units/T1_*/result.json` and `opt.xyz`;
  - `run/ledger.jsonl`;
  - `run/PLAN.json`;
  - `run/INTERIM_GEOMETRY.json` and `run/REPROJECTION.json` (both zero QM, computed after the stop).

## 0. What happened and why I stopped

**The cost estimate was wrong**
- The first two completed units (L21 neutrals) cost **1.93 and 1.64 core-h**, against 1.21 estimated.
- **The main cause is my cost model.** It was fitted only to in-core Stage-30 single points. At 411–443 basis functions the aug-cc-pVDZ single points run as **direct SCF**: 293–335 s measured, against 89–105 s fitted, about 3.2×.
- The original `COST_PROJECTION.json` had flagged direct SCF for L21–L24, with a 1.41 factor. My P4 refit dropped that, and 1.41 would also have been too small.
- Stability analysis ran 1.15× the model. Optimisations took 15–21 steps, against 13 assumed.

**Re-projection and stop**
- Re-projected with the measured component rates, the **essential experiment needs 21.3 core-h central (23.4 high)**. That is above the 15.0 ceiling.
- Your instruction ("if the essential experiment cannot fit within 15 core-hours, stop … and report the required budget") and the frozen Stage-30 execution rule (`PILOT_PLAN_AND_COST.md` §1: re-project after the first completed units; stop and report if the projection exceeds the ceiling) both apply. **I stopped the driver at 19:57:22.**
- By then the driver had already launched the two L23 neutral units, using the underestimated projections. I let them finish (one `caffeinate -w` per unit), rather than discard their compute.
- No unit was killed. No result was edited.
- The units never launched (cations, Hessians, blocks C/P/R/H23) have no record. **A resume would run them in the frozen order without restarting anything.**
- Left to run, the frozen driver would have completed the L21 cations and part of the L23 cations, then cut every Hessian under the reservation rule. That would leave an incomplete matched reference and no minimum check.

## 1. Observed vs frozen predicted geometry (complete)

**State checks: all four neutral starts are valid.**
- L_geo internal and RKS→UKS stable;
- L_E gaps 4.33–4.47 eV;
- graph preserved;
- triazine planarity ≤ 0.0023 Å.

**No Hessian ran, so these are gradient-converged stationary points, not verified minima.**

| | L21 kept (syn-N2 tBu) | L21 syn-N4 | L23 kept (syn-N2) | L23 syn-N4 |
|---|---|---|---|---|
| θ N1–N2–C3 (°) | **120.106** | 120.281 | **119.102** | 119.277 |
| Δθ_par (°) | **+1.691** | +1.866 | **+0.687** | +0.862 |
| ρ_par | **0.660** (V1 SUSTAINED) | 0.729 | 0.268 | 0.337 |
| E_LE relative to the other rotamer | **−1.73 kJ/mol** (lowest) | 0 | **−1.64** (lowest) | 0 |
| Frozen additive prediction Δθ_par | +1.856 | | +0.876 | |
| ε = observed − additive | **−0.165°** | **+0.010°** | **−0.189°** | **−0.014°** |
| Frozen class (±0.25° band) | **ADDITIVE** | (additive) | **ADDITIVE** | (additive) |

**Frozen tests**
- **CSV sign prediction** (Δθ_par(L21) > L02 and > P5): **PASS** (1.691 > 1.234 and > 0.622).
- **Matched frame**: θ(L21) − θ(L23) = **+1.004°** (ρ_ref 0.392), against P5 − M = +0.980°. ε = +0.024°, **ADDITIVE**. The value is identical in both rotamers (1.0039 / 1.0041°).

**Interpretation**
- **The two levers add almost exactly.** Within one tBu rotamer, the C3 ipso lever (tBu) and the C5–C6 annulation lever combine to within 0.01–0.02° in every frame tested. That is far below the ±0.25° band.
- **The tBu conformation is a third, separate lever.** The lowest conformer of both molecules is syn-N2, the in-plane methyl toward N2. It opens the actuator 0.175° less than syn-N4.
- **The L02 component was measured in the syn-N4 rotamer only** (G0 declared one start). Its value matches the syn-N4 rotamers of L21/L23 to 0.01°.
- The 0.165° shortfall of the kept L21 against the prediction is therefore a **conformer effect in the component data, not nonadditivity of the levers**.
- **An inference, not measured:** if L02 also prefers syn-N2, its own Δθ_par would be about 1.06° and its N_par would differ from the P2 value. The P2 L02 result describes the syn-N4 conformer.
- With the kept rotamer, L21 still clears the retention threshold: ρ 0.660 ≥ 0.5, with 0.41° of margin.

**Ring angles of the kept L21** (°): C6N1N2 117.46, N1N2C3 120.11, N2C3N4 124.97, C3N4C5 114.80, N4C5C6 121.16, C5C6N1 121.51. The 5-ring envelope flap is 0.41 Å (atom 11).

## 2–5. Not obtained in this release

| Requested item | Status |
|---|---|
| Observed vs predicted functional change (N_par, N_ref) | **NOT RUN.** Cations were not computed |
| Geometric vs non-geometric contributions | **NOT RUN.** Only the estimate A_pred(kept) = −5.3034 × 1.691 = **−8.97 kJ/mol** exists; it is not a measurement. The counterfactual block was not reached |
| Verified minima and cation state checks | **NOT RUN** (no Hessians, no cations) |
| E1 verdict | **E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE.** V1 is SUSTAINED (ρ 0.660); V2–V7 are unmeasured. L21 is **not** an E1 success |

**What the geometry implies for the functional step** (arithmetic on the frozen rules; not a prediction of the outcome):
- With Δθ_par = 1.691°, the target N ≤ −6.66 needs rest ≤ **+2.31 kJ/mol**.
- The uncertified E1 flag (A_pred/N ≥ 0.5) needs N ≥ 2A_pred = **−17.93**, i.e. rest ≥ −8.97.
- The flag is therefore decided by whether N_par lands in **[−17.93, −6.66]** kJ/mol.

## 6. Cost and the budget each next step requires

**Spent so far, by unit**

| Unit | Alloc core-h | Steps | opt / stab / aug-SP (s) |
|---|---|---|---|
| T1_L21_s1 | 1.928 | 20 | 972 / 430 / 333 |
| T1_L21_s2 | 1.641 | 15 | 722 / 419 / 335 |
| T1_L23_s1 | 1.794 | 21 | 951 / 361 / 302 |
| T1_L23_s2 | 1.534 | 16 | 738 / 349 / 293 |
| **Total** | **6.896** (CPU 6.59; no sleep inflation) | | |

**Re-projection** at measured rates (`run/REPROJECTION.json`). Totals are cumulative and include the 6.90 already spent; central steps 13 (clamped 14), high 17 (18), Hessians +15 % in the high case.

| Option (each resumes the frozen order) | Content | Total central | Total high |
|---|---|---|---|
| **1. Functional only** | L21 + L23 cations, including the triggered second N2H⁺ starts (both kept neutrals are syn-N2) | **16.1** | 17.4 |
| **2. Essential (as approved)** | Option 1 + L21 Hessians (neutral, N1H⁺, N2H⁺) | **21.3** | 23.4 |
| 3. All E1 items except V6 | Option 2 + counterfactual (5 clamped units) + PBE0 + replica | 34.2 | 37.6 |
| 4. Complete matched comparison | Option 3 + L23 Hessians + the matched-frame clamp set | 48.3 | 53.4 |

**Notes on the options**
- E1 additionally needs V6 over 250–400 K and qRRHO, which requires parent tzH1/tzH2 frequency lists. The Stage-27 records hold 298 K only. That is a parent recomputation of about 0.1 core-h, outside this release. **Without it no option certifies E1.**
- The 8.1 core-h left under the current ceiling cannot complete even Option 1, which needs 9.2 more central.

## 7. Does this justify full certification or further design?

**On geometry: yes, this is a positive and clean result.**
- Chemically independent levers add on the actuator angle.
- A precedented-ring-system molecule (class ii) sustains ρ = 0.66 in its lowest conformer.
- This is the first test of lever additivity in Stage 30, and it passed with a very small error.
- The conformer finding (tBu rotamer −0.175°) is a design-relevant correction to the single-start component data.

**On function and mechanism: no evidence yet.** Whether L21's remainder stays within [−8.97, +2.31] kJ/mol is the open question, and only the cations answer it.

**My recommendation for your decision**
1. **Release Option 2** (ceiling about 24, STOP about 23.5). It gives N_par, N_ref, the additivity test of the functional change, the uncertified flag and the minimum checks, all as already pre-registered, with no change to the protocol.
2. **Decide on the counterfactual (Option 3, about 13 core-h more, plus the 0.1 core-h parent frequency step) only after seeing N_par.** It is worth paying for only if L21 carries the uncertified E1 flag (N in [−17.9, −6.66]).
3. **Optional and outside the L21/L23 scope:** the syn-N2 rotamer of L02 (neutral + 2 cations, about 2.2 core-h) would make the functional additivity test conformer-consistent.

No further QM has been started.
