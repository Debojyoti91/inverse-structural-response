# Stage 30 P4: Amendment 4 report (L21 N1H⁺ conformational validation)

2026-10-22. Zero-QM report. Rules: `P4_AMENDMENT_4.md`, frozen with `code/p4_conf.py` and 18/18 no-QM tests in `freeze/FREEZE_SHA256_A4.json` before any QM.

**Records**
- `run/units/CV_L21_N1_synN4/` (result.json, opt.xyz, opt/driver.log, opt/opt.out);
- `run/PLAN_CONF.json`;
- `run/P4_CONF_RESULTS.json`, from the frozen `p4_conf.py report`;
- `run/ledger.jsonl` (line 24).

**This report was written after the run, from those files only.** Nothing was re-run.

## 0. Result

| | |
|---|---|
| Untested conformer | L21 N1H⁺ with the tBu **syn-N4** (in-plane methyl toward N4). It is the only symmetry-distinct alternative (Amendment 4 §1) |
| Outcome | **CONVERGED_TO_ORIGINAL.** The syn-N4 start rotated to syn-N2 during optimisation and ended on the existing N1H⁺ minimum |
| Branch (frozen) | Stop: no Hessian and no clamped counterfactuals, as the rule requires |
| Lowest N1H⁺ | Unchanged (T2_L21_N1_s1). N_par, A_par, C_par, R_par and γ are identical to the Option-3 values |
| **E1** | **The historical frozen verdict E1 (PASS) stands. Revised conclusion: E1_CONCLUSION_CONFORMATIONALLY_VALIDATED** (lowest N1H⁺ unchanged) |
| Cost | 3.452 allocated core-h (CPU 3.32). P4 total **38.760 of 45.10** |

## 1. Energies: original vs alternative N1H⁺

| | Original T2_L21_N1_s1 | Alternative CV_L21_N1_synN4 | Δ (alternative − original) |
|---|---|---|---|
| E_LE, B3LYP-D3(BJ)/aug-cc-pVDZ (Eh) | −554.8121388343 | −554.8121388054 | **+0.00008 kJ/mol** |
| E_Lgeo, def2-SVP (Eh) | −554.3478324093 | −554.3478315637 | +0.0022 kJ/mol |
| E_LM, PBE0-D3(BJ)/aug-cc-pVDZ (vs PB_L21_N1) | | | −0.0016 kJ/mol |

All three differences are far below u_num (0.05 kJ/mol), so the two structures are the same minimum.

## 2. Geometries, angles and checks

**Start**
- The syn-N4 neutral T1_L21_s1 with a proton on N1, by the frozen attach rule.
- tBu dihedrals N2–C3–Cq–C_Me: 58.9 / −59.8 / **179.6°**, i.e. syn-N4.

**Final**
- Dihedrals 0.43 / −120.55 / 121.45°: **syn-N2**.
- Methyl 7 now lies in plane, where methyl 8 does in the original: the tBu turned 60°, and the methyl labels are permuted.

**Comparison with the original N1H⁺**
- Atom symbols and bond graph are identical.
- Permutation-invariant comparison: the sorted interatomic distances agree to **7 × 10⁻⁴ Å**.
- Labelled-atom RMSD: 1.68 Å (all atoms) and 1.10 Å (heavy). This reflects only the methyl relabelling, not a different structure.

| | Original | Alternative |
|---|---|---|
| θ N1–N2–C3 (°) | 116.6606 | 116.6603 |
| C6N1N2 / N2C3N4 / C3N4C5 / N4C5C6 / C5C6N1 (°) | 124.866 / 123.545 / 117.709 / 121.358 / 115.860 | 124.865 / 123.547 / 117.708 / 121.359 / 115.860 |
| 5-ring flap, atom 11 (Å) | 0.397 | 0.398 |

**State checks: all pass**
- L_geo internal and RKS→UKS stable;
- L_E converged, gap 4.445 eV;
- graph preserved;
- proton on N1 (N–H 1.025 Å; nearest other heavy atom 1.98 Å);
- triazine planarity 0.0019 Å;
- optimisation converged under the frozen criteria (54 steps).

**Minimum check**
- The alternative relaxed into the existing structure, which is already VERIFIED_MINIMUM (HS_L21_N1: no imaginary mode, lowest real mode 40.6 cm⁻¹).
- No new Hessian was needed: the frozen branch for CONVERGED_TO_ORIGINAL launches none.

## 3. How it relaxed (L_geo trajectory from `opt/opt.out` and `driver.log`)

| Steps | tBu | E_Lgeo − final (kJ/mol) | θ (°) | What happens |
|---|---|---|---|---|
| 0 | syn-N4, 179.6° | +52.7 | 120.28 | Neutral geometry with the proton attached |
| 1–5 | syn-N4 | 9.0 → 4.37 | 112.3 → 116.9 | Cation ring relaxation |
| 5–29 | syn-N4, drifting 179.5 → 169.0° | 4.37 → 4.22 | 116.9 | Flat syn-N4 region. The energy falls at every step; the optimiser never met the convergence criteria there |
| 30–34 | crossing, 163 → 141° | 4.18 → 3.08 | 116.4–116.9 | tBu rotation. Step 35 overshot (+0.66 mEh) and was rejected |
| 35–53 | syn-N2 | 2.7 → 0 | 116.66 | Settles in the original minimum |

**Reading of the trajectory**
- The syn-N4 N1H⁺ region lies about **4.3–4.4 kJ/mol above syn-N2 at L_geo**.
- In it, the energy decreased monotonically while steps grew. Step-quality ratios above 1 (1.3–1.9 over steps 7–33) mean the energy fell faster than the quadratic model predicted, i.e. the optimiser was on a surface curving downward.
- So at this level, **syn-N4 N1H⁺ is not a local minimum along the optimisation path**: it relaxes without a barrier into syn-N2.
- This matches the earlier N2H⁺ syn-N4 start (T2_L21_N2_s2), which also rotated to syn-N2.

**Limits of this reading**
- It is an optimiser observation, not a Hessian proof.
- The 4.3 kJ/mol plateau value is an L_geo energy of non-stationary geometries, not an L_E conformer energy. It enters no criterion.

## 4. N2/N1 protonation preference

**Not affected.** The lowest N1H⁺ at every constraint is unchanged:
- relaxed: T2_L21_N1_s1;
- θ_X: CS_L21_N1;
- θ₀: CF_L21_N1.

| | Value (kJ/mol) |
|---|---|
| δ(N2−N1), L21 | −28.351 |
| N_par | **−17.279** (PBE0 −17.799) |
| ΔδG₂₉₈ vs parent | −16.78 (unchanged; V6 record) |

**Populations**
- Only one N1H⁺ rotamer minimum exists for this degree of freedom, so the syn-N2 population is 1, and no Boltzmann correction applies.
- **Defect in a frozen output, reported and left unchanged:** `P4_CONF_RESULTS.json` → `population_sensitivity.relaxed_Eel` gives weights 0.50/0.50 and N_pop = −15.56.
  - That number is invalid. The frozen report code averaged CV and T2_L21_N1_s1 without checking that CV is a distinct rotamer.
  - CV is the same minimum (syn-N2), so the average double-counts it and adds an artificial −RT ln 2 = −1.72 kJ/mol to G(N1H⁺).
  - Amendment 4 §5 defines the average over two distinct rotamers, which do not exist here.
  - The field is not used in any conclusion. The file is left as written.

## 5. Consequences for the geometric contribution and E1

**Decomposition unchanged** (conformer-consistent recomputation in `P4_CONF_RESULTS.json`; identical to Option 3 to 10⁻⁹)

| Term | B3LYP (kJ/mol) | PBE0 (kJ/mol) |
|---|---|---|
| A_par | **−9.329** | −9.409 |
| C_par | −7.577 | |
| R_par | −0.373 | |
| γ | **0.540** | 0.529 |

- No clamped syn-N4 unit was needed. Since syn-N4 N1H⁺ does not persist even unconstrained, the existing −9.33 kJ/mol is the conformer-consistent value **for this degree of freedom**.
- **Historical frozen verdict (Option 3): E1 (PASS).** Preserved unchanged.
- **Revised conclusion (Amendment 4): E1_CONCLUSION_CONFORMATIONALLY_VALIDATED.** The tBu-rotamer gap flagged as the most consequential open item in the Option-3 report is closed with no change to any number. **The E1 PASS remains unchanged.**

## 6. Limitations

**Numerical**
- The equivalence rests on ΔE_LE = 0.00008 kJ/mol and a permutation-invariant geometry match of 7 × 10⁻⁴ Å. Both are far inside u_num.
- That syn-N4 N1H⁺ is not a minimum is inferred from the optimiser path at L_geo (def2-SVP), not from a Hessian. At aug-cc-pVDZ, a shallow syn-N4 minimum cannot be strictly excluded.
  - Its L_geo plateau is about 4.3 kJ/mol above syn-N2.
  - That is below the 5.71 competitive threshold, so a real minimum there would have mattered. But the optimisation found no barrier.
- The convergence margins of γ are unchanged: 0.69 kJ/mol above the V4 threshold, γ 0.540 (B3LYP) and 0.529 (PBE0).

**Method**
- B3LYP-D3(BJ) and PBE0-D3(BJ) only, at L_geo geometries, so method uncertainty is represented by the two-functional spread.
- Gas phase; no solvation.

**Scope**
- One rotational degree of freedom (tBu) in the N1H⁺ cation. The other items listed in the Option-3 report remain open:
  - L23 Hessians;
  - the matched-frame clamp set (Option 4);
  - the L02 syn-N2 component;
  - the L23 ring-methyl phase.
- Single molecule; parent frame only.

## 7. Costs and execution

| | Alloc core-h | CPU core-h | Notes |
|---|---|---|---|
| CV_L21_N1_synN4 | **3.452** | 3.324 | 54 steps (opt 2,196 s), stability 345 s, B3LYP SP 284 s, PBE0 SP 281 s. CPU/wall 3.85 |
| Projection at launch | 2.32 central / 3.56 high | | It ran near the high case because of the 54-step rotation |
| **This release** | **3.452** of the 6.0 authorised | | |
| **P4 cumulative** | **38.760** of 45.10 (reservation 44.60) | 37.13 | |

**Execution**
- The driver ran 01:44:45–02:36:33 under `caffeinate -i -m -s` on AC. `ac_waits` is empty.
- `pmset -g log`: the lid was closed at 01:46:07 ("Entering DarkWake … Clamshell Sleep … Using AC"). With caffeinate held, only DarkWake followed, and no sleep occurred until **02:36:33**, the second the driver finished and released caffeinate.
- Real sleep began then. It stalled only the polling waiter, which completed at a 02:52 dark wake. **The QM unit was not affected**: CPU/wall 3.85, no wall inflation.
- The machine has been on battery since 09:34, with no process running.

**Integrity**
- `tools/integrity_readonly.py verify`: **PASS**.
- Freezes: A1 21/21, A2 15/16, A3 8/9, A4 11/12. The only difference in A2–A4 is the append-only `ledger.jsonl`, whose first 23 lines match the A4 hash.
- `P4_RESULTS.json`, `P4_OPTION3_RESULTS.json` and `P4_OPTION3_BASE.json` are unchanged.
- No completed unit was re-run.

**Stopped for scientific review.** No L23 work, matched-frame study, scaffold search or further certification has been started.
