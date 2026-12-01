# Candidate-universe sensitivity

## 1. Predeclared bond-only sensitivity (frozen before QM: `phase3/BOND_ONLY_SENSITIVITY.json`)

The primary analysis keeps all four frozen candidates, including the nonbonded C1···C3 (acrolein ISR choice), C1···O4 and vinylacetylene C1···C3. Nothing was removed from the primary analysis.

If only bonded distance clamps are admissible:

| Molecule | Bond-only candidates | ISR choice | Gradient choice | Outcome −0.025 | Outcome +0.025 |
|---|---|---|---|---|---|
| Acrolein | C2–C3, C3=O4 | **C2–C3** (retention 0.167 > 0.041) | **C2–C3** (score 0.356 > 0.260) | both FAIL (−4.18 meV) | both FAIL (−4.28 meV) |
| Vinylacetylene | C1=C2, C2–C3, C3≡C4 | C1=C2 | C2–C3 | both SUCCESS | both SUCCESS |

| Universe | ISR | Gradient | D_S |
|---|---:|---:|---:|
| Full frozen universe (primary) | 4/4 | 2/4 | **+0.50** |
| Bond-only (predeclared secondary) | 2/4 | 2/4 | **0.00** |

**In the bond-only universe the selectors agree in acrolein and both fail.** The entire primary advantage depends on admitting the nonbonded C1···C3 actuator, as Phase II warned before execution. With bonds only, neither selector delivers an acrolein target. In the full universe the only target-attaining acrolein actuator is a nonbonded separation that acts largely through the C1–C2–C3 bond angle (measured angle changes of 3.2–3.3° against the 5° guard).

Vinylacetylene's selector disagreement (C1=C2 vs C2–C3) is bonded and survives the bond-only restriction. It produces a primary tie there, with a secondary energy advantage for ISR (0.024–0.031 kcal/mol).

## 2. Chemistry-rule sensitivity

| Rule | Acrolein | Vinylacetylene | Successes |
|---|---|---|---:|
| Chemistry-FG (primary heuristic) | C3=O4 (miss) | C3≡C4 (success) | 2/4 |
| Chemistry alternative | C3=O4 (miss) | C1=C2 (= ISR, success) | 2/4 |

## 3. Exploratory, post hoc: tolerance sweep (frozen 0.002 eV unchanged)

Recomputed from the measured errors, target criterion only. All other criteria pass for every candidate, so this equals the full criterion here.

| Tolerance (meV) | ISR | Gradient | D_S | Candidates attaining /16 |
|---:|---:|---:|---:|---:|
| 1.0 | 4 | 2 | +0.50 | 8 |
| 1.5 | 4 | 2 | +0.50 | 10 |
| **2.0 (frozen)** | **4** | **2** | **+0.50** | **10** |
| 4.0 | 4 | 2 | +0.50 | 10 |
| 4.3 | 4 | 4 | 0.00 | 12 |
| 7.5 | 4 | 4 | 0.00 | 14 |
| 20 | 4 | 4 | 0.00 | 16 |

The primary contrast holds for any tolerance between 0.53 meV (worst ISR error) and 4.18 meV (best gradient error), and vanishes at ≥4.28 meV (17% of the 25 meV target). This is reported only to show how the result depends on the tolerance. It is not a re-analysis, and the frozen threshold is not changed.

## 4. Exploratory, post hoc: reference recentering

Fresh − archived reference IP is −6.2×10⁻¹² eV (acrolein) and −9.3×10⁻¹² eV (vinylacetylene). Recentering targets on the fresh references changes no outcome.

Sources: `data/ANALYSIS_SUMMARY.json:candidate_set_sensitivity`, `data/EXPLORATORY_TOLERANCE_SENSITIVITY.csv`, `evaluation/RUN_001.json:secondary_acrolein_bond_only`. Figure 4c.
