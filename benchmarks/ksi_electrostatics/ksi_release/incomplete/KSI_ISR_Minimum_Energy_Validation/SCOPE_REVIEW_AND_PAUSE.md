# Minimum-energy KSI–ISR extension: paused, scope review

**Status: PAUSED by request on 2026-11-29 at 17:48 CST.**

- No derivative calculation was launched, and nothing downstream is scheduled.
- No completed file was modified.
- `VALIDATION_PROTOCOL.json` (SHA-256 `0889d2e1…`) remains the hashed protocol for this extension if it is ever resumed.

## 1. Stationary-reference status

| Item | Value |
|---|---|
| Optimizer | trust-region RFO/BFGS in the 30-dimensional allowed subspace S (`scripts/me_optimize.py`) |
| Iterations completed | 19, plus the start point; checkpoint `raw/opt_checkpoint.npz` |
| Energy | −1460.2571825825 Eh, **8.49 kcal/mol** below the reconstructed Wu–Boxer reference |
| Projected gradient | max 1.53×10⁻³, rms 7.4×10⁻⁴ Eh/unit (protocol: ≤ 1.5×10⁻⁴ and ≤ 1.0×10⁻⁴) |
| Converged? | **No**: about 10× above threshold; the last steps lower the energy by only about 0.06–0.07 kcal/mol each |
| Hydrogen-bond network | intact; all four donors on their original acceptors, no proton transfer |
| Tyr16 O···O(probe) | 2.552 → about 2.80 Å; Tyr32–Tyr57 2.441 → about 2.86 Å (gas-phase relaxation) |
| Heavy-atom RMSD vs 5KP4 crystal | 0.034 → about 0.35 Å (iteration 17) |

**To resume:** `WB_THREADS=18 caffeinate -i -s python -u scripts/me_optimize.py >> raw/opt.out`. It restarts from the checkpoint without recomputation. An estimated 10–30 more iterations (about 0.7–2 h) would be needed.

**Applicability.** The relaxed cluster remains chemically sound: protonation, donor geometry and network topology are all preserved. But it is a gas-phase reference, not a crystal-like one. Its connection to the Wu–Boxer geometry, and therefore its external comparability, is largely lost.

## 2. Is an analytic energy Hessian feasible?

**The projection formula is correct for the linear subspace used by ISR.**
- PySCF `mf.Hessian().kernel()` returns `H4[i,j,a,b] = ∂²E/∂x_ia∂x_jb` in Eh/bohr².
- `H4.transpose(0,2,1,3).reshape(3n,3n)` uses the same atom-major ordering as `B` (shape (3N, 30), rows `x.ravel()`).
- Convert units before projecting: `H_cart [Eh/Å²] = H4 / 0.529177²`.
- The columns of `B` are per-atom-Å translations, Å-equivalent rotations and Å proton moves. They are not normalised, which is consistent as long as g and K use the same B.
- For the linear displacements x* + Bq that ISR applies, `BᵀH_cartB` is the exact projected Hessian.
- If the nonlinear rigid-rotation parametrisation were used instead, the term Σₖ Gₖ ∂²xₖ/∂qᵢ∂qⱼ would be needed. It does not vanish here: the full Cartesian gradient G is non-zero at a subspace-stationary point (probe forces, forces perpendicular to S; |G|max was 0.087 Eh/Å at the starting geometry).

**Consistency problems:**
1. **No grid response.** PySCF 2.14's analytic RKS Hessian has no XC grid-response term; the gradients used for stationarity do. The original KSI run recorded rigid-body sum-rule failures from this: translation max 2.2×10⁻⁴ Eh/bohr², rotation 1.5×10⁻² Eh/bohr (`ksi_isr_final_001/KSI_ISR_FINAL_REPORT.md`). Subspace S is built from exactly those rigid-fragment translations and rotations, so the analytic Hessian is least reliable in the directions that matter most. It cannot be accepted without finite-difference checks.
2. **Settings mismatch.** The original Hessian used DF-B3LYP (PySCF VWN5), spherical d functions and `auxbasis_response=2`. This benchmark uses non-DF B3LYPG with Cartesian d functions to match Gaussian09. A DF Hessian would change the electronic-structure model, and the gradients, fields and endpoints would all have to be redone with DF to stay consistent.
3. **Cost.** The original DF Hessian took about 70 min to assemble (4,216 s) plus separate CPKS runs (over 100 s per batch, about 0.5–1 h). A non-DF Hessian with Cartesian d functions and 630 functions needs four-index second-derivative integrals and about 141–186 CPKS perturbations. It is not measured here and is expected to take several hours, which is not clearly cheaper than the 61 finite-difference gradients (about 4 h measured).

**Minimum validation if it were used:** energy-only curvatures (E₊ + E₋ − 2E₀)/h² along the rigid Tyr16 translation and the two softest eigenvectors. That is six SCF single points, about 6–10 min.

**Conclusion:** applicable in principle and correctly specified, but not demonstrably more reliable or cheaper for this subspace. Not run.

## 3. What already exists, and what is sufficient for the manuscript

| Result | Evidence | Status |
|---|---|---|
| Wu–Boxer reference reconstruction | 5KP4 chain B, published protocol and MK observable; reference field −64.7 MV/cm vs −74.5; the published 2.48 Å distance cannot be traced to 5KP4 (2.57 Å) or 1OH0 (2.54 Å) | complete, documented |
| First-order (linear) field response | k = 78.5 ± 2.0 MV/cm/Å, 3% from the published slope at a matched distance; linear ΔF overshoots own DFT by 16% and 33% | **FAIL** (hashed criteria) |
| Second-order field response | k₂ = −210.7 ± 24.1 MV/cm/Å²; second-order ΔF within +0.7% and −3.3% of own DFT at 0.10 and 0.20 Å; remaining ~22% gap to published values is due to the reference distance | strict **NOT BENCHMARKABLE** (literal grid gate); **PASS WITH QUALIFICATIONS** (amendment 3) |
| Original KSI–ISR pilot (different observable) | Tyr16 r(O–H) carries a large share of the field compliance | partly **UNVERIFIED** (Hessian rigid-body sum rules failed) |
| Manuscript minimum-energy validations | triazine (21-mode, 0.55% / 1.57%), radicals, nitroxides, heterocycles | already in manuscript |

**Sufficient for the manuscript:** the Wu–Boxer first- and second-order benchmarks are a self-contained external computational test of ISR's local electronic-response expansion with a published, independently defined observable. They should be reported with both second-order verdicts and the reference-distance caveat. They are not experimental validation.

## 4. Would the proposed calculations add anything?

**New in principle:** a DFT test of whether a collective minimum-energy deformation reaches a prescribed MK field at lower cost than Wu–Boxer's rigid Tyr16 translation, in an enzyme-derived H-bond cluster.

**Limited in practice:**
- **The advantage is guaranteed by the maths.** Within the harmonic model the ISR minimum can never cost more than the rigid translation, because the translation lies inside S. The only new information is whether harmonic and first/second-order predictions close in DFT. That is the same type of closure test the manuscript already reports for molecules.
- **The external link is lost.** To satisfy the stationary-reference requirement the cluster must relax to gas-phase H-bond lengths, so it is no longer the Wu–Boxer structure. Any result would describe a gas-phase model, not the published benchmark.
- **The MK noise makes it expensive.** A resolved property Hessian K needs about 30 grid orientations per geometry. Measured totals: about 15–23 h, or 8–10 h for a first-order-only version.
- **It would not settle the open question** in the original KSI pilot (the uncertified Hessian), which used a different observable.

**Assessment:** incremental. It mostly repeats existing minimum-energy validation logic with a different, noisier observable on a modified reference. Recommended for future work or a limitations paragraph, not for the current manuscript.

## 5. Minimum work needed

**None for the manuscript.** If a minimum-energy KSI demonstration is wanted later, the smallest defensible version is:
1. finish the optimization (about 1–2 h);
2. run the six-point Hessian-validation pilot (about 10 min) before choosing between the analytic and finite-difference Hessian;
3. compute a first-order-only g in S at 5 orientations (about 3 h);
4. evaluate three first-order endpoints plus a rigid baseline (about 2–3 h).

That is about 7–9 h in total and would be first-order only.

## Preserved files
- `scripts/` (`me_core`, `me_optimize`, `me_fd`, `me_hessian`, `me_field`, `me_gradient`, `me_isr` (unit-tested against SLSQP), `me_refcheck`)
- `raw/opt_*` (per-iteration SCF logs, `opt_history.jsonl`, checkpoint)
- `VALIDATION_PROTOCOL.json` and `.sha256`
- No Hessian, field-derivative or endpoint results exist.
