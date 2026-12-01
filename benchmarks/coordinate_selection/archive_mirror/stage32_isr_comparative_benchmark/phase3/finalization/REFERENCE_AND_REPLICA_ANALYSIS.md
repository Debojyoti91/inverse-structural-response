# Reference checks and numerical replicas

Source tables: `data/REFERENCE_CHECKS.csv`, `data/REPLICA_COMPARISON.csv`. Raw logs are in `phase3/runs/REF_*` and `phase3/runs/*_REPLICA`. All values are VERIFIED from raw logs (energies) or stored arrays (geometries).

## 1. Fresh reference checks (2 units)

| Quantity | Acrolein | Vinylacetylene | Frozen limit |
|---|---:|---:|---|
| Archived neutral E (Eh) | −191.94894310214076 | −154.7620278503557 | — |
| Fresh neutral E (Eh) | −191.948943102140 | −154.762027850355 | — |
| Fresh − archived neutral (Eh) | +7.7×10⁻¹³ | +7.1×10⁻¹³ | ≤1×10⁻⁶ |
| Archived cation E (Eh) | −191.58298149468854 | −154.41919166082738 | — |
| Fresh − archived cation (Eh) | +5.4×10⁻¹³ | +3.7×10⁻¹³ | — |
| Archived IP (eV) | 9.958322651585 | 9.329047972358 | — |
| Fresh IP (eV) | 9.958322651579 | 9.329047972349 | — |
| Fresh − archived IP (eV) | −6.2×10⁻¹² | −9.3×10⁻¹² | ≤2×10⁻⁴ |
| Cation HOMO-hole vs HOMO−1-hole gap (eV) | 0.924 | 1.089 | ≥0.25 |
| Neutral minao vs atom guess (Eh) | −5.7×10⁻¹³ | −1.4×10⁻¹² | ≤1×10⁻⁶ |
| Cation minao vs HOMO-hole start, same root (Eh) | 8.5×10⁻¹³ | 2.8×10⁻¹⁴ | ≤1×10⁻⁶ |
| Selected cation root | minao start, hole = HOMO, S² 0.7589 | minao start, hole = HOMO | S² ≤0.80 |
| Frozen outcome | SUCCESS | SUCCESS | — |

Both references reproduce the archived Stage-28 states to the 10⁻¹² level. The runtime environment therefore reproduces the frozen calculations, and recentering the targets on the fresh references would change no outcome (exploratory check: no candidate crosses the 2 meV boundary).

## 2. Balanced replicas (4 units, +0.025 eV target, ISR and gradient in each molecule)

The replicas repeat the same clamp from R0. The only change is the constrained optimizer's initial neutral SCF guess (`atom` instead of `minao`, confirmed in each `optimization.out`).

| Replica | Selector / actuator | Primary outcome | Replica outcome | \|ΔIP\| (eV) | \|ΔIP\|/0.002 eV | \|ΔE\| (kcal/mol) | Aligned RMSD (Å) | Steps (prim./rep.) |
|---|---|---|---|---:|---:|---:|---:|---|
| acrolein_d1_3_p_REPLICA | ISR, C1···C3 | SUCCESS | SUCCESS | 2.2×10⁻¹⁰ | 1.1×10⁻⁷ | 8.2×10⁻¹⁰ | 6.1×10⁻¹⁰ | 7 / 7 |
| acrolein_d2_3_p_REPLICA | gradient, C2–C3 | FAIL (TARGET_MISS, −4.2792 meV) | FAIL (TARGET_MISS, −4.2792 meV) | 4.9×10⁻⁹ | 2.4×10⁻⁶ | 4.3×10⁻¹⁰ | 2.3×10⁻⁸ | 7 / 7 |
| vinylacetylene_d1_2_p_REPLICA | ISR, C1=C2 | SUCCESS | SUCCESS | 1.4×10⁻¹⁰ | 6.8×10⁻⁸ | 5.4×10⁻¹¹ | 8.8×10⁻¹⁰ | 6 / 6 |
| vinylacetylene_d2_3_p_REPLICA | gradient, C2–C3 | SUCCESS | SUCCESS | 3.0×10⁻¹⁰ | 1.5×10⁻⁷ | 6.1×10⁻¹⁰ | 2.5×10⁻⁹ | 5 / 5 |
| Frozen limits | | | | ≤2×10⁻⁴ | | ≤0.005 | ≤0.002 | |

**Replica QC: 4/4 pass** under the frozen rule. The acrolein gradient miss is a *reproducible* target failure (`REPRODUCIBLE_TARGET_OR_FEASIBILITY_FAILURE`), so it is informative negative evidence and not numerical noise. Codex's summary "replica success 3/4" counts target attainment of replica units, not QC.

## 3. What the replicas do and do not establish

- **They establish** that the outcomes do not depend on the SCF initial guess and that the whole pipeline is deterministic. Replica–primary differences are 10⁻¹⁰–10⁻⁹ eV, 6–7 orders of magnitude below the 2 meV primary tolerance. The per-step optimizer trajectories agree to ≤2.6×10⁻⁷ Å and ≤6.4×10⁻¹⁰ Eh at every step.
- **They do not establish** robustness to the optimizer's starting geometry, coordinate system, step control or convergence thresholds. Replica and primary follow the same geomeTRIC path, so the replicas are closer to deterministic re-executions than to independent optimizations. The 0.005 kcal/mol energy-resolution floor therefore reflects numerical resolution only, not method or physical uncertainty.
- Only +0.025 eV cells were replicated (frozen design). The −0.025 eV relaxations are not replicated.
- Replicas are not independent molecular samples and add nothing to the n = 2 molecules or the 4 paired cells.
