# Provenance erratum: source label of the frozen T02 (compound 2) angle bracket

**Status:** documentation only. The frozen prediction file is *not* edited.

| | |
|---|---|
| Frozen file | `benchmarks/heterocycle_energetics/archive_records/stage31/library/group1/PREDICTIONS.json` |
| SHA-256 (unchanged) | `b28201bc6dc5186fe6b81c8e121203544764db76ec89b2080056dfdeaf65cb06` (listed in `stage31/freeze/FREEZE_SHA256.json`, written 2026-10-22T10:46:02) |
| Field | `candidates.T02.predicted_class` |
| Text as frozen | "E1 if rho >= 0.5 (lower end of the range is 0.53); bracketed by Me (L01) and tBu (L02) components" |

## What the numbers actually derive from

Reproduced by `benchmarks/heterocycle_energetics/l21_dependency_audit.py` (output
`l21_audit/L21_DEPENDENCY_AUDIT.json`) from archived Stage-30 records:

| Quantity | Frozen value | Reconstruction | Source |
|---|---|---|---|
| Lower angle bound Δθ_par | 1.3695° | L01 (+0.7480°) + P5 (+0.6215°) = 1.3695° | P2_RESULTS.json; P4_AMENDMENT_1.md |
| **Upper angle bound Δθ_par** | **1.6908°** | **observed L21 Δθ_par = 1.69077°** (L21 = 3-tBu-P5 = compound 21) | P4_RESULTS.json; L21 optimized geometry |
| Upper bound if the label were followed | — | L02 (+1.2344°) + P5 (+0.6215°) = 1.8559° | P2_RESULTS.json |
| N range | [−13.682, −8.544] kJ mol⁻¹ | [L02 + P5, L01 + P5]. This **does** follow the label | P2_RESULTS.json; P4_AMENDMENT_1.md |
| Upper A_pred | −8.96699 kJ mol⁻¹ | s_B × 1.6908 = the L21 A_pred recorded in P4 (−8.9668) | P4_RESULTS.json |

So the label describes the N bracket correctly, but the **upper angle bound came from the
development compound L21 (21), not from L02 (18) + P5 (16)**. Using L02 + P5 would have given
1.8559° and an upper A_pred of −9.84 kJ mol⁻¹.

## Consequences

- T02 depends on L21 through its upper angle bound and its upper A_pred bound.
- The frozen interval [−8.97, −7.26] kJ mol⁻¹ contains the subsequent counterfactual QM value
  (−7.59 kJ mol⁻¹). Reporting is unaffected because the frozen interval itself, not its label, is
  what the manuscript reports.
- No forecast is recomputed, replaced or refitted. The frozen file remains byte-identical, and this
  erratum is the only correction record.
