# D1 — numerical prediction ledger (pre-registered, zero QM)

The machine-readable source is `run/PREDICTIONS_D1.json`, produced by `code/d1_predict.py` and hash-frozen. The numbers below are copied from it. Every geometric and energetic prediction comes from the frozen K, J and B of each parent (ISR level, RKS B3LYP-D3(BJ)/aug-cc-pVDZ). The protocol's conventional-compliance route is algebraically identical; numerical agreement is ≤ 10⁻⁴ (T5).

Sign convention: "+" is the clamp direction that raises f⁻ at the target N by +0.010 e. A negative Δc* means the coordinate decreases.

## 1. Inverse / compliance predictions (validated by the descriptor arm, E1; triazine top already measured in Stage 25)

| Parent | Role | Coordinate | r | Δc* | E_k harm. (kcal/mol) | RMS / largest-atom displacement (Å) | ΔIP at + (meV) | Δθ_target / Δθ_other (°) | Λ (°) |
|---|---|---|---|---|---|---|---|---|---|
| triazine | ISR top = heuristic | ∠N1–N2–C3 | 0.796 | +2.561° | 0.380 | 0.0115 / 0.0251 | −52.9 | +2.56 / −1.64 | 4.201 |
| triazine | ALT_N | ∠N2–N1–C6 | 0.519 | −3.270° | 0.583 | 0.0157 / 0.0302 | +96.2 | +1.97 / −3.27 | 5.241 |
| triazine | MID | d(N2···C5) | 0.393 | −0.0647 Å | 0.770 | 0.0202 / 0.0357 | −62.3 | +2.56 / −1.38 | 3.935 |
| triazine | LOW | d(N1···N4) | 0.195 | +0.0980 Å | 1.550 | 0.0277 / 0.0525 | +193.3 | +1.97 / −3.75 | 5.727 |
| pyrimidine | ISR top | d(N1···C4) | 0.585 | +0.0432 Å | 0.311 | 0.0131 / 0.0249 | +46.9 | +0.96 / −1.77 | 2.723 |
| pyrimidine | HEURISTIC | ∠C2–N3–C4 | 0.452 | +2.769° | 0.402 | 0.0133 / 0.0292 | −105.4 | +2.77 / −0.28 | 3.049 |
| pyrimidine | ALT_N | ∠C2–N1–C6 | 0.494 | −2.649° | 0.368 | 0.0127 / 0.0279 | +100.8 | +0.27 / −2.65 | 2.916 |
| pyrimidine | LOW | d(C2···C6) | 0.216 | −0.0553 Å | 0.843 | 0.0189 / 0.0285 | +101.7 | +0.05 / −2.46 | 2.507 |

- Target attainment at Δc*: +0.010 e (and −0.010 e at −Δc*) for every coordinate, by construction of the harmonic map.
- Pass band: ±0.0008 e. Strain window: QM/harm ∈ [0.8, 1.25]. Displacement band: ±25 % on RMS.

## 2. Clamp values

| Parent | Coordinate | ISR level (descriptor arm) + / − | L_geo ladder (functional arm) − / 0 / + |
|---|---|---|---|
| triazine | ∠N1–N2–C3 | (Stage 25) 120.7553 / 115.6324 | (Stage 27) 115.8535 / 118.4150 / 120.9764 |
| triazine | ∠N2–N1–C6 | 115.0102 / 121.5511 | 121.8085 / 118.5381 / 115.2676 |
| triazine | d(N2···C5) | 2.6348 / 2.7642 | 2.7583 / 2.6936 / 2.6289 |
| triazine | d(N1···N4) | 2.8731 / 2.6772 | 2.6655 / 2.7635 / 2.8614 |
| pyrimidine | d(N1···C4) | 2.7789 / 2.6925 | (Stage 31 REF) 2.6856 / 2.7288 / 2.7721 |
| pyrimidine | ∠C2–N3–C4 | 118.7460 / 113.2071 | 113.5665 / 116.3359 / 119.1054 |
| pyrimidine | ∠C2–N1–C6 | 113.3276 / 118.6257 | 118.9852 / 116.3361 / 113.6870 |
| pyrimidine | d(C2···C6) | 2.2157 / 2.3263 | 2.3238 / 2.2685 / 2.2132 |

## 3. Protonation response at matched descriptor change (functional arm; kJ/mol, L_E; L_M in brackets)

Calibration (existing, not validation):
- triazine top Δδ⁺ −13.308 [−13.413], Δδ⁻ +13.861;
- pyrimidine top Δδ⁺ −6.436 [−6.656], Δδ⁻ +6.156.

| Parent | Coordinate | H_DESC Δδ⁺ | H_LPA Δδ⁺ | H_LPA Δδ⁻ | Λ ratio (H_LPA R prediction) | Discriminating at 8 %? | η_DESC / η_LPA (kJ mol⁻¹ per kcal mol⁻¹) |
|---|---|---|---|---|---|---|---|
| triazine | ∠N1–N2–C3 (top) | −13.31 | −13.31 | +13.86 | 1.000 | (calibration) | 35.0 / 35.0 |
| triazine | ∠N2–N1–C6 | −13.31 [−13.41] | −16.60 [−16.73] | +17.29 | 1.247 | **yes** | 22.8 / 28.5 |
| triazine | d(N2···C5) | −13.31 | −12.47 | +12.98 | 0.937 | no | 17.3 / 16.2 |
| triazine | d(N1···N4) | −13.31 [−13.41] | −18.14 [−18.29] | +18.90 | 1.363 | **yes** | 8.6 / 11.7 |
| pyrimidine | d(N1···C4) (top) | −6.44 | −6.44 | +6.16 | 1.000 | (calibration) | 20.7 / 20.7 |
| pyrimidine | ∠C2–N3–C4 | −6.44 [−6.66] | −7.21 [−7.45] | +6.89 | 1.120 | no | 16.0 / 17.9 |
| pyrimidine | ∠C2–N1–C6 | −6.44 | −6.89 | +6.59 | 1.071 | no | 17.5 / 18.7 |
| pyrimidine | d(C2···C6) | −6.44 | −5.93 | +5.67 | 0.921 | no | 7.6 / 7.0 |

- H_DESC's R prediction is 1.00 before data. After data it becomes a_k/a_top, from the attained Δf⁻ of the descriptor units.
- **E2 expectation (both models): the ISR top coordinate has the highest η in both parents.** The pyrimidine margins are thin: 20.7 vs 17.5–18.7.
- **E3 expectation:** only the two triazine coordinates can discriminate. Pyrimidine predictions agree within 12 %.
- **E4:** at the frozen 25 % AGREE band no coordinate separates the models in absolute kJ/mol. The largest gap is triazine d(N1···N4): 4.8 kJ/mol against combined bands of 7.9.

## 4. Power scan (diagnostic; every coordinate with r ≥ 0.15)

- triazine Λ ratios: 1.000, 1.247, 0.937, 1.075, 1.416, 1.363.
- pyrimidine: 1.000, 1.076, 1.071, 1.120, 1.029, 1.111, 0.837, 0.921.

Interpretation, stated before data: in both parents, every coordinate that raises f⁻ at the target N also opens the target-N angle relative to the other-N angle. The descriptor and local-angle mechanisms are therefore nearly collinear. Coordinate counterfactuals in these parents can separate them by at most ~40 % (triazine) and ~16 % (pyrimidine).
