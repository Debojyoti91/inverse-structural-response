# Collective modes: symmetry, mode-resolved compliance and structural-coordinate retention

Uses `../molecular_response/data/triazine124/system.npz` plus the Stage-25 records
(`../heterocycle_energetics/archive_records/stage25/`: `run/ACTUATOR_SCREEN.json`, `run/demo/*/demo.json`,
`PHYSICAL_CONTROL_RESULTS.json`, `BASELINE_COMPARISON.csv`) for the angle-clamp QM endpoints, release tests and the
matched optimizer comparison.

`data/replay/`: results of the independent pre-submission replay (`case1/2/3.json`, `mode_characters.csv`) and the
original replay analysis scripts (provenance; they read the original archive layout).

Reproduced: six symmetry-forbidden modes (couplings about 1e-19 of compliance); six leading modes 90.03 %; 634.9 cm⁻¹
mode 28.7 %; N1–N2–C3 +2.038°, C6–N1–N2 −1.70°; retention 0.7956 (analytic Wilson row, equal to the Stage-25
screen to 1e-16); full-target clamp 2.561° at 0.380 kcal/mol; unweighted step 1.417× the ISR energy. The
angle-clamp QM energies (0.375/0.385 kcal/mol; 78.9 % retention) are archived QM values.
