# Frozen primary and secondary endpoints

## Primary: successful feasible target selection

For each method a, molecule m and target sign t, its selected candidate is frozen before new QM. Define S_a,m,t=1 only when the **first planned validation** converges under the same IP/state/geometry/clamp requirements and

|I_v(R)-I_v(R0)-d|≤.002 eV, with d=±.025 eV.

Otherwise S=0 in the intention-to-attempt denominator, with the failure class retained. A low-energy target miss is S=0. A successful electronic target outside the locality/state conditions is also S=0. The primary comparison is

\[
D_S=\tfrac12\sum_{m=1}^2\tfrac12\sum_{t=\{-,+\}}(S_{ISR,m,t}-S_{gradient,m,t}).
\]

Each method has four frozen selections, grouped into two molecular clusters. D_S is descriptive. Also report each molecule's difference and each sign's difference. An all-success result is **a primary tie**, even if one method's energies are lower. A descriptive primary advantage requires D_S>0; a consistently replicated direction additionally requires positive molecular differences in both settings. Neither is population-significant evidence with n=2.

This replaces Phase I's binary “near-best energy oracle” utility as the primary endpoint. The user-requested target-attainment endpoint is scientifically clearer and does not make primary success depend on unrelated candidate/control failures. The change is made before any proposed outcome exists; Phase I is preserved unchanged.

Fresh reference and balanced-replica quality gates apply to both methods. If these fail, or required primary records are absent/technically uninterpretable, report observed success counts with their fixed denominators but set the primary inference to INCONCLUSIVE. Do not interpret two missing selections as equivalent methods. A control missing from the oracle censors regret, without retroactively changing a completed primary target selection.

## Common criteria

The exact machine values are in `FROZEN_STUDY.json:criteria`. They include the electronic settings/state tests in `IP_OBSERVABLE_DEFINITION.md`; .002 eV target tolerance; actual distance error≤1e-4 Å; aligned atomic displacement≤.15 Å; bond change≤.05 Å; bond-angle change≤5°; defined backbone torsion change≤15°; minimum pair distance≥.65 Å; unchanged connectivity; best-fit plane RMS≤.10 Å; and constrained neutral optimizer convergence within 80 steps.

The optimizer's final energy, projected gradient and displacement changes must meet the fixed project thresholds: 1e-7 hartree; grms 1.5e-4 and gmax 2.5e-4 hartree/bohr; drms 6e-4 and dmax 9e-4 Å. These are numerical/operational conventions. They are not tuned on prospective outcomes. Actual stationary-point curvature under the restraint remains untested because no endpoint Hessian is requested.

## Energy comparison after both methods succeed

Only compare energies for the same molecule/sign target cell when both selected states attain the band and pass feasibility/state gates. Use E_N(R)-E_N(R0), at the same level and using the frozen archived neutral reference. Do not compare a missed target's favorable energy against a successful state.

Report continuous ΔE=E_ISR-E_gradient and the ratio where denominators are positive. The numerical resolution threshold is

δE_res=max(.005 kcal/mol, twice the largest absolute main-versus-replica energy difference for A/B in that molecule).

This is a predeclared resolution rule, not a confidence interval. Paired energy ordering is resolved only when common quality gates pass and |ΔE|>δE_res. A successful exact tie remains a tie. No 8% energy-based success criterion is carried into the primary endpoint.

Targets may differ within the common ±8% attainment band. Report actual attained changes and E/(ΔI_actual)² as a **harmonic-normalization diagnostic**, not an exact nonlinear correction. If its ordering opposes the raw-energy ordering, energetic superiority is INCONCLUSIVE. Even concordant ordering supports an energy comparison among band-attaining states, not an exactly matched nonlinear minimum. No unregistered target polishing is allowed.

## Secondary endpoints

1. Signed and absolute IP target error, and error/|d|, including failure flags and missing values.
2. Independently checked neutral deformation energy among successful states; no signed reaction/protonation energies.
3. Absolute and relative regret against the best verified feasible candidate in the evaluated four-candidate set. A technically incomplete candidate oracle is censored; a known infeasible or nonconvergent candidate remains a recorded failure. A failed selected target has undefined energy regret and S=0, never a favorable zero regret.
4. Successful candidates/16 and successful selections/4 per method, with paired identities retained. Replicas do not add successes or independent sample size.
5. Actual allocated core-hours per successful selection, with campaign cost separated from deployment replay and historical derivative expense. Zero successful targets means cost per success undefined/no success.
6. Predicted-versus-actual energy difference and QM/harmonic ratio, plus the reference residual-force correction as a diagnostic. A poor energy model is not automatically an electronic-target failure.
7. Positive versus negative target sensitivity, without treating signs as different molecules.
8. Molecular consistency, reported individually; no average may conceal an opposite direction in one molecule.
9. Performance conditional on the two model-disagreement systems; no estimate of unselected chemical space.
10. Overall exploratory selector agreement across the 20 archived molecule–observable cases, with universe/metric sensitivity. In the selected prospective panel ISR/B agreement is zero by design; D/A agreement is exact by equivalence.

The fixed alternative chemistry rule is a secondary sensitivity analysis. No post-outcome “best chemistry baseline” selection or promotion of a favorable secondary metric to the primary conclusion is permitted.

## Failure and nonconvergence rules

Keep every planned unit, target and cost. Distinguish TARGET_MISS, STATE_FAIL, GEOMETRY_INFEASIBLE, SCF_NONCONVERGENCE, CLAMP_NONCONVERGENCE, FAILED_TECHNICAL, NOT_RUN_BUDGET and INVALID_RECORD. Nonconvergence within the common caps is an attempted-method failure. Technical/missing records remain unsuccessful in fixed-denominator counts but prevent a resolved comparative inference when they affect required primary/QC data. No replacement molecule, reduced target, alternative best run, or free second-choice actuator is admitted.

Four positive-target replicas repeat A and B once in each molecule from the identical R0/clamp with an independent neutral SCF initialization. Compare main versus replica IP≤.0002 eV, energy≤.005 kcal/mol and aligned RMSD≤.002 Å. A reproducible target miss remains a miss. A replica is not used to replace or average away the primary result. Common quality failure withholds comparative conclusions for both methods rather than selectively penalizing only the replicated algorithm.

A consistently recorded scientific failure in both main and replica remains an informative failure; it is not automatically converted to missing-data uncertainty. For converged failed states, their repeat energy/IP/geometry must still meet the same numerical reproducibility limits. Matching documented nonconvergence outcomes count as replicated algorithmic failure, not successful property verification. Discordant outcomes, missing/technical records, fresh-root ambiguity or verification-path errors make the quality gate unresolved. These distinctions prevent the replica rule from hiding unfavorable primary outcomes.
