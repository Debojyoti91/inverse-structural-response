ISR pre-submission verification — 2026-11-25

Overall outcome: **PARTIAL**. The principal numerical claims are largely recoverable, with specific reporting corrections. The archive does not justify declaring every submission issue closed. No SCF, electronic-structure calculation, geometry optimization or conformer search was run. Existing calculation scripts were read as evidence; only explicitly numerical analysis and plotting procedures were executed. Originals and frozen criteria were not edited.

Canonical source: `<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run`. All new outputs are under `nature_presubmission_archive_verification/`. Relative source paths in tables resolve against the canonical source unless explicitly marked as a sibling presentation dependency. PASS means the stated check succeeded, not that the underlying scientific hypothesis passed. PARTIAL distinguishes verified arithmetic from incompletely certified provenance or interpretation. UNRESOLVED denotes absent or insufficient evidence.

The source archive contains 282,728 inventoried regular files totaling 27,481,288,594 bytes (symlinks, bytecode caches and this new output directory excluded). SHA-256 identifies 1,534 duplicate-content groups and 12,387 files beyond their first byte-identical occurrence. These duplicates are preserved; duplicates do not represent independent scientific evidence. `REPRODUCIBILITY_INVENTORY.csv` lists each original path, category, size, checksum and first identical record. `SOURCE_ARCHIVE_SHA256SUMS.txt` is the complete original-source manifest.

Chemical identity and exact geometry provenance

Compounds 15/16/17 are the user-established aliases M/D1, P5/D2 and T6/D3. Independent element-labelled graph isomorphism links each Stage-28 optimized XYZ to the Stage-30 explicit bond graph and mapped SMILES:

| Compound | Optimized source | Connectivity / atom mapping result |
|---|---|---|
| 15, M/D1 | `stage28/phaseA/run/sp/M/opt.xyz` | 5,6-dimethyl-1,2,4-triazine; 36 graph isomorphisms, one heavy-atom mapping, unique six-ring core |
| 16, P5/D2 | `stage28/phaseA/run/sp/P5/opt.xyz` | C5–C6 cyclopentane-fused 1,2,4-triazine; 8 graph isomorphisms, one heavy-atom mapping, unique core |
| 17, T6/D3 | `stage28/phaseA/run/sp/T6/opt.xyz` | C5–C6 cyclohexane-fused 1,2,4-triazine; 16 graph isomorphisms, one heavy-atom mapping, unique core |

For these three structures the alternatives exchange graph-equivalent hydrogens, not nitrogen sites or constitutional identities. `verified_reference_geometries/atom_mapping_evidence.json` contains every mapping (zero-based Stage-30 graph index → original QM XYZ index); the CSV records a representative map. Original-order copies and clearly named derived reordered copies are separate. A graph automorphism is not evidence of an unperformed proton exchange or physical atom trajectory. Bond orders/aromaticity come from the archived mapped SMILES; distance graphs test connectivity, not an independent electronic bond-order assignment.

Verification does not rest on graph equivalence alone. `geometry_output_linkage_checks.csv` independently parses actual PySCF input coordinate blocks and compares them with the retained XYZs: 13 calculation-input coordinate comparisons pass. For Stage 28, `phaseA/s28a.py:unit` writes the selected `xo` to `opt.xyz`, then passes the same `xo` to B3LYP and PBE0 single points. The `result.json` records identify optimization, conformer selection, mapping, thermal corrections, and electronic energies. The M record retains start1 over start2 by 10.3974 kJ/mol. P5/T6 have no selected-alternative conformer comparison in this unit; report the archived optimized reference rather than an exhaustive conformational minimum. Stage-26 source paths and Stage-28 reoptimization must not be conflated.

The requested manuscript number key for 14, 18–23 and 2 was not found in canonical publication sources, which use IDs D0, L02, L06, L12, L21, L23, Q00 and T01–T06/Q01–Q07. Only 15–17 were explicitly mapped by the user. Do not infer the remaining numbering from row order. This blocks unconditional compound-number and numbered-figure certification; it does not mean the underlying geometries are missing. A clarification was requested while the audit continued.

By archive ID the key findings are:

- D0 parent has a retained `stage27/run/sp/tz/opt.xyz` thermochemical reference; the original ISR study uses a **different** aug-cc-pVDZ reference at `stage23/setup/triazine124/`. Both must be preserved with their methods.
- L02 has `stage30/g0/run/units/L02_s1/opt.xyz`, used in G0/P2 measured geometry and protonation screening. The archive states the component uses syn-N4 only; syn-N2 was not established by substitution. L06 uses the neutral directory specified in `stage30/p2/run/P2_RESULTS.json` (T1_L06_s1). L12 has `stage30/g0/run/units/L12_s1/opt.xyz`. These are measured records, not solely molecular preparation. See `stage30/g0/G0_REPORT.md` and `stage30/p2/run/P2_RESULTS.json`.
- L21 and L23 have retained `stage30/p4/run/units/T1_L21_s2/opt.xyz` and `T1_L23_s2/opt.xyz`, respectively. `P4_STOP_REPORT.md` explicitly identifies s2/syn-N2 as kept; `P4_OPTION2_REPORT.md` reports the matched functional comparison. Thus L23 does have a selected optimized conformer used in an archived scientific result. This resolves the archive-ID question potentially intended for compound 22, **conditional on confirming 22=L23**. L23 lacks the Hessian certification needed to call all its species verified minima; an optimized stationary geometry and a proven minimum are different claims.
- Pyrimidine has `stage31/reference/pyrimidine/isr_setup/pyrimidine/R0.xyz`, saved setup arrays, optimization output, `REFERENCE.json` and `ACTUATOR.json`. It is used as the Stage-31 parent reference, not merely preparation. Q00=23 remains unconfirmed as a manuscript-number assertion.
- Retained prospective neutral conformers are linked from `stage31/run/pilot/RELEASE1_REPORT.json` to exact unit XYZs; their graphs are independently checked and original-order copies included. T02 is a kept-pair certification, not a full conformer-ensemble result. These rows are in `COMPOUND_GEOMETRY_PROVENANCE.csv`.

Experimental thermochemistry recovered

The search recovers the exact lead comparisons in Stage 27, not a chemically similar replacement. The evidence is `stage27/STAGE27_CRITERIA.md`, `STAGE27_REPORT.md`, `run/GATE_A.json`, and saved neutral/cation `run/sp/{lut,lutH,cpp,cppH,thq,thqH}/result.json`. `thermochemistry_archive_search_leads.csv` records matching paths and lines from text records across stages, including the early `decision_post26` investigation. The search scans recognized text extensions up to 5 MB and omits duplicate release-mirror content; the file inventory is complete, but this is not a claim to have semantically read every binary or oversized log.

The exact species are 2,3-lutidine (NIST C583619; CAS 583-61-9), 2,3-cyclopentenopyridine / 6,7-dihydro-5H-1-pyrindine (C533379; CAS 533-37-9), and **5,6,7,8**-tetrahydroquinoline (C10500579; CAS 10500-57-9). The last must not be replaced with 1,2,3,4-tetrahydroquinoline. The archive attributes experimental PA/GB to Hunter and Lias (1998), via NIST, retrieved 2026-10-20. Archived experimental PA/GB values are 958.9/927.0, 957.5/925.6, and 966.0/934.1 kJ/mol, respectively.

Independent reconstruction uses saved B3LYP-D3(BJ)/aug-cc-pVDZ electronic energies on B3LYP-D3(BJ)/def2-SVP geometries, plus saved unscaled RRHO enthalpy/Gibbs corrections at 298.15 K and 101325 Pa. H(H⁺)=5RT/2 and the ideal-gas proton entropy reproduce the archived conventions. PA is −ΔH for B+H⁺→BH⁺ and GB is −ΔG; the electronic energy alone is neither thermally corrected PA nor GB. Every absolute and relative deviation is in `EXPERIMENTAL_THERMOCHEMISTRY_VERIFICATION.csv`.

| Relative comparison | Calculated ΔPA | Experimental ΔPA | Calculated ΔGB | Experimental ΔGB |
|---|---:|---:|---:|---:|
| cpp − thq | −9.5272537763 | −8.5 | −9.3237194656 | −8.5 |
| cpp − lut | −1.4959296264 | −1.4 | −1.7819964811 | −1.4 |

Units are kJ/mol. Corresponding signed errors are −1.0273/−0.8237 and −0.0959/−0.3820 kJ/mol; the frozen ±4 kJ/mol relative gate passes. Absolute PA/GB errors of +10.1 to +11.2 kJ/mol remain disclosed. Electronic PA differences are −9.7843 and −1.6808 and are not compared with experimental thermal values.

External corroboration was limited: NIST search results support cpp identity and PA/GB 957.5/925.6 in the Hunter–Lias review at https://srd.nist.gov/JPCRD/jpcrd539.pdf; direct WebBook requests failed and the review PDF exceeded the browser fetch size. The THQ identity is supported by https://webbook.nist.gov/cgi/cbook.cgi?ID=C10500579&Mask=C00. Exact experimental uncertainty and complete primary-reference verification remain PARTIAL, as they did in the archive. No experimental uncertainty was invented. This is a defensible recovered archived calibration with explicitly limited external source verification.

Numerical reporting and denominators

`NUMERICAL_CORRECTIONS.csv` applies the requested QM denominator to full-precision saved values. Original certification bands and frozen decisions stay unchanged. Zero targets are reported by absolute drift, and |QM|≤10⁻⁶ suppresses relative percentages in native property units. For unresolved geometric terms |A|<1 kJ/mol, the physically meaningful absolute error is reported. Conditional predictions at observed coordinates and frozen prospective predictions have separate rows; T02's frozen interval remains an interval.

Four original read-only analyses were independently rerun with their write destinations redirected to `independent_replay/`: triazine closure, triazine compliance/mechanism, methylaminyl reconstruction/root enumeration, and the frozen Stage-17 pole rule. Source files and their read hashes are listed in the replay result JSONs. The script executes no QM backend. These reproduce the six Fukui tests, 79.5581% harmonic retention, six odd modes with vanishing first-order coupling, poles at +2.20313494/−3.91928241, and 6/6 real quadratic roots for each methylaminyl target.

The six-mode sum is **90.0302908651%**, not 90.04%. Methylaminyl benchmark/ISR-1-QM energy ratios are 42.5059063446% (negative target) and 89.7736570609% (positive target); reductions relative to the ISR-1-QM energy are 57.4940936554% and **10.2263429391%**, respectively. The alternate positive benchmark result and fingerprint differ slightly; both remain in the replay output. The 60.4° endpoint is a conformational branch outside the original local envelope. Archived multiple starts support a lowest-found solution, not a global minimum.

`BENCHMARK_DENOMINATOR_AUDIT.csv`, `challenge_denominator_detail.csv`, `cco_denominator_detail.csv` and `break_even_reconstruction.csv` preserve denominators and row-level evidence:

- 31/48 full-cohort certification; 12 setup-invalid challenges from nitroethylene, 1,2,5-oxadiazole and 2H-tetrazole remain. Conditional result is 31/36, consisting of scalar 18/18 and coupled 13/18.
- Pooled comparison is CCO 8/9 and ISR 7/9, with a challenge counted once and declared reduced-order recoveries included. Stage-25 and Stage-28 timing rows have different setup accounting; do not pool them into a universal speed ratio.
- The historical 2.5550/4.4789/7.8047-target setup/optimization-only scenarios reproduce for triazine, butadiene and recovered imidazole. Including triazine's recorded certification costs gives 3.3595 under constant costs, hence strict integer crossover at four. Neither is a measured multi-target amortization experiment. Shared-input conventional compliance has the same prediction cost as ISR.
- Pole rule: TP 6, FN 3, FP 1, TN 5 over 15 classifiable paths; one no-quadratic-root path remains separate in the 16-path cohort. It recognizes 4/4 historically pole-attributed failures; that attribution is retrospective, while threshold application is independently reconstructed.
- The full eight-coordinate Stage-32 sets do not have identical rankings: Spearman 0.88095 (acrolein), 0.57143 (vinylacetylene), different top selections in each. The top choices converge for bonded-only acrolein; they remain different for vinylacetylene, where both pass. Do not claim global ranking identity or a universal bonded-only equality.
- The radical curvature survey was independently rerun from saved arrays in `retrospective_replay/`; its summary exactly equals the archived JSON: 16 radicals, zero exclusions. It concerns omega quadratic predictions, not independently evaluated IP responses. The evidence supports neither a general lower-strain/lower-curvature rule nor a new prospective validation.

Scientific interpretation

`CORE_SCIENTIFIC_CLAIMS_AUDIT.csv` labels mathematical consequences, saved derivative reconstructions, independent historical QM outcomes, genuine prospective forecasts and retrospective interpretations separately. Symmetry selection and retention follow from the model. The six evaluated Fukui endpoints are independent QM tests of that model. Empirical sums of structural increments used to propose new heterocycles are not full ISR inverse-geometry predictions.

The 75% result belongs to T01: A=−17.1821624092 and N=−22.9104484592 kJ/mol, A/N=0.7499705839. `raw_selectivity_reconstruction.csv` recomputes B3LYP and PBE0 A directly from four saved clamped-cation energies per candidate; numerical agreement with the reported A is approximately 10⁻¹⁰ kJ/mol. Corresponding T01 PBE0 A is −17.3467920646 and N is −23.6858007167, giving about 73.2%. The geometry-associated decomposition is conditional on defined clamps/conformers, not a uniquely proven causal partition.

Release-3 certification reports T01 E1, T02 E1 for the kept conformer pair, T03 failing V4 (gamma≈0.430), and Q06 failing; T06 decomposition remains indeterminate. Every six-triazine/six-pyrimidine screening result remains in the copied Fig5 landscape source, with Q07 explicitly a matched reference excluded from the candidate denominator. Frozen predictions and classification criteria were not altered.

`MULTIPROPERTY_EXISTING_EVIDENCE.md` establishes actual two-property endpoint tests from targets, achieved responses, saved output files, root checks and population records. The existence of “coupled” filenames alone was not used as evidence.

Figures and reproducibility

Only Figures 1 and 5 were regenerated. Current publication artwork lives beside the canonical archive at `../ISR_Publication_Figures/`; those scripts were used as presentation dependencies, with canonical scientific CSV inputs. This explicit exception is for artwork, not numerical evidence. Panel arrangement, palette, font sizes and dimensions are preserved. The exports are 600-dpi PNG and vector PDF/SVG, with editable SVG text. Both rendered images were visually inspected; a further Figure-5 label offset was corrected after inspection. `corrected_figures/FIGURE_PROVENANCE.md` describes the unresolved numbering and existing off-scale Q06 convention. No plotted scientific values or failed points were removed. No error percentages appear in this figure version.

The transferable ZIP is an **editor audit package**, not the entire 27.48-GB calculation archive. It includes reports, all-source inventory/checksums, replay results and procedures, figure source tables, geometry copies, and selected evidence. A complete scientific release still requires the original archive files listed in the inventory and the existing `publication_finalization/REPRODUCIBILITY_PACKAGE/` dependency/license information. Original Python/calculation scripts are evidence and must not be executed under this task's no-QM restriction. External software dependencies include NumPy/SciPy, NetworkX, Matplotlib/pandas, historical PySCF/geomeTRIC/D3/Multiwfn and the archived environment records. Only the first group was used for this audit; exact original environments are not automatically recreated by a checksum list.

Conflicting versions are retained: publication README identifies manuscript v3/SI v2 as current within the canonical archive, whereas the adjacent redesigned artwork retains archive IDs. Historical claims of completed prior QC are source-reported, not substitutes for present verification. Full original manuscript-number labels and all primary experimental uncertainty evidence remain missing. `publication_finalization/REPRODUCIBILITY_PACKAGE/RELEASE_LIMITATIONS.md`, `LICENSE_STATUS.md`, `DATA_INVENTORY.md`, `CODE_INVENTORY.md`, and `environment/` document further dependencies; these remain release limitations, not scientific results.

Final issue disposition

| Audit issue | Status | Open item | Genuinely requires new calculations? |
|---|---|---|---|
| 15–17 connectivity, historical atom order and exact saved geometry | PASS | Equivalent hydrogen permutations disclosed | No |
| Archive-ID optimized references and L23 kept conformer use | PASS | Stationary-point/minimum limitations retained | No for provenance; yes only to strengthen untested minimum claims |
| Numbered compounds 14, 18–23 and 2 | PARTIAL | Authoritative number-to-ID key absent | No |
| PA/GB lead values and thermal definitions | PASS | Existing arithmetic recovered with all deviations | No |
| Primary experimental uncertainty/source certification | PARTIAL | Full primary-source record/uncertainties not recovered | No |
| Relative-error and methylaminyl denominators | PASS | Correct replacements supplied, originals preserved | No |
| Cohort/CCO/pole denominator arithmetic | PASS | All invalid/no-root/failed cases retained | No |
| Derivative reuse / general efficiency interpretation | PARTIAL | Historical scenario reproduced; general speedup unproven | Only for a stronger new efficiency claim |
| Symmetry, compliance, retention and six Fukui tests | PASS | 90.04% corrected to 90.03% | No |
| Prospective selectivity, PBE0 and 75% decomposition | PASS | Kept-conformer/indeterminate/negative outcomes retained | No for scoped claim |
| Global conformational minimum claim | FAIL | Not established by archived four-start searches | Yes if that stronger claim is retained; otherwise narrow wording |
| Existing multi-property evaluated evidence | PASS | Common-geometry targets, separate charge-state evaluations | No |
| Figure 1 alignment and Figure 5 archive-ID labels/axis | PASS | Rendered and inspected | No |
| Figure 5 manuscript numeric labels 21/2 | PARTIAL | Need authoritative key; archival IDs retained | No |
| Inventory, SHA-256 and editor ZIP | PASS | Full scientific release still depends on original archive | No |

No new calculations were run or authorized. Remaining administrative, numbering and source-document gaps should be resolved from existing records; stronger global-minimum or general-efficiency claims would require evidence outside this task's allowed scope and should instead be narrowed for submission.
