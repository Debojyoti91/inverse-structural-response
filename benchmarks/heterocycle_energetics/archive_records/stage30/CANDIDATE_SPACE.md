# Stage 30 — Chemical candidate-space specification

The explicit library is in `CANDIDATE_LIBRARY_L1.csv`: 24 new candidates plus 4 development species. It is enumerated **here**, before any Stage-30 QM, and is frozen by hash at P0 approval. No candidate is added, replaced or dropped after any Stage-30 result exists. The one exception is the predeclared validity rules (§4), whose failures stay in every denominator.

## 1. Core, atom map and site identity

- **Core:** the 1,2,4-triazine ring, atom map N1(0) N2(1) C3(2) N4(3) C5(4) C6(5), the same indices as Stages 26–28.
- **Fixed for every candidate:**
  - N1, N2 and N4 remain unsubstituted, two-coordinate, pyridine-type ring nitrogens. These are the three protonation sites, and each cation carries its proton on the intended N (N–H 1.00–1.05 Å; no other heavy atom within 1.9 Å).
  - Ring connectivity is unchanged, and no fusion passes through N1, N2 or N4. Fusion or N-substitution would destroy a site or change its identity.
- **Modifications only at C3 (exocyclic substituent), C5, C6 (substituents) and C5–C6 (annulation).**
- **Mapping is enforced by connectivity, not by coordinates.** The bond graph of every species, from geomeTRIC topology at the L_geo geometry, must contain the core graph under the fixed map. Any change is a MAPPING failure.

## 2. Modification families and physical rationale

| Family | Candidates | Lever on ∠N1–N2–C3 | Role |
|---|---|---|---|
| **C3** substituents | L01 Me, L02 tBu, L03 SiMe₃, L04 Ph, L05 F, L06 OMe, L07 Cl, L08 SMe, L09 NH₂, L10 CN, L11 CF₃ | Ipso-angle rule: σ-donors narrow N2–C3–N4 and open the ortho angle at N2; σ-acceptors close it (Domenicano, Murray-Rust & Vaciago 1983, benzene data) | Main new lever. It acts *adjacent* to the actuator, unlike C5–C6 annulation. Its σ-donor members may also raise ortho (N2) basicity more than meta (N1): a possibly cooperative remainder. Both effects are measured, not assumed. |
| **ANN** C5–C6 annulation | L12 cyclobuta, L13 cyclohepta, L14 benzo, L15 5,5,7,7-tetramethyl-P5, L16 5,7-dihydrofuro[3,4-e] | Exo-angle compression redistributes ring angles (Mills–Nixon-type; Stage 26 mechanism) | Extends the developed P5/T6 series in ring size, aromaticity, buttressing and heteroatom |
| **ELEC** C5/C6 electronic controls | L17 6-Me, L18 5-Me, L19 6-CF₃, L20 5-CF₃ | None intended | Measure *ordinary substitution* effects on N2−N1. L19 is the expected chemistry-only route to N2 preference (EWG next to N1). |
| **COMB** combinations | L21 3-tBu-P5, L22 3-SiMe₃-P5 | Additivity of C3 and annulation levers | Cooperative-design test; **conditional** extension (P4) |
| **COMB-REF** matched references | L23 3-tBu-5,6-Me₂, L24 3-SiMe₃-5,6-Me₂ | Same C3 group without the ring | Isolate the annulation lever in the presence of the C3 group (the P5/M logic) |
| **DEV** development | D0 parent, D1 M, D2 P5, D3 T6 | — | Used to set priors and to check the pipeline. **Never counted as prospective successes.** |

**Frozen sign predictions** for Δθ_par (CSV column `frozen_sign_prediction_dtheta`):
- C3: tBu, SiMe₃, Me and Ph open the angle; F, OMe, Cl and CF₃ close it.
- Annulation: cyclobuta opens it more than P5 does; the 5,7-dihydrofuro analogue opens it; cyclohepta gives ≤ 0.
- No prediction is frozen for SMe, NH₂, CN or benzo, because the benzene data do not determine their sign reliably at a carbon flanked by two nitrogens.

These are classical predictions transferred from benzene. Gate G0 tests them; they are not ISR outputs.

## 3. Why this space and this size

- The library is deliberately small (19 single-lever core candidates plus a 5-member conditional extension). Every member can therefore be measured, which removes measurement selection bias.
- The user's instruction is respected: no large-scale generation until Gate G0 shows that chemically constrained modifications can move the actuator by ρ ≥ 0.5.
- Enumeration is by hand from named families, not by a generator. RDKit is not installed, and a canonical-SMILES / valence check would need it (approval item, `PILOT_PLAN_AND_COST.md §6`).

## 4. Validity requirements (predeclared; failures stay in denominators)

| Item | Rule |
|---|---|
| Composition and charge | Neutral closed-shell singlet; cations +1 singlet; elements H, C, N, O, F, Si, S, Cl only |
| Valence | Standard valences at the L_geo geometry (connectivity-perceived); no carbene, radical or zwitterion |
| Tautomerism | Excluded by construction: 3-OH and 3-SH (oxo/thione tautomers convert a ring N to NH). Checked: **L09 3-NH₂** amino vs the two ring-N-H imino tautomers. The amino form must be lowest by ≥ 10 kJ/mol at L_E//L_geo; otherwise INVALID_TAUTOMER (2 extra neutral optimisations). |
| Competing basic sites | Only ring sites N1/N2/N4 are protonated. Substituent heteroatoms (NH₂ N, OMe O, SMe S, CN N) are not computed. This limitation is reported: the functional quantity is the ring N2−N1 preference, not the global basicity. |
| Stereochemistry | All candidates achiral as drawn. Ring puckers (envelopes, half-chairs, cyclohepta twist-chair) are conformers, not stereoisomers. |
| Conformers | Neutral: starts listed per candidate (`n_conformer_starts`: rotamers of OMe/SMe, phenyl twist, ring puckers); the lowest L_E energy is kept. Cations: start from the lowest neutral conformer, with a second start for OMe/SMe. Each protonation state independently keeps its lowest. Conformer energy gaps are reported (Stage-28 rule). |
| Structural stability | L_geo internal and RKS→UKS stability; L_E gap ≥ 1 eV. Triazine ring planarity: max out-of-plane displacement of ring atoms ≤ 0.10 Å. No bond > 1.3 × its R0 length (no ring opening; checked especially for L12 cyclobuta). Tier-3 species: no imaginary frequency > 30i cm⁻¹. |
| Basis | def2-SVP geometries are in-core for every candidate (≤ 261 bf). aug-cc-pVDZ single points exceed 326 bf for L02, L03, L04, L13, L15 and L21–L24, so they run as direct SCF (measured factor 1.41, Stage 16). |

## 5. Chemical realizability (literature, never computed; never equated with synthesis)

Classes (Stage-28 Q5):
- **(i)** exact compound synthesised and characterised in peer review;
- **(ii)** ring system or substitution pattern made with other substituents;
- **(iii)** registry, vendor or patent mention only;
- **(iv)** nothing found.

**Verified in this stage** (search results, 2026-10-21):
- parent: (i), Paudler & Barton 1966;
- 3-amino-1,2,4-triazine: vendor/CAS 1120-99-6, class (iii) until a primary synthesis is opened;
- 3-(methylthio)-1,2,4-triazine: CAS 28735-21-9, class (iii) until the primary synthesis is opened;
- P5 and T6 ring systems: (ii), ChemistryOpen 2025;
- M: CAS only.

All other candidates are **to be classified in P0** by the same procedure. A patent, vendor or registry entry is never reported as demonstrated synthesis.

**Plausibility flags:**
- L12 cyclobuta-fused (no record found in Stage 26) and L03/L22/L24 C-silyl triazines are physics probes. Their realizability is likely class (iii) or (iv).
- A flagship claim needs an E1 molecule of class (i) or (ii).

## 6. Explicitly excluded (and why)

- Fusion through ring N, N-oxides, N-alkyl/N-H tautomers: site identity changes.
- Boron substituents: a Lewis-acidic B next to N2 can chelate or protodeboronate.
- Charged or zwitterionic candidates; metals.
- Ring-size-3 annulation: no precedent, and the angle demand is outside any plausible regime.
- Disubstituted libraries beyond the two COMB pairs: deferred until additivity is tested (P4).
- Large flexible substituents, e.g. long alkyl chains: conformer cost with no lever value.
