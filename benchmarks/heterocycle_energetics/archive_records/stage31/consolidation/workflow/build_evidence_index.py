"""Evidence index for the ISR-CDFT manuscript (zero QM, read-only on every stage).

  rl_cdftrsp python -B stage31/consolidation/workflow/build_evidence_index.py

Hashes the result files that carry each manuscript claim and writes EVIDENCE_INDEX.json / EVIDENCE_INDEX.csv next to this script.
It writes nothing else. Re-running it later and diffing the two files shows whether any cited evidence has changed."""
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]

# (claim / figure id, path relative to the project root, what it carries)
ENTRIES = [
    ("THEORY", "stage15/ISR_CDFT_THEORY_FREEZE.md", "frozen radical-omega ISR-CDFT definitions, decision tree, frozen numbers, limitations"),
    ("THEORY", "stage23/STAGE23_CRITERIA.md", "property-general ISR-1/ISR-2 criteria, bands, state definitions (closed shell, f-)"),
    ("THEORY", "stage30/MATHEMATICAL_FORMULATION.md", "decomposition N = A + C + R, A_pred = s_B dtheta, design condition"),
    ("THEORY", "stage30/BENCHMARK_AND_BASELINES.md", "frozen V1-V8, E1/E2 classes, arms"),
    ("F1", "results/d3bj_validation/d3bj_validation.json", "D3(BJ) route validation"),
    ("F1", "stage1/stage1_summary.json", "hydroxymethyl Hessian, kappa_omega"),
    ("F1", "stage3/stage3_closure.json", "first ISR-1 closure"),
    ("F2", "stage6/TARGET_SWEEP_SUMMARY.md", "linear vs quadratic sweep, hydroxymethyl"),
    ("F2", "stage7/multi_radical_results.csv", "five-radical pilot"),
    ("F2", "stage11/ten_radical_master_results.csv", "prospective ISR-2 cohort"),
    ("F2", "stage13/STAGE13_PROSPECTIVE_POLE_GUARD.md", "pole guard prospective"),
    ("F2", "stage14/STAGE14_VALIDATION_GATE_ARCHITECTURE.md", "three-gate architecture"),
    ("F2", "stage15/STAGE15_FINAL_VALIDATION.md", "spectator rule, energy audit"),
    ("F2", "stage17/STAGE17_COMPLETION_REPORT.md", "prospective case-level radical validation (5 accepted, 10 nonlinear, 1 unresolved)"),
    ("F2", "stage16/prospective/STAGE16_WAVE2_ANALYSIS_REPORT.md", "103-radical Tier-1 compliance atlas, stability verdict NOT SUFFICIENT"),
    ("F2", "stage16/prospective/stability_a3_verdicts.json", "frozen stability statistics"),
    ("F2", "stage16/prospective/response_atlas_a3.csv", "kappa / tuning-mode atlas"),
    ("F3", "stage20/run/STAGE20_RESULTS.json", "hardness control 6/6"),
    ("F3", "stage21/run/STAGE21_RESULTS.json", "joint omega/eta control 6/6"),
    ("F3", "stage22/STAGE22_REPORT.md", "finite-amplitude joint ISR 12/12"),
    ("F3", "stage23/run/CHALLENGES.csv", "24 cross-application challenges (authoritative 14/4/6)"),
    ("F3", "stage24/run/STAGE24_RESULTS.json", "reduced ISR-2 recovery"),
    ("F3", "stage25/BENCHMARK_LEDGER.csv", "reconciled ledger + Stage-23 erratum"),
    ("F3", "stage28/report/STAGE28_RESULTS.json", "independent three-domain cohort 31/48; CCO 8/9 vs ISR 7/9"),
    ("F4", "stage25/PHYSICAL_CONTROL_RESULTS.json", "actuator demonstrations (triazine angle, acrylonitrile C=C)"),
    ("F4", "stage25/BASELINE_COMPARISON.csv", "ISR vs CCO, break-even"),
    ("F4", "stage25/run/ACTUATOR_SCREEN.json", "actuator retention screen; source of dtheta* = 2.561 deg"),
    ("F4", "stage27/run/STAGE27_RESULTS.json", "Gate A experimental calibration; clamp ladder; s_B source"),
    ("F5", "stage28/phaseA/run/PHASE_A_RESULTS.json", "P5 GEOMETRIC_CONTRIBUTION_ONLY; T6 NOT_DEMONSTRATED"),
    ("F5", "stage30/g0/run/G0_RESULTS.json", "G0 reach probes"),
    ("F5", "stage30/p2/run/P2_RESULTS.json", "19-candidate development screen (0/19 E1)"),
    ("F5", "stage30/p2/run/REPLAY_RESULTS.json", "development arms replay (chemistry-only best)"),
    ("F5", "stage30/p4/run/P4_OPTION3_RESULTS.json", "L21 development E1 (PASS), thin margins"),
    ("F5", "stage30/p4/P4_CONF_REPORT.md", "L21 conformational validation"),
    ("F6", "stage31/library/group1/PREDICTIONS.json", "frozen pre-QM G1 predictions (10:34:11, 2026-10-22)"),
    ("F6", "stage31/library/group2/PREDICTIONS.json", "frozen pre-QM G2 predictions"),
    ("F6", "stage31/freeze/FREEZE_SHA256.json", "scientific freeze before any Stage-31 QM"),
    ("F6", "stage31/reference/pyrimidine/REFERENCE.json", "pyrimidine reference gate PASS; N1...C4 actuator"),
    ("F6", "stage31/run/pilot/RELEASE1_REPORT.json", "Tier 1/2 outcomes, geometry predictions vs observed"),
    ("F6", "stage31/run/release2/RELEASE2_RESULTS.json", "Tier-3a counterfactuals, H_A"),
    ("F6", "stage31/run/release3/RELEASE3_RESULTS.json", "Tier-3b certification T01/T02 E1 (PASS)"),
    ("F6", "stage31/run/q06_sens/Q06_SENS_RESULTS.json", "Q06 rotamer sensitivity (not counted)"),
    ("COST", "stage31/run/pilot/ledger.jsonl", "Release-1 ledger"),
    ("COST", "stage31/run/release2/ledger.jsonl", "Release-2 ledger"),
    ("COST", "stage31/run/release3/ledger.jsonl", "Release-3 ledger"),
    ("COST", "stage31/RELEASE1_SLEEP_ACCOUNTING_CORRECTION.md", "sleep accounting correction"),
    ("NOVELTY", "stage25/NOVELTY_ASSESSMENT.md", "13 DOI-verified references"),
    ("NOVELTY", "stage30/NOVELTY_ASSESSMENT.md", "composition-space and decomposition precedents"),
    ("ERRATA", "stage25/STAGE25_REPORT.md", "Stage-23 headline erratum (16 -> 14 full)"),
    ("ERRATA", "stage30/INTEGRITY_NOTE.md", "Stage-29 INTEGRITY_POST.json overwrite incident"),
    ("ERRATA", "stage31/EXCLUSIONS.json", "invalid A4 population value excluded"),
]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    rows = []
    for cid, rel, what in ENTRIES:
        p = ROOT / rel
        if p.exists():
            st = p.stat()
            rows.append({"claim": cid, "path": rel, "carries": what, "exists": True, "bytes": st.st_size,
                         "mtime": dt.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds"), "sha256": sha(p)})
        else:
            rows.append({"claim": cid, "path": rel, "carries": what, "exists": False, "bytes": None, "mtime": None, "sha256": None})
    out = {"written": dt.datetime.now().isoformat(timespec="seconds"), "root": str(ROOT), "n": len(rows),
           "missing": [r["path"] for r in rows if not r["exists"]], "entries": rows}
    (HERE / "EVIDENCE_INDEX.json").write_text(json.dumps(out, indent=1))
    with (HERE / "EVIDENCE_INDEX.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} entries, {len(out['missing'])} missing: {out['missing']}")


if __name__ == "__main__":
    main()
