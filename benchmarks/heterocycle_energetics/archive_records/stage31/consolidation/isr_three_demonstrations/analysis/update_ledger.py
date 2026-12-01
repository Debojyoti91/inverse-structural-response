"""Phase-2 ledger update. Keeps every Phase-1 column and status unchanged; adds phase2_status / phase2_note and
appends Phase-2 claims (IDs prefixed P2-). Re-running is idempotent (it rebuilds from the Phase-1 columns)."""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

LEDGER = C.DEMO / "EVIDENCE_LEDGER.csv"

P2 = {
    "C1-03": ("VERIFIED", "20/20 files in stage23/freeze/FREEZE_SHA256.json match today (results/case1.json freeze)"),
    "C1-04": ("VERIFIED", "re-parsed raw Multiwfn 8-decimal charges: +0.01005485 e (results/case1.json)"),
    "C1-05": ("VERIFIED", "re-parsed raw Multiwfn charges: -0.00984324 e"),
    "C1-07": ("VERIFIED", "also from raw SCF energies: 0.999815 / 0.999470; definition from s23_engine.validate_cs"),
    "C1-10": ("INCONCLUSIVE", "unchanged; no two-scale f- gradient exists"),
    "C1-11": ("INCONCLUSIVE", "unchanged; Stage-28 replicates carry PBE0 checks, the 1,2,4-triazine endpoints do not"),
    "C1-15": ("SOURCE-REPORTED", "not recomputed in Phase 2 (alternative, not selected)"),
    "C1-16": ("VERIFIED (record)", "stage28 challenge.json: closures -5.67e-4/-4.07e-4 e (1,2,3-triazine), -3.7e-5/-1.9e-5 e (thiadiazole); PBE0 values remain SOURCE-REPORTED"),
    "C1-19": ("VERIFIED (model only)", "recomputed 1.41709 (vibrational-subspace minimum-norm step) = M4 record; raw-Cartesian-gradient variant 1.40697"),
    "C1-20": ("VERIFIED (record)", "stage25/BASELINE_COMPARISON.csv rows read"),
    "C1-22": ("FAIL", "headline stays FAIL; recount of CHALLENGES.csv gives 14 full (12 ISR-1 + 2 ISR-2) / 4 partial / 6 rejected (VERIFIED)"),
    "C2-04": ("VERIFIED", "Pulay-Fogarasi PED from archived K and N (MODE_CHARACTER_ANALYSIS.md); limitation: diagonal-F capture 0.87-1.75"),
    "C2-06": ("VERIFIED", "recomputed r = 0.7955813063 from a numerical Wilson row (screen 0.7955813062)"),
    "C2-12": ("VERIFIED", "denominator = 1/2 q^T K q of the Eckart mode projection of the QM-relaxed constrained geometry (s25_qm.demo); rebuilt 0.99456 / 1.00425 vs record 0.99457 / 1.00424"),
    "C2-14": ("VERIFIED (record)", "demo.json unconstrained_relaxation: rmsd 0.00186 A, Delta f- 1.15e-6 e"),
    "C3-01": ("VERIFIED", "mtimes: cohort 23:06:21 < first Stage-11 W point 23:14:22 < first methylaminyl W point 23:25:22 (mtime = last modification)"),
    "C3-06": ("VERIFIED (poles) / SOURCE-REPORTED (W006 closure is a record value)", "W006 endpoint closures 11.40 / 44.26 meV read from stage11 w_scale_sensitivity records"),
    "C3-11": ("VERIFIED", "recomputed mirror parity -0.9999 (pole -3.919) and -1.0000 (pole +2.203); approximate Cs, mirror match 0.014 A"),
    "C3-12": ("VERIFIED (roots) / SOURCE-REPORTED (SLSQP search)", "independent spectral enumeration: 6/6 real roots per sign, lambda agree to 2e-12, inertia classes agree, selected root = lowest harmonic energy"),
    "C3-19": ("VERIFIED", "stage13/qm_endpoint_validation.csv: 14 quadratic PASS, 2 NO_QUADRATIC_ROOT; guard_outcome TRUE_SAFE 14"),
    "C3-20": ("VERIFIED", "frozen rule applied out-of-sample to Stage 17 after POLE_RULE_PREDECLARATION.md: sensitivity 6/9, specificity 5/6 (POLE_RULE_VALIDATION.md)"),
    "C3-21": ("FAIL", "my Phase-1 statement is contradicted by the source data: the margins are 5.43e-8 and 4.03e-5 (not 5.43 and 4.03; Phase-1 printout truncated the exponent), poles_between_zero_and_lambda = 0, and all 4 pole-attributed paths are flagged. See ERRATUM_PHASE1.md"),
}

NEW = [
    ["P2-01", "1", "Archived arrays satisfy the stated conventions", "N^T M N = I (1.8e-15); N^T H N = diag K (5e-15 rel); J = N^T g (7e-18)", "stage23/setup/triazine124/system.npz", "recomputed", "VERIFIED", "", "integer nominal masses are the project convention"],
    ["P2-02", "1", "QM endpoint geometry equals r0 + N Q", "max |difference| 4.9e-13 A (both signs, s = 0.5 and 1.0, fresh)", "stage23/run/challenges/triazine124_scalar_*/isr1/qm/*_N.out", "parsed [INPUT] coordinates", "VERIFIED", "", ""],
    ["P2-03", "1", "Displacement magnitude definitions differ between records", "Eckart-frame |N Q|: rms 0.00928, max 0.01870 A; Stage-23 structure_metrics (unweighted Kabsch alignment): rms 0.00905, max 0.02069 A", "results/case1.json; scripts/run_stage7_multi_radical_pilot.py geometry_qc", "definition check", "VERIFIED", "", "report both with definitions"],
    ["P2-04", "1", "ISR-1 endpoint is not a stationary structure", "QM max atom force 1.31 nN at the +0.010 e structure; 0.65 nN not held by the angle actuator", "stage25/PHYSICAL_CONTROL_RESULTS.json", "record", "VERIFIED (record)", "", "the target is attained only while the structure is held"],
    ["P2-05", "1", "Constrained optimality of the scalar ISR-1 endpoint", "no constrained QM optimisation for the scalar f- target exists", "stage23, stage25", "absence", "INCONCLUSIVE", "a constrained QM optimisation (new QM)", "coupled-target CCO strain 0.297 vs ISR 0.304 kcal/mol is the nearest evidence"],
    ["P2-06", "2", "Compliance by internal-coordinate category", "ring deformation 45.2 %, ring stretch 42.3 %, C-H in-plane bend 12.1 %, C-H stretch 0.4 %, out-of-plane 0", "results/case2.json", "PED-weighted", "VERIFIED", "", "PED with diagonal F"],
    ["P2-07", "2", "Finite internal-coordinate changes of the ISR-1 structure (+0.010 e)", "angle N1-N2-C3 +2.046, C6-N1-N2 -1.699, N2-C3-N4 -0.744 deg; ring bonds <= 0.0063 A", "results/case2.json", "geometry at r0 + N Q", "VERIFIED", "", ""],
    ["P2-08", "2", "Retention 79.6 % = fraction of the target property change kept when only angle N1-N2-C3 is held at its ISR-1 value and everything else relaxes; equals the K^-1-metric cos^2 and the compliance ratio kappa_clamp/kappa", "harmonic 0.007956 e (79.6 %); QM 0.007885 e = 78.9 % of target, 78.4 % of the QM ISR-1 response", "results/case2.json; stage25/run/demo/triazine124_p_isr_value", "recomputed + raw Multiwfn", "VERIFIED", "", "QM clamp = geomeTRIC constrained optimisation on the QM surface"],
    ["P2-09", "2", "Harmonic and QM energy at the ISR-1-value clamp", "r dE_ISR = 0.2405 vs QM 0.2380 kcal/mol", "same", "closed form + raw SCF", "VERIFIED", "", ""],
    ["P2-10", "2", "Angle-only (unrelaxed) displacement is a different object", "2.56 deg with nothing relaxed: harmonic 0.557 kcal/mol for Delta f- 0.0110 e", "results/case2.json", "model only", "VERIFIED (model only)", "never computed by QM", "must not be conflated with the angle-clamped QM optimum"],
    ["P2-11", "3", "Archived methylaminyl normal modes use integer nominal masses", "N^T M N = I to 1.3e-15 with C 12, N 14, H 1", "stage10/screening/methylaminyl/stage1/normal_modes.npy", "recomputed", "VERIFIED", "", ""],
    ["P2-12", "3", "ISR-2 +0.05 eV endpoint also violates the covalent bond-change rule", "geometry_valid False; max bond change 0.302 A (> 0.30)", "stage11/methylaminyl/targets/quadratic_p005.json", "record", "VERIFIED (record)", "", "rectilinear torsion extrapolation stretches C-H bonds"],
    ["P2-13", "3", "Surrogate torsion amplitude vs QM conformational branch", "ISR-2 mean H-C-N-H rotation 30.2 / 39.7 deg (rectilinear); benchmark 60.4 / 0.5 deg", "results/case3.json", "dihedrals from rebuilt / fingerprint geometries", "VERIFIED", "", "sign of the 60 deg rotation is not meaningful (mirror-equivalent)"],
    ["P2-14", "3", "Benchmark energy relative to ISR-1 QM energy", "0.4251 (-0.05 eV) and 0.8977 (+0.05 eV)", "stage12 benchmark fingerprints; stage11 target fingerprints", "raw fingerprint energies", "VERIFIED", "", "the reported '43 %' is 42.5 % rounded"],
    ["P2-15", "3", "Frozen guard on Stage 17: per-criterion behaviour", "all 4 pole-attributed paths flagged (margin 5.4e-8..5.6e-3); 3 false safes: 1-hydroxyethyl +0.05 (cond 848), cyano(methyl)aminyl -0.05 (ratio 1.157), methyloxidanyl -0.05 (electronic event); 1 conservative flag methoxycarbonyl -0.05 (cond 1270)", "results/pole_rule_stage17.json", "frozen rule; metrics recomputed to 3e-12", "VERIFIED", "", "n = 15; descriptive"],
]


def main():
    rows = list(csv.DictReader(open(LEDGER)))
    base = ["claim_id", "case", "claim", "value", "source_path", "verification_method", "status", "missing_dependency", "note"]
    out = []
    for r in rows:
        if r["claim_id"].startswith("P2-"):
            continue
        st, note = P2.get(r["claim_id"], (r["status"], "unchanged"))
        out.append([r[k] for k in base] + [st, note])
    for n in NEW:
        out.append(n + [n[6], "new in Phase 2"])
    C.wcsv(LEDGER, base + ["phase2_status", "phase2_note"], out)
    from collections import Counter
    print(Counter(x[-2].split(" (")[0].split(" /")[0] for x in out))


if __name__ == "__main__":
    main()
