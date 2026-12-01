"""Figure-5 source data (zero QM): prospective heterocycle application, read from frozen Stage-28/30/31 records only.
Writes ../source_data/fig5_*.csv and ../source_data/fig5_inputs_sha256.json."""
import csv
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
MI = HERE.parent
ROOT = MI.parents[3]
OUT = MI / "source_data" / "Fig5"
OUT.mkdir(exist_ok=True)
READ = {}


def jl(rel):
    p = ROOT / rel
    READ[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    return json.loads(p.read_text())


def txt(rel):
    p = ROOT / rel
    READ[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    return p.read_text()


def w(name, header, rows):
    with open(OUT / name, "w", newline="") as fh:
        cw = csv.writer(fh)
        cw.writerow(header)
        cw.writerows(rows)


R2 = jl("stage31/run/release2/RELEASE2_RESULTS.json")["candidates"]
R3 = jl("stage31/run/release3/RELEASE3_RESULTS.json")["candidates"]
S28 = jl("stage28/report/STAGE28_RESULTS.json")["phase_A"]
L21 = jl("stage30/p4/run/P4_OPTION3_RESULTS.json")
M1 = jl("stage31/consolidation/counterfactual/MATCHED_METHOD_RESULTS.json")["M1_replay_G1_certified"]
Q6S = jl("stage31/run/q06_sens/Q06_SENS_RESULTS.json")

# (a) slope transfer: A_pred = s_B * dc versus same-composition counterfactual A
p5 = S28["scaffolds"]["P5"]["Q2"]["angle_contribution"]["N2-N1"]
rows = [["P5", "development (Stage 28)", p5["A_pred"], p5["A_b3lyp"], p5["A_pbe0"], "determinate"],
        ["L21", "development (Stage 30)", L21["criteria"]["V2"]["A_pred"], L21["criteria"]["V2"]["A_par"], L21["criteria"]["V2"]["A_PBE0"], "determinate"]]
for k in ("T01", "T02", "T03", "T06", "Q06"):
    c = R2[k]
    status = "determinate" if c["decomposition_determinate"] and c["q2_class"] == "AGREE" and k != "T06" else ("indeterminate decomposition" if k == "T06" else "not resolved (|A| < 1 kJ/mol)")
    rows.append([k, "prospective (Stage 31)" + (" control" if c["role"] == "control" else ""), c["A_pred_cert"], c["A"], c["A_pbe0"], status])
w("fig5_slope_transfer.csv", ["system", "study", "A_pred_kJmol", "A_B3LYP_kJmol", "A_PBE0_kJmol", "status"], rows)

# (b) decomposition N = A + C + R (signed reaction-energy terms, kJ/mol)
rows = [["L21", "B3LYP", L21["decomposition_B3LYP"]["A_par"], L21["decomposition_B3LYP"]["C_par"], L21["decomposition_B3LYP"]["R_par"], L21["decomposition_B3LYP"]["N_par"], L21["criteria"]["V4"]["gamma"], "E1 (PASS), development"],
        ["L21", "PBE0", L21["decomposition_PBE0"]["A_par"], L21["decomposition_PBE0"]["C_par"], L21["decomposition_PBE0"]["R_par"], L21["decomposition_PBE0"]["N_par"], L21["decomposition_PBE0"]["gamma"], ""]]
for k in ("T01", "T02"):
    d, p = R3[k]["decomp"], R3[k]["decomp_pbe0"]
    rows.append([k, "B3LYP", d["A"], d["C"], d["R"], d["N"], d["gamma"], R3[k]["verdict"]])
    rows.append([k, "PBE0", p["A"], p["C"], p["R"], p["N"], p["gamma"], ""])
for k, lab in (("T03", "NOT_E1 (FAIL, V4)"), ("T06", "decomposition INDETERMINATE"), ("Q06", "NOT_E1 (FAIL)")):
    c = R2[k]
    rows.append([k, "B3LYP", c["A"], c["C"], c["R"], c["N"], c["gamma"], lab])
w("fig5_decomposition.csv", ["system", "functional", "A", "C", "R", "N", "gamma", "verdict"], rows)

# (c) Tier-2 outcome landscape (Release-1 table: N measured, rho, class) for all 13 candidates
r1 = txt("stage31/RELEASE1_REPORT.md")
rows = []
for m in re.finditer(r"^\| (T0\d|Q0\d) \| ([^|]+)\| \*\*([^*]+)\*\* ⚠? ?\| ([^|]*)\| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([^|]*)\|", r1, re.M):
    sid, _, N, _, apred, rest, ratio, rho, cls, flag = [x.strip() for x in m.groups()]
    num = lambda s: float(s.replace("−", "-").replace("+", ""))
    rows.append([sid, "1,2,4-triazine" if sid.startswith("T") else "pyrimidine", num(N), num(rho), num(apred), cls, flag,
                 -6.66 if sid.startswith("T") else -3.218])
assert len(rows) == 13, len(rows)
w("fig5_tier2_landscape.csv", ["id", "family", "N_kJmol", "rho", "A_pred_kJmol", "tier2_class", "flag", "tau_kJmol"], rows)

# (d) T02 conformer pairings and (e) thermal robustness (T01, T02)
r3 = txt("stage31/RELEASE3_REPORT.md")
pair = re.findall(r"^\| (syn-\d / syn-\d)(?: \(kept\))? \| \*?\*?(−?[\d.]+)\*?\*? \| yes \|", r3, re.M)
pair = [(p, float(n.replace("−", "-"))) for p, n in pair]
assert len(pair) == 4, pair
rows = [[p, n, "kept" if i == 0 else "alternative"] for i, (p, n) in enumerate(pair)]
rows.append(["electronic Boltzmann (298 K)", R3["T02"]["conformers"]["N_population_electronic_298"], "population"])
w("fig5_t02_conformers.csv", ["pairing_N2H_N1H", "N_kJmol", "kind"], rows)
rows = []
for k in ("T01", "T02"):
    for T, g in R3[k]["thermo"]["ddG_by_T"].items():
        rows.append([k, float(T), g, R3[k]["N"], R3[k]["thermo"]["qrrho298"]])
w("fig5_thermal.csv", ["system", "T_K", "ddG_kJmol", "N_electronic_kJmol", "qRRHO_298_kJmol"], rows)

# (f) selection replay with certified outcomes (descriptive, n = 6)
rows = []
for arm, pts in M1["curves"].items():
    for core, ntarget, ne1, mol in pts:
        rows.append([arm, core, ntarget, ne1, mol])
for core, ntarget, ne1, mol in M1["SENS_curve"]:
    rows.append(["SENS", core, ntarget, ne1, mol])
(MI / "source_data" / "ExtendedData1").mkdir(parents=True, exist_ok=True)
w("../ExtendedData1/fig5_selection_replay.csv", ["arm", "cumulative_alloc_core_h", "targets_met", "certified_E1", "molecule"], rows)

# Q06 rotamer sensitivity (separately labelled)
w("fig5_q06_sensitivity.csv", ["quantity", "value_kJmol"], [["N frozen (syn rotamer)", Q6S["frozen"]["N"]], ["A frozen", Q6S["frozen"]["A"]],
                                                         ["N sensitivity (anti N3H+)", Q6S["sensitivity"]["N"]], ["A sensitivity", Q6S["S2_decomposition"]["A"]]])
(OUT / "fig5_inputs_sha256.json").write_text(json.dumps(READ, indent=1))
print("fig5 data ok", {k: v[:12] for k, v in READ.items()})
