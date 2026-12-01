"""Quality control: (1) recompute headline numbers from Phase-2 result files and check the rounded values appear in the
manuscript deliverables; (2) scan deliverables for unsupported claim wording. Writes ../QC_REPORT.md."""
import csv
import json
import re
import zipfile
from pathlib import Path

MI = Path(__file__).resolve().parents[1]
P2 = MI.parent
RES = P2 / "results"
c1 = json.load(open(RES / "case1.json"))
c2 = json.load(open(RES / "case2.json"))
c3 = json.load(open(RES / "case3.json"))
pr = json.load(open(RES / "pole_rule_stage17.json"))
r3 = json.load(open(P2.parents[1] / "run" / "release3" / "RELEASE3_RESULTS.json"))["candidates"]
r2 = json.load(open(P2.parents[1] / "run" / "release2" / "RELEASE2_RESULTS.json"))["candidates"]
mm = json.load(open(P2.parent / "counterfactual" / "MATCHED_METHOD_RESULTS.json"))["M1_replay_G1_certified"]

DOCS = {f: (MI / f).read_text() for f in ("REVISED_SUMMARY.md", "REVISED_RESULTS.md", "REVISED_DISCUSSION.md", "FINAL_FIGURE_CAPTIONS.md",
                                          "METHODS_SI_INTEGRATION.md", "SUBMISSION_READINESS.md", "INTEGRATION_MAP.md", "NOVELTY_AND_PRIOR_ART.md",
                                          "FIGURE_INTEGRATION.md")}
DOCS["CLAIM_TO_EVIDENCE_MATRIX.csv"] = (MI / "CLAIM_TO_EVIDENCE_MATRIX.csv").read_text()
with zipfile.ZipFile(MI / "ISR_Nature_Manuscript_REVISED_COPY_2026-10-26.docx") as z:
    DOCS["REVISED_COPY.docx"] = " ".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", z.read("word/document.xml").decode()))

t1p, t1m = c1["targets"]
checks = [
    # label, computed value, formatted expected string, docs that must contain it
    ("Case 1 relative error +", 100 * t1p["rel_error_vs_target"], "0.55 %", ["REVISED_SUMMARY.md", "REVISED_RESULTS.md", "REVISED_DISCUSSION.md", "REVISED_COPY.docx"]),
    ("Case 1 relative error −", 100 * t1m["rel_error_vs_target"], "1.57 %", ["REVISED_SUMMARY.md", "REVISED_RESULTS.md", "REVISED_COPY.docx"]),
    ("Case 1 energy ratio +", t1p["energy_ratio"], "0.99982", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md", "REVISED_COPY.docx"]),
    ("Case 1 energy ratio −", t1m["energy_ratio"], "0.99947", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md", "REVISED_COPY.docx"]),
    ("Case 1 ΔE_min kcal", t1p["dE_harm_pred_kcal"], "0.302", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 six-mode share", 100 * c2["cum_share_top"][5], "90.0 %", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 PED ring deformation", 100 * c2["compliance_by_PED_category"]["ring deformation"], "45.2", ["FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 PED ring stretch", 100 * c2["compliance_by_PED_category"]["ring stretch"], "42.3", ["FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 retention", c2["actuator"]["retention_rebuilt"], "0.796", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md", "REVISED_COPY.docx"]),
    ("Case 2 QM retention vs target", 100 * c2["stage25_qm"]["p_isr_value"]["qm_dfminus_raw_e"] / 0.010, "78.9 %", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 actuator harmonic kcal", c2["actuator"]["dE_act_full_kcal"], "0.380", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 pre-QM ratio +", c2["stage25_qm"]["p_full"]["ratio_qm_over_preQM_prediction"], "0.987", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 pre-QM ratio −", c2["stage25_qm"]["m_full"]["ratio_qm_over_preQM_prediction"], "1.013", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 certification ratio +", c2["stage25_qm"]["p_full"]["certification_ratio_record"], "0.995", ["REVISED_RESULTS.md"]),
    ("Case 2 certification ratio −", c2["stage25_qm"]["m_full"]["certification_ratio_record"], "1.004", ["REVISED_RESULTS.md"]),
    ("Case 2 unweighted step ratio", c2["euclid"]["euclid_ratio_dE"], "1.417", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 2 PED diag capture min", c2["ped_diagnostics"]["diag_F_capture_min"], "0.87", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md", "METHODS_SI_INTEGRATION.md"]),
    ("Case 2 PED diag capture max", c2["ped_diagnostics"]["diag_F_capture_max"], "1.75", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md", "METHODS_SI_INTEGRATION.md"]),
    ("Case 3 ISR-1 −", 1000 * c3["m005"]["isr1"]["closure_recomputed_eV"], "0.35", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 3 ISR-1 +", 1000 * c3["p005"]["isr1"]["closure_recomputed_eV"], "1.84", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 3 ISR-2 −", 1000 * c3["m005"]["isr2"]["closure_recomputed_eV"], "11.41", ["REVISED_RESULTS.md"]),
    ("Case 3 ISR-2 +", 1000 * c3["p005"]["isr2"]["closure_recomputed_eV"], "44.23", ["REVISED_RESULTS.md"]),
    ("Case 3 pole +", c3["nearest_pole_plus"], "+2.20", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 3 pole −", c3["nearest_pole_minus"], "−3.92", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 3 λ_lin (abs)", abs(c3["m005"]["linear_multiplier"]), "6.83", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 3 benchmark torsion", c3["m005"]["benchmark"]["torsion_mean_deg"], "60.4", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Case 3 benchmark / ISR-1", 100 * c3["m005"]["energy_ratios"]["benchmark_over_isr1_qm"], "42.5 %", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Stage 17 TP", pr["counts_primary"]["TP"], "6 true positives", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Stage 17 FN", pr["counts_primary"]["FN"], "3 false negatives", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Stage 17 FP", pr["counts_primary"]["FP"], "1 false positive", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Stage 17 TN", pr["counts_primary"]["TN"], "5 true negatives", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Stage 17 sensitivity", pr["sensitivity"], "6/9", ["REVISED_RESULTS.md", "SUBMISSION_READINESS.md"]),
    ("Stage 17 specificity", pr["specificity"], "5/6", ["REVISED_RESULTS.md", "SUBMISSION_READINESS.md"]),
    ("T01 N", r3["T01"]["N"], "−22.91", ["REVISED_RESULTS.md", "INTEGRATION_MAP.md"]),
    ("T01 γ", r3["T01"]["decomp"]["gamma"], "0.750", ["REVISED_RESULTS.md", "INTEGRATION_MAP.md"]),
    ("T01 PBE0 γ", r3["T01"]["decomp_pbe0"]["gamma"], "0.732", ["REVISED_RESULTS.md"]),
    ("T02 γ", r3["T02"]["decomp"]["gamma"], "0.565", ["REVISED_RESULTS.md", "INTEGRATION_MAP.md"]),
    ("T02 ρ", r3["T02"]["rho"], "0.533", ["REVISED_RESULTS.md", "INTEGRATION_MAP.md"]),
    ("T03 γ", r2["T03"]["gamma"], "0.430", ["REVISED_RESULTS.md", "INTEGRATION_MAP.md"]),
    ("Replay ISR 2nd E1", mm["curves"]["ISR"][2][0], "52.6", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
    ("Replay CHEM 2nd E1", mm["curves"]["CHEM"][3][0], "48.1", ["REVISED_RESULTS.md", "FINAL_FIGURE_CAPTIONS.md"]),
]
rows = []
for label, val, exp, docs in checks:
    num = re.sub(r"[^\d.]", "", exp.split()[0]) if re.search(r"\d", exp) else None
    sign = -1 if exp.startswith("−") else 1
    ok_val = True
    if "/" in exp:
        a, b = exp.split("/")[0].split()[-1], exp.split("/")[1]
        ok_val = abs(val - float(a) / float(b)) < 1e-9
    elif num and not exp.endswith(("positives", "negatives", "positive", "negative")):
        dec = len(num.split(".")[1]) if "." in num else 0
        ok_val = round(abs(val), dec) == float(num) and (val < 0) == (sign < 0 or exp.startswith("+") and False)
        if exp.startswith("+"):
            ok_val = round(val, dec) == float(num)
    else:
        ok_val = int(val) == int(exp.split()[0])
    missing = [d for d in docs if exp not in DOCS[d]]
    rows.append((label, f"{val:.6g}", exp, "PASS" if ok_val else "FAIL", ", ".join(missing) or "—"))

# unsupported-claim scan (reports every occurrence with context for review)
patterns = {
    "universal": r"\buniversal\w*", "global minimum/optimality": r"global(ly)? (minimum|optim\w*|constrained minimum)",
    "superior/outperform": r"\b(superior\w*|outperform\w*)", "new theorem/law/principle": r"new (minimi[sz]ation )?(theorem|law|variational principle|mathematics)",
    "unprecedented/first": r"\b(unprecedented|for the first time)\b", "418": r"\b418\b", "587": r"\b587\b", "16 full": r"16 full",
    "prospective full-ISR geometry": r"prospective (full[- ]ISR|inverse)[- ]geometry", "geometry predictions (M2 error)": r"worsened all five examined geometry predictions",
    "cross-scaffold transfer": r"cross-(scaffold|family) transfer",
}
scan = []
for name, pat in patterns.items():
    for doc, text in DOCS.items():
        for m in re.finditer(pat, text, re.I):
            ctx = text[max(0, m.start() - 90): m.end() + 90].replace("\n", " ")
            scan.append((name, doc, ctx))

lines = ["# QC report: numerical consistency and claim wording", "",
         "Generated by `scripts/qc_check.py` (read-only). Values are recomputed from Phase-2 `results/*.json` and frozen Stage-31 records and compared with the strings used in the manuscript deliverables.", "",
         "## 1. Numerical consistency", "", "| Quantity | Recomputed | Expected string | Value check | Missing from |", "|---|---|---|---|---|"]
lines += [f"| {a} | {b} | {c} | {d} | {e} |" for a, b, c, d, e in rows]
n_fail = sum(r[3] == "FAIL" for r in rows)
n_miss = sum(r[4] != "—" for r in rows)
lines += ["", f"**{len(rows)} checks: {len(rows) - n_fail} value PASS, {n_fail} FAIL; {n_miss} with a missing occurrence.**", "",
          "## 2. Wording scan (every occurrence; review context)", "",
          "Occurrences inside negations, limitation statements or the 'claims to avoid' lists are expected; anything else must be corrected.", "",
          "| Pattern | Document | Context |", "|---|---|---|"]
lines += [f"| {a} | {b} | …{c.replace('|', '/')}… |" for a, b, c in scan]
(MI / "QC_REPORT.md").write_text("\n".join(lines) + "\n")
print("checks", len(rows), "fail", n_fail, "missing", n_miss, "scan hits", len(scan))
for r in rows:
    if r[3] == "FAIL" or r[4] != "—":
        print(r)
