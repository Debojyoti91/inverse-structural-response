"""Stage 25 Task 1: reconciled benchmark ledger (zero QM, read-only). Authoritative evidence: per-challenge Stage-23 challenge.json records
(validator classifications of executed QM endpoints) and Stage-24 validation records; report text is never used as a source.
Writes stage25/BENCHMARK_LEDGER.csv."""
import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S23, S24 = ROOT / "stage23/run", ROOT / "stage24/run"
APP = {"ethyl": "A", "cyano_methyl_aminyl": "A", "acrylonitrile": "B", "butadiene": "B", "imidazole": "C", "triazine124": "C"}
CTRL = {"A": ("omega", "eta", "eV", 0.002, 0.002), "B": ("gap", "ip", "eV", 0.008, 0.008), "C": ("fminus", "ip", "e", 0.0008, 0.008)}


def cls(outcome):
    if outcome.startswith("ISR1_CERTIFIED") or outcome.startswith("ISR2_ONLY_CERTIFIED"):
        return "PARTIAL" if outcome.endswith("PARTIAL_TRUST_REGION") else "FULL"
    return "REJECTED"


def main():
    rows = []
    cco = {p.parent.name: json.loads(p.read_text()) for p in (S23 / "cco").glob("*/cco.json")}
    s24 = {}
    for p in S24.glob("challenges/*/*/s23_result.json"):
        s24.setdefault(p.parent.parent.name, {})[p.parent.name] = json.loads(p.read_text())
    s24c = json.loads((S24 / "CANDIDATES.json").read_text())
    for name, app in APP.items():
        ctrl, cons, unit, bc, bk = CTRL[app]
        for kind in ("scalar", "coupled"):
            for sg in ("p", "m"):
                tag = f"{name}_{kind}_{sg}"
                ch = json.loads((S23 / "challenges" / tag / "challenge.json").read_text())
                qm = [a for a in ch["attempts"] if a.get("QM")]
                acc = next((a for a in ch["attempts"] if a["outcome"] == "CERTIFIED"), None)
                fin = acc or (qm[-1] if qm else None)
                r = {"challenge_id": tag, "application": app, "molecule": name, "kind": kind, "sign": "+" if sg == "p" else "-",
                     "controlled": ctrl, "target_controlled": ch["targets"][0], "constraint": cons if kind == "coupled" else "", "unit": unit,
                     "band_controlled": bc, "band_constraint": bk if kind == "coupled" else "",
                     "s23_outcome_label": ch["outcome"], "s23_class": cls(ch["outcome"]), "s23_qm_validations": len(qm),
                     "s23_routes_attempted": ";".join(f"{a['route']}:{a['outcome']}@{a['fraction']:.3f}" for a in ch["attempts"]),
                     "s23_isr1_controlled_error": qm[0]["closure_error"].get(ctrl) if qm else "",
                     "s23_isr1_constraint_drift": (qm[0]["closure_error"].get(cons) if kind == "coupled" else qm[0]["achieved_delta"].get(cons)) if qm else "",
                     "s23_isr1_failures": ";".join(qm[0]["failures"]) if qm else "",
                     "s23_final_route": fin["route"] if fin else "", "s23_final_fraction": fin["fraction"] if fin else "",
                     "s23_final_controlled_error": fin["closure_error"].get(ctrl) if fin else "",
                     "s23_final_constraint_or_crosstalk": (fin["closure_error"].get(cons) if kind == "coupled" else fin["achieved_delta"].get(cons)) if fin else "",
                     "s23_final_dE_QM_kcal": fin["dE_QM_Eh"] * 627.5095 if fin else ""}
                if name in ("acrylonitrile", "imidazole") and kind == "coupled":
                    v, c = s24.get(tag, {}), s24c[name]["challenges"][tag]
                    parts = []
                    for var in ("R2_both", "R2_fixed"):
                        if var in v:
                            x = v[var]
                            parts.append(f"{var}:{'CERTIFIED' if x['accepted'] else 'REJECTED'}(ctrl {x['closure_error'][ctrl]:+.5f}, {cons} {x['closure_error'][cons]:+.5f}, dE {x['dE_QM_Eh'] * 627.5095:.3f} kcal/mol)")
                        else:
                            parts.append(f"{var}:NOT_EXECUTED({','.join(c[var].get('isr2_reasons') or [])})")
                    r["s24_followup"] = "; ".join(parts)
                    r["s24_class"] = "RECOVERED_FULL" if any(v.get(k, {}).get("accepted") for k in ("R2_both",)) else "NOT_RECOVERED"
                else:
                    r["s24_followup"], r["s24_class"] = "not in Stage-24 scope", ""
                k = next((t for t in cco if t == tag), None)
                r["cco_s23"] = (cco[k]["outcome"] + f" ({cco[k]['iterations']} iterates)") if k else ""
                r["current_status"] = r["s23_class"] if r["s24_class"] != "RECOVERED_FULL" else "FULL (Stage-24 reduced ISR-2; Stage-23 REJECTED preserved)"
                rows.append(r)
    out = ROOT / "stage25/BENCHMARK_LEDGER.csv"
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    from collections import Counter
    print("Stage-23 classes:", Counter(r["s23_class"] for r in rows))
    print("Current status:", Counter(r["current_status"] for r in rows))
    print("By application (S23):", {a: dict(Counter(r["s23_class"] for r in rows if r["application"] == a)) for a in "ABC"})


if __name__ == "__main__":
    main()
