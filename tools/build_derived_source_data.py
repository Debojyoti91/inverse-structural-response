"""Assemble derived source-data tables (no new numbers): main Table 1 from archived Figure-5 source files.

Every value is copied from an archived source CSV at its stored precision; the column ``source`` names it.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
F5 = ROOT / "source_data/Figure5"


def rows(p):
    return list(csv.DictReader(open(p)))


def main():
    key = {r["archive_id"]: r["manuscript_number"] for r in rows(ROOT / "provenance/COMPOUND_NUMBER_KEY.csv")}
    fc = {r["system"]: r for r in rows(F5 / "fig5_frozen_forecasts.csv")}
    land = {r["id"]: r for r in rows(F5 / "fig5_tier2_landscape.csv")}
    slope = {r["system"]: r for r in rows(F5 / "fig5_slope_transfer.csv")}
    dec = {r["system"]: r for r in rows(F5 / "fig5_decomposition.csv") if r["functional"] == "B3LYP"}
    role = {"T01": "prospective", "T02": "prospective", "T03": "prospective", "T04": "prospective",
            "T05": "geometry control", "T06": "chemistry control"}
    outcome = {"T01": "certified", "T02": "certified (kept conformer pair)", "T03": "not certified (gamma < 0.5)",
               "T04": "not eligible (rho < 0.5)", "T05": "target not met", "T06": "decomposition indeterminate"}
    out = []
    for s in ("T01", "T02", "T03", "T04", "T05", "T06"):
        f = fc.get(s)
        d = dec.get(s)
        out.append({
            "compound": key[s], "archive_id": s, "role": role[s],
            "A_pred_frozen_low_kJmol": f["forecast_low_kJmol"] if f else "",
            "A_pred_frozen_high_kJmol": f["forecast_high_kJmol"] if f else "",
            "rho": land[s]["rho"],
            "A_cond_kJmol": slope[s]["A_pred_kJmol"] if s in slope else land[s]["A_pred_kJmol"],
            "A_QM_kJmol": d["A"] if d else "",
            "N_QM_kJmol": d["N"] if d else land[s]["N_kJmol"],
            "gamma": d["gamma"] if d else "",
            "outcome": outcome[s],
            "source": ("fig5_frozen_forecasts.csv (A_pred); fig5_tier2_landscape.csv (rho, N for T04/T05, A_cond for T04/T05); "
                       "fig5_slope_transfer.csv (A_cond); fig5_decomposition.csv B3LYP (A, N, gamma)"),
        })
    dst = ROOT / "source_data/Table1/table1_source.csv"
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(dst, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"wrote {dst.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
