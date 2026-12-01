"""Build provenance/COMPOUND_NUMBER_KEY.csv: manuscript compound number <-> archive ID.

Matching is by exact canonical SMILES between Supplementary Table S26 (transcribed from the SI)
and the archived compound identity master (RDKit-canonical SMILES of the mapped molecular graphs).
No numbering is inferred from row order.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S26 = ROOT / "source_data/manuscript_table_transcriptions/SupplementaryTableS26.csv"
MASTER = ROOT / "benchmarks/heterocycle_energetics/compound_identity/COMPOUND_IDENTITY_MASTER.csv"
ROLE = {**{str(i): "prospective triazine" for i in range(1, 5)}, "5": "prospective triazine (geometry control)",
        "6": "prospective triazine (chemistry control)", **{str(i): "prospective pyrimidine" for i in range(7, 13)},
        "13": "matched pyrimidine reference (not a candidate)", "14": "triazine parent", "23": "pyrimidine parent"}


def main():
    master = list(csv.DictReader(open(MASTER)))
    by_smiles = {}
    for r in master:
        by_smiles.setdefault(r["canonical_smiles"], []).append(r)
    out = []
    for r in csv.DictReader(open(S26)):
        hits = by_smiles.get(r["Canonical SMILES"], [])
        out.append({"manuscript_number": r["No."], "archive_id": ";".join(h["identifier"] for h in hits),
                    "aliases": ";".join(h["aliases"] for h in hits if h["aliases"]), "canonical_smiles": r["Canonical SMILES"],
                    "formula_S26": r["Formula"], "formula_master": ";".join(h["molecular_formula"] for h in hits),
                    "smiles_match": str(len(hits) == 1), "role": ROLE.get(r["No."], "development")})
    with open(ROOT / "provenance/COMPOUND_NUMBER_KEY.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    bad = [o for o in out if o["smiles_match"] != "True" or o["formula_S26"] != o["formula_master"]]
    print(f"{len(out)} compounds keyed; problems: {len(bad)}")
    for b in bad:
        print("  ", b)


if __name__ == "__main__":
    main()
