"""Transcribe the tables of the manuscript and SI (.docx) to CSV for cross-checking.

The transcriptions are a verification aid: they hold the rounded values *as printed*.
Full-precision values live in ``source_data/`` and the benchmark records. Equation objects
(OMML) inside table cells are not text and appear as empty strings.

Usage: python tools/extract_manuscript_tables.py --main <main.docx> --si <si.docx>
"""
from __future__ import annotations

import argparse
import csv
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
OUT = Path(__file__).resolve().parents[1] / "source_data/manuscript_table_transcriptions"


def tables(docx: Path):
    body = ET.fromstring(zipfile.ZipFile(docx).read("word/document.xml")).find(W + "body")
    caption = None
    for el in body:
        if el.tag == W + "p":
            t = "".join(x.text or "" for x in el.iter(W + "t")).strip()
            if re.match(r"^(Supplementary Table S\d+|Table \d+)\s*\|", t):
                caption = t
        elif el.tag == W + "tbl" and caption:
            rows = [["".join(x.text or "" for x in tc.iter(W + "t")) for tc in tr.iter(W + "tc")] for tr in el.iter(W + "tr")]
            yield caption, rows
            caption = None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", type=Path, required=True)
    ap.add_argument("--si", type=Path, required=True)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    index = []
    for doc in (a.main, a.si):
        for cap, rows in tables(doc):
            m = re.match(r"^(?:Supplementary )?Table (S?\d+)", cap)
            name = ("Table" + m.group(1)) if not m.group(1).startswith("S") else ("SupplementaryTable" + m.group(1))
            with open(OUT / f"{name}.csv", "w", newline="") as fh:
                csv.writer(fh).writerows(rows)
            index.append({"table": name, "caption": cap, "rows": len(rows) - 1, "source_document": doc.name})
    with open(OUT / "INDEX.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(index[0]))
        w.writeheader()
        w.writerows(index)
    print(f"{len(index)} tables written to {OUT}")


if __name__ == "__main__":
    main()
