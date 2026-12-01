"""Check a manuscript/SI .docx pair against the release: numbering, L21 disclosures, known corrections.

Read-only. Use it to compare the documents the release was audited against with any later version
(for example the L21-corrected master files):

    python tools/check_manuscript_documents.py --main <main.docx> --si <si.docx> [--out validation/MANUSCRIPT_DOCUMENT_CHECK.json]

Reports SHA-256, figure/table caption numbering, the L21 / compound-21 disclosure sentences, every
occurrence of the corrected MAE value (MC-1), and which coverage-map display items are present.
"""
import argparse
import hashlib
import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def paragraphs(docx):
    body = ET.fromstring(zipfile.ZipFile(docx).read("word/document.xml")).find(W + "body")
    for el in body.iter(W + "p"):
        t = "".join(x.text or "" for x in el.iter(W + "t")).strip()
        if t:
            yield t


def analyse(docx: Path):
    ps = list(paragraphs(docx))
    text = "\n".join(ps)
    caps = {
        "main_figures": sorted({int(m) for m in re.findall(r"^Fig\. (\d+) \|", text, re.M)}),
        "extended_data_figures": sorted({int(m) for m in re.findall(r"^Extended Data Fig\. (\d+) \|", text, re.M)}),
        "main_tables": sorted({int(m) for m in re.findall(r"^Table (\d+) \|", text, re.M)}),
        "supplementary_tables": sorted({int(m) for m in re.findall(r"^Supplementary Table S(\d+) \|", text, re.M)}),
        "supplementary_figures": sorted({int(m) for m in re.findall(r"^Supplementary Fig\. (\d+) \|", text, re.M)}),
    }
    l21 = [p for p in ps if re.search(r"compound 21|development compound|\b21\b.*(matched-reference|linkage)|L21", p)]
    mae = [p[max(0, p.find("MAE") - 60):p.find("MAE") + 160] for p in ps if "MAE" in p]
    return {"file": docx.name, "sha256": hashlib.sha256(docx.read_bytes()).hexdigest(), "captions": caps,
            "l21_disclosure_paragraphs": [p[:400] for p in l21], "mae_mentions": mae,
            "mentions_0p22_MAE": any("0.22 MV/cm" in m for m in mae)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", type=Path, required=True)
    ap.add_argument("--si", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    res = {"main": analyse(a.main), "si": analyse(a.si)}
    c = res["main"]["captions"]
    s = res["si"]["captions"]
    res["numbering_matches_release_coverage"] = (c["main_figures"] == list(range(1, 7)) and c["extended_data_figures"] == list(range(1, 11))
                                                 and c["main_tables"] == [1] and s["supplementary_tables"] == list(range(1, 30))
                                                 and s["supplementary_figures"] == [1])
    txt = json.dumps(res, indent=1, ensure_ascii=False)
    if a.out:
        a.out.write_text(txt + "\n")
    print(txt[:4000])


if __name__ == "__main__":
    main()
