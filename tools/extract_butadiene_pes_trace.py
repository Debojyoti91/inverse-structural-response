"""Regenerate the experimental butadiene photoelectron trace withheld from the public Data S1.

The public Data S1 omits the 147 digitized vertices of the experimental X band of trans-1,3-butadiene
(sheet "Butadiene PES", cells B59:F205). They come from Fig. S2 of the electronic supplementary information
of D. M. P. Holland et al., Phys. Chem. Chem. Phys. 26, 15130 (2024), doi:10.1039/D4CP00053F, which replots
the measurement of D. M. P. Holland et al., J. Phys. B 29, 3091 (1996), doi:10.1088/0953-4075/29/14/020.
That supplementary file is distributed by its publisher under its own terms, so the vertices are not
redistributed here. This tool reads them from a copy you obtain yourself.

Retrieval: download the ESI PDF (d4cp00053f1.pdf) linked from https://doi.org/10.1039/D4CP00053F.
The copy used for the manuscript had SHA-256
    050ce7af6ed86c36ec56cdc7cea09bb9a57f34809f3a98a9600561ffb3237084
A different copy (for example, a re-rendered PDF) may give slightly different coordinates.

Method (unchanged from the original extraction): the black trace on page 3 is a vector polyline. Its vertices
are read from the PDF drawing operators with PyMuPDF; there is no raster digitization or point picking. The
energy axis is calibrated by linear least squares against the eight labelled major ticks (9.0 to 9.7 eV);
the original calibration residual was 0.07 meV (root mean square). Heights are measured in PDF points above
the zero line of the calculated (purple) trace, which is the B0 baseline of Data S1. The y axis carries no
scale, so intensities are relative.

Output: CSV with header vertex,pdf_x_pt,pdf_y_pt,binding_energy_eV,height_pt (Python repr of each float).
With the original PDF this reproduces the withheld block byte for byte; its SHA-256 is printed in cell B59 of
the public workbook and is checked here with --expect.

Requires PyMuPDF (`pip install pymupdf`); it is not a dependency of the isr package.
Usage: python tools/extract_butadiene_pes_trace.py d4cp00053f1.pdf trace.csv [--expect SHA256]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import sys
from pathlib import Path

PDF_SHA256 = "050ce7af6ed86c36ec56cdc7cea09bb9a57f34809f3a98a9600561ffb3237084"
LABELS = {"9.0", "9.1", "9.2", "9.3", "9.4", "9.5", "9.6", "9.7"}


def extract(pdf_bytes: bytes):
    try:  # PyMuPDF; imported here so the rest of the repository does not need it
        import pymupdf as fitz
    except ImportError:
        import fitz

    page = fitz.open(stream=pdf_bytes, filetype="pdf")[2]
    labels = {float(w[4]): 0.5 * (w[0] + w[2]) for w in page.get_text("words") if w[4] in LABELS and 255 < w[1] < 262}
    drawings = page.get_drawings()
    ticks = sorted(g["items"][0][1].x for g in drawings
                   if len(g["items"]) == 1 and g["items"][0][0] == "l" and g.get("color") == (0.0, 0.0, 0.0)
                   and abs(g["items"][0][1].x - g["items"][0][2].x) < 1e-6
                   and abs(abs(g["items"][0][1].y - g["items"][0][2].y) - 6.5) < 0.05
                   and max(g["items"][0][1].y, g["items"][0][2].y) > 250)
    if len(ticks) != 8 or len(labels) != 8:
        raise SystemExit(f"unexpected page layout: {len(ticks)} ticks, {len(labels)} labels (expected 8 each)")
    pairs = [(E, min(ticks, key=lambda x: abs(x - xc))) for E, xc in sorted(labels.items())]
    n = len(pairs)
    sx, sy = sum(p[1] for p in pairs), sum(p[0] for p in pairs)
    sxx, sxy = sum(p[1] ** 2 for p in pairs), sum(p[1] * p[0] for p in pairs)
    slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
    icpt = (sy - slope * sx) / n
    rms = (sum((E - (slope * x + icpt)) ** 2 for E, x in pairs) / n) ** 0.5
    traces = {}
    for g in drawings:
        if len(g["items"]) > 50:
            key = "black" if tuple(round(c, 3) for c in g["color"]) == (0.0, 0.0, 0.0) else "purple"
            pts = [(it[1].x, it[1].y) for it in g["items"]] + [(g["items"][-1][2].x, g["items"][-1][2].y)]
            traces.setdefault(key, []).extend(pts)
    for k in traces:
        traces[k] = sorted(set(traces[k]), key=lambda p: p[0])
    zero = max(p[1] for p in traces["purple"])
    rows = [(i + 1, x, y, slope * x + icpt, zero - y) for i, (x, y) in enumerate(traces["black"])]
    return rows, rms


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("pdf", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--expect", help="SHA-256 of the withheld block (cell B59 of the public Data S1)")
    a = ap.parse_args(argv)
    raw = a.pdf.read_bytes()
    pdf_sha = hashlib.sha256(raw).hexdigest()
    rows, rms = extract(raw)
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["vertex", "pdf_x_pt", "pdf_y_pt", "binding_energy_eV", "height_pt"])
    for r in rows:
        w.writerow([r[0]] + [repr(float(v)) for v in r[1:]])
    data = buf.getvalue().encode()
    a.out.write_bytes(data)
    out_sha = hashlib.sha256(data).hexdigest()
    print(f"PDF sha256 {pdf_sha} ({'matches' if pdf_sha == PDF_SHA256 else 'differs from'} the manuscript copy)")
    print(f"{len(rows)} vertices; calibration rms {1000 * rms:.3f} meV; output sha256 {out_sha}")
    if a.expect:
        ok = out_sha == a.expect.lower()
        print("withheld block reproduced exactly" if ok else "output differs from the withheld block")
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
