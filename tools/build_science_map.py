"""Build the Science manuscript reproducibility map from a Level-2 run.

    python -m reproduction.run_all --out RUN
    python tools/build_science_map.py --run RUN --out MAPDIR

Writes MANUSCRIPT_REPRODUCIBILITY_MAP.csv (one row per quantity, plus one row per figure panel, table,
Data S1 sheet and Fig5E.csv), MANUSCRIPT_REPRODUCIBILITY_MAP.md, FIGURE_SOURCE_DATA_INDEX.csv and
ITEM_COVERAGE.csv. Deterministic; reads only the run directory and repository files.
"""
import argparse
import csv
import hashlib
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COLS = ["manuscript_location", "figure_or_table", "panel_or_row", "scientific_quantity", "published_value", "units",
        "original_archive", "original_source_hash", "released_input", "released_script", "reproduction_command",
        "expected_output", "verification_method", "tolerance", "verification_status", "limitations"]
CMD = "python -m reproduction.run_all --out OUT"


def tokens(loc):
    """Figure/table tokens in a manuscript-location string, with ranges expanded."""
    out = set()
    for kind, num, pan, pan2 in re.findall(r"\b(Fig\.|fig\.|figs\.)\s*(S?\d+)([A-H]?)(?:-(?:S?\d+)?([A-H]))?", loc):
        k = "Fig." if kind == "Fig." else "fig."
        if pan and pan2:
            out |= {f"{k}{num}{chr(c)}" for c in range(ord(pan), ord(pan2) + 1)}
        out.add(f"{k}{num}{pan}")
        out.add(f"{k}{num}")
    for kind, a, b in re.findall(r"\b(Table|table|tables)\s*(S?\d+[A-F]?)(?:\s*-\s*(S?\d+[A-F]?))?", loc):
        k = "Table" if kind == "Table" else "table"
        out.add(k + a)
        m = re.match(r"(S?)(\d+)([A-F]?)", a)
        if m.group(3):
            out.add(k + m.group(1) + m.group(2))
        if b:
            mb = re.match(r"(S?)(\d+)([A-F]?)", b)
            if m.group(3) and mb.group(3) and m.group(2) == mb.group(2):
                out |= {f"{k}{m.group(1)}{m.group(2)}{chr(c)}" for c in range(ord(m.group(3)), ord(mb.group(3)) + 1)}
            else:
                out |= {f"{k}{m.group(1)}{n}" for n in range(int(m.group(2)), int(mb.group(2)) + 1)}
    m = re.match(r"Data S1 '?([^'!;]+?)'?(?:!|;|$)", loc)
    if m:
        out.add("DS1:" + m.group(1).strip())
    return out


def lettered_parents(ts):
    """Parent tokens of a row that also names a lettered part (e.g. tableS11 when tableS11A is present)."""
    return {t for t in ts if any(o != t and o.startswith(t) and re.fullmatch(r"[A-H]", o[len(t):]) for o in ts)}


def item_matches(item_tokens, row_tokens):
    """An item matches a row on a shared token, except that a parent token (tableS11) does not match a row naming a
    specific part (table S11A) when the item itself names parts (TS11B has tableS11B): that row belongs to its part."""
    lp = lettered_parents(row_tokens)
    for t in item_tokens & row_tokens:
        if t in lp and any(o != t and o.startswith(t) and re.fullmatch(r"[A-H]", o[len(t):]) for o in item_tokens):
            continue
        return True
    return False


def fig_or_table(loc):
    t = re.search(r"\b((?:Fig|fig)\.\s*S?\d+[A-H]?|(?:Table|table)\s*S?\d+[A-F]?|Eq\.\s*\d+)", loc)
    if t:
        return t.group(1)
    return "Data S1" if loc.startswith("Data S1") else "Main text"


def fmt(v):
    if v == "":
        return ""
    x = float(v)
    return f"{x:.6g}"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    run, out = Path(a.run), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res = list(csv.DictReader(open(run / "RESULTS.csv")))
    mod_inputs = defaultdict(list)
    for r in csv.DictReader(open(run / "MODULE_INPUTS.csv")):
        mod_inputs[r["module"]].append(r)
    prov = {r["original_relpath"]: r for r in csv.DictReader(open(ROOT / "reproduction/INPUT_PROVENANCE.csv"))}
    items = list(csv.DictReader(open(ROOT / "reproduction/MANUSCRIPT_ITEMS.csv")))

    def module_fields(mod):
        ins = mod_inputs.get(mod, [])
        orig = []
        arch = set()
        for r in ins:
            rel = r["input"]
            if rel.startswith("repo:"):
                arch.add("v1 repository (f47bdb6)")
                orig.append(r["sha256"])
            else:
                arch.add(rel.split("/")[0])
                orig.append(prov[rel]["sha256_original"] if rel in prov else r["sha256"])
        dig = hashlib.sha256("\n".join(sorted(orig)).encode()).hexdigest()
        return ("; ".join(sorted(arch)) or "none (closed-form)",
                f"sha256 of sorted original hashes of {len(ins)} module inputs: {dig}" if ins else "",
                f"{len(ins)} files listed for {mod} in MODULE_INPUTS.csv" if ins else "none")

    rows, tok_of = [], {}
    for r in res:
        arch, h, rin = module_fields(r["module"])
        tok_of[r["check_id"]] = tokens(r["manuscript_location"])
        tol = r["tolerance_vs_published"]
        if r["archived_rtol"]:
            tol = (tol + "; " if tol else "") + f"archived rtol {r['archived_rtol']}"
        rows.append({"manuscript_location": r["manuscript_location"], "figure_or_table": fig_or_table(r["manuscript_location"]),
                     "panel_or_row": r["check_id"], "scientific_quantity": r["scientific_quantity"], "published_value": r["published_value"],
                     "units": r["units"], "original_archive": arch, "original_source_hash": h, "released_input": rin,
                     "released_script": f"reproduction/{r['module']}.py",
                     "reproduction_command": f"{CMD}  (row {r['check_id']} of OUT/RESULTS.csv)" if r["result"] != "NOT_COMPUTED" else "not computed at Level 2",
                     "expected_output": fmt(r["reproduced_value"]),
                     "verification_method": r["verification_method"] + (f"; archived value {fmt(r['archived_value'])}" if r["archived_value"] else ""),
                     "tolerance": tol, "verification_status": f"class {r['status_class']} {r['status_class_name']}; {r['result']}",
                     "limitations": r["note"]})
    cov = []
    by_id = {r["check_id"]: r for r in res}
    for it in items:
        toks = {t for t in it["match_tokens"].split(";") if t}
        ids = sorted(c for c, ts in tok_of.items() if item_matches(toks, ts))
        cnt = Counter(by_id[c]["result"] for c in ids)
        cls = Counter(by_id[c]["status_class"] for c in ids)
        summary = ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())) or "no quantitative rows"
        cov.append({"item_id": it["item_id"], "kind": it["kind"], "figure_or_table": it["figure_or_table"], "panel_or_row": it["panel_or_row"],
                    "panel_type": it["panel_type"], "n_rows": len(ids), "results": summary,
                    "classes": ", ".join(f"{k}:{v}" for k, v in sorted(cls.items())), "check_ids": ";".join(ids), "limitations": it["limitations"]})
        if it["panel_type"] in ("schematic",):
            status = "class 5 SCHEMATIC"
        elif it["panel_type"] in ("missing",):
            status = "class 7 UNRESOLVED; item not available"
        elif it["panel_type"].startswith("third-party"):
            status = "class 4 LITERATURE_OR_EXPERIMENTAL_REFERENCE; excluded from release"
        else:
            status = f"{it['panel_type']}; {len(ids)} quantitative rows ({summary})"
        rows.append({"manuscript_location": it["figure_or_table"] + (" " + it["panel_or_row"] if it["panel_or_row"] not in ("all rows", "-") else ""),
                     "figure_or_table": it["figure_or_table"], "panel_or_row": it["panel_or_row"], "scientific_quantity": it["description"],
                     "published_value": "", "units": "", "original_archive": "", "original_source_hash": "",
                     "released_input": "see rows " + (";".join(ids[:12]) + (" ..." if len(ids) > 12 else "")) if ids else "",
                     "released_script": "", "reproduction_command": CMD if ids else "",
                     "expected_output": "", "verification_method": "item-level aggregation of quantitative rows",
                     "tolerance": "", "verification_status": status, "limitations": it["limitations"]})
    with open(out / "MANUSCRIPT_REPRODUCIBILITY_MAP.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(out / "ITEM_COVERAGE.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cov[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(cov)
    with open(out / "FIGURE_SOURCE_DATA_INDEX.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["figure", "panel", "panel_type", "numerical_source_in_release", "level2_rows", "image_regenerated", "notes"])
        for c in cov:
            if c["kind"] != "figure":
                continue
            mods = sorted({by_id[i]["module"] for i in c["check_ids"].split(";") if i})
            w.writerow([c["figure_or_table"], c["panel_or_row"], c["panel_type"],
                        "; ".join(f"reproduction/{m}.py + MODULE_INPUTS.csv" for m in mods) or "none",
                        c["n_rows"], "no", c["limitations"]])
    # human-readable companion
    res_c = Counter(r["result"] for r in res)
    cls_c = Counter((r["status_class"], r["status_class_name"]) for r in res)
    md = ["# Manuscript reproducibility map (Science manuscript, v2.0.0)", "",
          "Generated by `tools/build_science_map.py` from a Level-2 run. Locations and numbering follow the authoritative LaTeX",
          "package (ISR_LaTeX_Spectroscopy_Revision.zip, sha256 2004e3ad...) through `reproduction/AUTHORITATIVE_LOCATIONS.csv`.",
          "The CSV has one row per quantity and one row per figure panel, table part, Data S1 sheet and `data/Fig5E.csv`.", "",
          f"Quantitative rows: {len(res)}", "", "| result | n |", "|---|---:|"]
    md += [f"| {k} | {v} |" for k, v in sorted(res_c.items())]
    md += ["", "| status class | n |", "|---|---:|"] + [f"| {k} {n} | {v} |" for (k, n), v in sorted(cls_c.items())]
    md += ["", "Reading a published or archived value and printing it again is class 3 at best and is never counted as",
           "independent reproduction (class 1) or re-derivation (class 2).", "", "## Items", "",
           "| item | type | rows | results | classes | limitations |", "|---|---|---:|---|---|---|"]
    md += [f"| {c['figure_or_table']} {c['panel_or_row']} | {c['panel_type']} | {c['n_rows']} | {c['results']} | {c['classes']} | {c['limitations']} |" for c in cov]
    disc = [r for r in res if r["result"] == "DISCREPANCY"]
    unres = [r for r in res if r["status_class"] == "7"]
    md += ["", "## Documented discrepancies", ""] + [f"- `{r['check_id']}` ({r['manuscript_location']}): printed {r['published_value']}, "
                                                    f"reproduced {fmt(r['reproduced_value'])}. {r['note']}" for r in disc]
    lim = [r for r in res if r["status_class"] == "8"]
    md += ["", "## Limitations disclosed in the manuscript (class 8)", ""] + [f"- `{r['check_id']}` ({r['manuscript_location']}): "
                                                                         f"{r['scientific_quantity']}. {r['note']}" for r in lim]
    md += ["", "## Unresolved (class 7)", ""] + (["- none"] if not unres else [])
    md += [f"- `{r['check_id']}` ({r['manuscript_location']}): {r['scientific_quantity']} = "
                                               f"{r['published_value']}. {r['note']}" for r in unres]
    md += [f"- {c['figure_or_table']} {c['panel_or_row']}: {c['limitations']}" for c in cov if c["panel_type"] == "missing"]
    (out / "MANUSCRIPT_REPRODUCIBILITY_MAP.md").write_text("\n".join(md) + "\n")
    empty = [c["item_id"] for c in cov if c["n_rows"] == 0 and c["panel_type"] not in ("schematic", "missing") and not c["panel_type"].startswith("third")]
    print(f"{len(rows)} map rows; items without quantitative rows: {empty}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
