"""Assemble the revised manuscript as a JSON document model (read-only on the original .docx).

Front matter and Introduction ¶1–5 are taken verbatim from the original manuscript; ¶4 receives the citation
revision and ¶6 the replacement given in INTEGRATION_MAP.md. All other sections come from the integration
deliverables. Output: build/doc_model.json (consumed by build_revised_docx.js)."""
import hashlib
import json
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

MI = Path(__file__).resolve().parents[1]
ORIG = Path("/Users/ddas/Downloads/Inverse Structural Response — Nature Manuscript — Numbered Rendered LaTeX Equations — 2026-10-23.docx")
ORIG_SHA = "6e7be4e56764eb3165c4259cc707e41b008ff0c78d02d6a7c0eecc53df4dc34d"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
M = "{http://schemas.openxmlformats.org/officeDocument/2006/math}"


def original_paragraphs():
    raw = ORIG.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ORIG_SHA, "original manuscript changed since it was read"
    with zipfile.ZipFile(ORIG) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    out = []
    for p in root.find(W + "body"):
        if p.tag != W + "p":
            continue
        st = p.find(W + "pPr/" + W + "pStyle")
        st = st.get(W + "val") if st is not None else ""
        t = "".join(e.text or "" for e in p.iter() if e.tag in (W + "t", M + "t"))
        if t.strip():
            out.append((st, t))
    return out


def inline(text):
    """Very small markdown inline parser: **bold**, *italic*, `code` → runs."""
    text = text.replace("`", "")
    runs, pos = [], 0
    for m in re.finditer(r"\*\*(.+?)\*\*|(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", text):
        if m.start() > pos:
            runs.append({"t": text[pos:m.start()]})
        if m.group(1) is not None:
            runs.append({"t": m.group(1), "b": True})
        else:
            runs.append({"t": m.group(2), "i": True})
        pos = m.end()
    if pos < len(text):
        runs.append({"t": text[pos:]})
    return runs


def parse_md(text, h2="h2", h3="h3", skip_h1=True):
    blocks, lines, i = [], text.split("\n"), 0
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    lines = text.split("\n")
    while i < len(lines):
        ln = lines[i].rstrip()
        s = ln.strip()
        if not s or s == "---" or s.startswith("> "):
            i += 1; continue
        if s.startswith("# "):
            if not skip_h1:
                blocks.append({"type": "h1", "runs": inline(s[2:])})
            i += 1; continue
        if s.startswith("## "):
            blocks.append({"type": h2, "runs": inline(s[3:])}); i += 1; continue
        if s.startswith("### "):
            blocks.append({"type": h3, "runs": inline(s[4:])}); i += 1; continue
        m = re.match(r"^\$\$(.+)\$\$\s*\((\d+)\)\s*$", s)
        if m:
            blocks.append({"type": "eq", "n": int(m.group(2))}); i += 1; continue
        if s.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-{2,}:?", c) for c in cells if c):
                    rows.append([inline(c) for c in cells])
                i += 1
            blocks.append({"type": "table", "rows": rows}); continue
        m = re.match(r"^(\s*)[-*] (.*)$", ln)
        if m:
            blocks.append({"type": "bullet", "level": min(len(m.group(1)) // 2, 2), "runs": inline(m.group(2))}); i += 1; continue
        m = re.match(r"^(\s*)(\d+)\. (.*)$", ln)
        if m:
            blocks.append({"type": "number", "level": min(len(m.group(1)) // 2, 2), "start": int(m.group(2)), "runs": inline(m.group(3))}); i += 1; continue
        blocks.append({"type": "p", "runs": inline(s)}); i += 1
    return blocks


def section_between(text, start, end=None):
    a = text.index(start)
    b = text.index(end, a) if end else len(text)
    return text[a:b]


def main():
    orig = original_paragraphs()
    title = next(t for s, t in orig if s == "Title")
    subtitle = next(t for s, t in orig if s == "Subtitle")
    idx_intro = next(i for i, (s, t) in enumerate(orig) if s.startswith("Heading1") and t == "Introduction")
    idx_res = next(i for i, (s, t) in enumerate(orig) if s.startswith("Heading1") and t == "Results")
    intro = [t for s, t in orig[idx_intro + 1: idx_res]]
    assert len(intro) == 6, len(intro)
    imap = (MI / "INTEGRATION_MAP.md").read_text()
    # ¶4 citation revision (INTEGRATION_MAP §2)
    p4 = intro[3]
    p4 = p4.replace("reported by Fallani and colleagues⁵.", "reported by Fallani and colleagues⁵, and earlier inverse and alchemical design in composition space⁷⁻¹¹.")
    p4 = p4.replace("electronic-structure response methods evaluate derivatives and susceptibilities.", "electronic-structure response methods evaluate derivatives and susceptibilities⁶.")
    intro[3] = p4
    new6 = re.search(r"\*\*Replacement for Introduction ¶6:\*\*\s*\n\s*\n> (.+?)\n", imap, re.S).group(1).strip()
    intro[5] = new6

    blocks = [{"type": "title", "runs": [{"t": title}]}, {"type": "subtitle", "runs": [{"t": subtitle}]},
              {"type": "note", "runs": [{"t": "REVISED COPY prepared 2026-10-26 from the 2026-10-23 manuscript (original file unchanged). Integration deliverables: stage31/consolidation/isr_three_demonstrations/manuscript_integration/."}]}]
    summ = (MI / "REVISED_SUMMARY.md").read_text().split("---")[0]
    blocks += [{"type": "h1", "runs": [{"t": "Summary"}]}] + [b for b in parse_md(summ) if b["type"] == "p"]
    blocks += [{"type": "h1", "runs": [{"t": "Introduction"}]}] + [{"type": "p", "runs": inline(t)} for t in intro]

    res = parse_md((MI / "REVISED_RESULTS.md").read_text())
    blocks.append({"type": "h1", "runs": [{"t": "Results"}]})
    figs = {1: "Figure1_ISR_schematic.png", 2: "Figure2_full_ISR_closure.png", 3: "Figure3_collective_mechanism.png",
            4: "Figure4_nonlinear_limits.png", 5: "Figure5_prospective_heterocycles.png"}
    caps = (MI / "FINAL_FIGURE_CAPTIONS.md").read_text()
    titles = {int(m.group(1)): m.group(2).strip() for m in re.finditer(r"\*\*Fig\. (\d) \| (.+?)\*\*", caps)}
    sec = 0
    for b in res:
        if b["type"] == "h2":
            if sec:
                blocks.append({"type": "figure", "file": figs[sec], "caption": f"Fig. {sec} | {titles[sec]} (full legend in Figure legends)"})
            sec += 1
        blocks.append(b)
    blocks.append({"type": "figure", "file": figs[sec], "caption": f"Fig. {sec} | {titles[sec]} (full legend in Figure legends)"})

    blocks.append({"type": "h1", "runs": [{"t": "Discussion"}]})
    blocks += parse_md((MI / "REVISED_DISCUSSION.md").read_text())

    blocks.append({"type": "h1", "runs": [{"t": "Methods"}]})
    meth = (MI / "METHODS_SI_INTEGRATION.md").read_text()
    partA = section_between(meth, "## Part A. Methods (manuscript-ready)", "## Part B.")
    partA = partA.split("\n", 1)[1]
    blocks += parse_md(partA, h3="h2")

    blocks.append({"type": "h1", "runs": [{"t": "Table 1 | Prospective heterocycle outcomes"}]})
    t1 = section_between(imap, "## 6. Table 1: revised", "## 7.")
    tbl = [b for b in parse_md(t1) if b["type"] == "table"][0]
    blocks.append(tbl)
    note = re.search(r"Table note: (.+)", t1).group(1)
    blocks.append({"type": "p", "runs": inline(note), "small": True})

    blocks.append({"type": "h1", "runs": [{"t": "Figure legends"}]})
    capbody = caps.split("---", 1)[1]
    for b in parse_md(capbody):
        if b["type"] == "p" and b["runs"] and b["runs"][0].get("t", "").startswith("Source data"):
            b["small"] = True
        blocks.append(b)
    blocks.append({"type": "figure", "file": "ExtendedData_selection_replay.png", "caption": "Extended Data Fig. 1 | Candidate-selection replay with certified outcomes (legend above).", "width_in": 3.6})

    blocks.append({"type": "h1", "runs": [{"t": "References"}]})
    refs = section_between((MI / "NOVELTY_AND_PRIOR_ART.md").read_text(), "## 5. Reference list", None)
    for m in re.finditer(r"^(\d+)\. (.+)$", refs, re.M):
        blocks.append({"type": "ref", "n": int(m.group(1)), "runs": inline(m.group(2))})
    blocks.append({"type": "p", "small": True, "runs": [{"t": "All references require bibliographic verification before submission; † marks standard method citations not in the archived literature matrix."}]})

    blocks += [{"type": "h1", "runs": [{"t": "Data availability"}]},
               {"type": "p", "runs": inline("All numerical results derive from archived calculations; the source data for every figure panel are provided as CSV files with SHA-256 hashes of their archived inputs. Repository and permanent identifier: [to be supplied by the author].")},
               {"type": "h1", "runs": [{"t": "Code availability"}]},
               {"type": "p", "runs": inline("Analysis and figure scripts (Python 3.11, PySCF 2.14.0, geomeTRIC 1.1.1, NumPy, SciPy, Matplotlib) and the regeneration driver run_all.sh, which reproduces every reported number and tabular output byte-for-byte from the archive, will be deposited with a permanent identifier: [to be supplied].")}]
    for h in ("Acknowledgements", "Author contributions", "Competing interests"):
        blocks += [{"type": "h1", "runs": [{"t": h}]}, {"type": "p", "runs": [{"t": "[To be completed by the author.]"}]}]

    out = MI / "build"
    out.mkdir(exist_ok=True)
    (out / "doc_model.json").write_text(json.dumps({"blocks": blocks, "fig_dir": str(MI / "figures"), "eq_dir": str(MI / "figures" / "equations")}, ensure_ascii=False, indent=0))
    print("blocks", len(blocks), {t: sum(1 for b in blocks if b["type"] == t) for t in sorted({b["type"] for b in blocks})})


if __name__ == "__main__":
    main()
