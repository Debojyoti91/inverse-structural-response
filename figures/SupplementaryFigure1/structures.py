"""Portable 2-D structure depictions of the 23 heterocycle compound records (Supplementary Fig. 1; Fig. 5g).

Release copy of ``benchmarks/heterocycle_energetics/compound_identity/generate_chemical_structures.py``
(the original, kept verbatim, reads hard-coded archive paths). Changes:

* graphs are read from the released verbatim archive records (the same files the original read):
  ``stage31/library/group{1,2}/library.csv`` (``smiles_mapped``) and ``stage30/p0/build/p0_build.py`` (``SMI``);
* the drawing function ``depict`` is copied unchanged, except for optional ``fontweight`` and ``label_fontsize``
  arguments whose defaults reproduce the original output;
* no CSV/SDF records are rewritten. Identity checks are reported instead (formula, ordered elements and
  bond list against the archived BUILD_REPORT records; canonical SMILES against the released identity
  master and against Supplementary Table S26; manuscript numbers from provenance/COMPOUND_NUMBER_KEY.csv).

No force field, 3-D embedding, QM or optimisation is used. Requires RDKit (verified with 2024.09.6) and matplotlib.

Usage: python figures/SupplementaryFigure1/structures.py [--out build/supplementary_figure1]
"""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdDepictor, rdMolDescriptors  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AR = ROOT / "benchmarks/heterocycle_energetics/archive_records"
sys.path.insert(0, str(ROOT / "figures/shared"))
import isr_plot_style  # noqa: E402,F401  (sets the shared rcParams, as the original import did)

INK = '#344054'; BLUE = '#376985'
IDS = ['D0', 'D1', 'D2', 'D3', 'L02', 'L06', 'L12', 'L21', 'L23'] + [f'T{i:02d}' for i in range(1, 7)] + ['Q00'] + [f'Q{i:02d}' for i in range(1, 8)]
ALIAS = {'D0': '1,2,4-triazine parent', 'D1': 'M', 'D2': 'P5', 'D3': 'T6', 'Q00': 'pyrimidine parent', 'Q07': 'matched reference'}
SECTIONS = [('a', 'Parent and development', ['D0', 'D1', 'D2', 'D3', 'L02', 'L06', 'L12', 'L21', 'L23']),
            ('b', 'Prospective triazines', [f'T{i:02d}' for i in range(1, 7)]),
            ('c', 'Pyrimidines and matched reference', ['Q00'] + [f'Q{i:02d}' for i in range(1, 8)])]


def rows(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def depict(ax, mol, label, fontsize=8, fontweight=None, label_fontsize=None):
    """Unchanged drawing code of the original script (``fontweight=None, label_fontsize=None`` reproduce it exactly)."""
    m = Chem.Mol(mol)
    mapnums = [a.GetAtomMapNum() for a in m.GetAtoms()]
    for a in m.GetAtoms(): a.SetAtomMapNum(0)
    rdDepictor.Compute2DCoords(m)
    Chem.Kekulize(m, clearAromaticFlags=True)
    xy = np.array([[m.GetConformer().GetAtomPosition(i).x, m.GetConformer().GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    core = [mapnums.index(i) for i in range(1, 7)]
    origin = xy[core].mean(axis=0); xy -= origin
    angles = np.arange(6) * np.pi / 3; target = np.column_stack((np.cos(angles), np.sin(angles)))
    u, _, vt = np.linalg.svd(xy[core].T @ target); xy = xy @ (u @ vt)
    ax.set_aspect('equal'); ax.axis('off')
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); p = xy[i].copy(); q = xy[j].copy(); v = q - p; v = v / np.linalg.norm(v); normal = np.array([-v[1], v[0]])
        if m.GetAtomWithIdx(i).GetSymbol() != 'C': p += v * .26
        if m.GetAtomWithIdx(j).GetSymbol() != 'C': q -= v * .26
        count = int(b.GetBondTypeAsDouble()); offsets = {1: [0], 2: [-.065, .065], 3: [-.085, 0, .085]}.get(count, [0])
        for d in offsets: ax.plot([p[0] + d * normal[0], q[0] + d * normal[0]], [p[1] + d * normal[1], q[1] + d * normal[1]], lw=.85, color=INK, solid_capstyle='round', zorder=1)
    for a in m.GetAtoms():
        if a.GetSymbol() != 'C':
            x, y = xy[a.GetIdx()]; ax.text(x, y, a.GetSymbol() + (r'$_{%s}$' % mapnums[a.GetIdx()] if a.GetSymbol() == 'N' and mapnums[a.GetIdx()] else ''), fontsize=fontsize, color=BLUE if a.GetSymbol() == 'N' else INK, ha='center', va='center', zorder=3, bbox=dict(facecolor='white', edgecolor='none', pad=.2))
    lo = xy.min(axis=0) - .45; hi = xy.max(axis=0) + .45
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1] - .38, hi[1] + .15)
    kw = {} if fontweight is None else {'fontweight': fontweight}
    ax.text(.5, -.04, label, transform=ax.transAxes, ha='center', va='top', fontsize=label_fontsize or fontsize, color=INK, **kw)


def ordered(m):
    core = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    order = [core[i] for i in range(1, 7)] + [a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum() not in range(1, 7) and a.GetAtomicNum() > 1]
    return Chem.AddHs(Chem.RenumberAtoms(m, order))


def load_graphs():
    """Mapped SMILES exactly as the original script read them, from the released archive records."""
    libs = {r['id']: r for g in (1, 2) for r in rows(AR / f'stage31/library/group{g}/library.csv')}
    tree = ast.parse((AR / 'stage30/p0/build/p0_build.py').read_text())
    smis = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'SMI' for t in n.targets))
    return {i: (libs[i]['smiles_mapped'] if i in libs else smis[i]) for i in IDS}


def number_key():
    return {r['archive_id']: r['manuscript_number'] for r in rows(ROOT / 'provenance/COMPOUND_NUMBER_KEY.csv')}


def identity_checks(graphs):
    build31 = {}
    for g in (1, 2):
        build31.update(json.loads((AR / f'stage31/library/group{g}/build/BUILD_REPORT.json').read_text())['records'])
    b30 = json.loads((AR / 'stage30/p0/library/BUILD_REPORT.json').read_text())
    build30 = b30.get('records', b30)
    master = {r['identifier']: r for r in rows(ROOT / 'benchmarks/heterocycle_energetics/compound_identity/COMPOUND_IDENTITY_MASTER.csv')}
    s26 = {r['No.']: r for r in rows(ROOT / 'source_data/manuscript_table_transcriptions/SupplementaryTableS26.csv')}
    key = number_key()
    out = []
    for ident, mapped in graphs.items():
        m = Chem.MolFromSmiles(mapped)
        ex = ordered(m)
        elems = [a.GetSymbol() for a in ex.GetAtoms()]
        bonds = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in ex.GetBonds()}
        br = build31.get(ident) or build30.get(ident)
        plain = Chem.Mol(m)
        for a in plain.GetAtoms(): a.SetAtomMapNum(0)
        smi = Chem.MolToSmiles(plain, canonical=True, isomericSmiles=False)
        formula = rdMolDescriptors.CalcMolFormula(plain)
        num = key[ident]
        n_labels = sorted(a.GetAtomMapNum() for a in m.GetAtoms() if a.GetSymbol() == 'N' and a.GetAtomMapNum())
        out.append({
            'archive_id': ident, 'manuscript_number': num, 'formula': formula,
            'formula_matches_build_record': formula == br.get('formula'),
            'element_sequence_matches_build_record': (br.get('elements') == elems) if br.get('elements') is not None else None,
            'bond_list_matches_build_record': ({tuple(sorted(x)) for x in br['bonds']} == bonds) if br.get('bonds') is not None else None,
            'mapped_smiles_equals_identity_master': mapped == master[ident]['mapped_smiles'],
            'canonical_smiles_equals_identity_master': smi == master[ident]['canonical_smiles'],
            'canonical_smiles_equals_table_S26': smi == s26[num]['Canonical SMILES'],
            'formula_equals_table_S26': formula == s26[num]['Formula'],
            'mapped_N_site_labels': n_labels,
        })
    return out


def overview(graphs, labels, fontweight=None):
    """Composite of all 23 structures with the original grid geometry."""
    mols = {i: Chem.MolFromSmiles(s) for i, s in graphs.items()}
    fig = plt.figure(figsize=(7.09, 12.2)); gs = fig.add_gridspec(8, 6, left=.035, right=.99, top=.97, bottom=.035, hspace=.65, wspace=.25)
    for sect, title, seq in SECTIONS:
        row = {'a': 0, 'b': 3, 'c': 5}[sect]
        fig.text(.025, [.986, .625, .381][['a', 'b', 'c'].index(sect)], sect, fontsize=10, color=INK, va='top', fontweight='bold')
        for k, ident in enumerate(seq):
            rr = row + k // 3; cc = (k % 3) * 2; span = 2
            ax = fig.add_subplot(gs[rr, cc:cc + span])
            depict(ax, mols[ident], labels[ident], fontsize=7.4, fontweight=fontweight)
    fig.text(.22, .97, 'Parent and development', fontsize=8, color=INK)
    fig.text(.22, .61, 'Prospective triazines', fontsize=8, color=INK)
    fig.text(.22, .365, 'Pyrimidines and matched reference', fontsize=8, color=INK)
    return fig


def archive_labels():
    return {i: i + (' / ' + ALIAS[i] if i in ('D1', 'D2', 'D3') else (' (parent)' if i == 'D0' else '')) for i in IDS}


def manuscript_labels():
    k = number_key()
    return {i: k[i] for i in IDS}


def save(fig, base: Path):
    base.parent.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(str(base) + '.' + ext, dpi=600, facecolor='white')
    plt.close(fig)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=Path, default=ROOT / 'build/supplementary_figure1')
    a = ap.parse_args()
    graphs = load_graphs()
    checks = identity_checks(graphs)
    save(overview(graphs, archive_labels()), a.out / 'SupplementaryFigure1_archive_id_labels')
    save(overview(graphs, manuscript_labels(), fontweight='bold'), a.out / 'SupplementaryFigure1_publication')
    approved = ROOT / 'figures/SupplementaryFigure1/SupplementaryFigure1_archive_id_labels.png'
    import rdkit
    res = {'rdkit': rdkit.__version__, 'matplotlib': matplotlib.__version__, 'n_compounds': len(checks),
           'all_identity_checks_pass': all(v is not False for c in checks for k, v in c.items() if isinstance(v, bool) or v is None),
           'archive_id_rendition_byte_identical_to_archived_asset': sha(a.out / 'SupplementaryFigure1_archive_id_labels.png') == sha(approved),
           'checks': checks}
    (a.out / 'SUPPLEMENTARY_FIGURE1_CHECK.json').write_text(json.dumps(res, indent=1) + '\n')
    print(f"identity checks pass: {res['all_identity_checks_pass']} ({len(checks)} compounds); "
          f"archive-ID rendition byte-identical: {res['archive_id_rendition_byte_identical_to_archived_asset']}")
    return 0 if res['all_identity_checks_pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
