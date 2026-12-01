"""Tier 0 (zero QM): chemical-graph validation, atom mapping, protonation states, conformer starts. Runs in the isolated RDKit env:
  /Users/ddas/opt/stage30_rdkit/bin/python -B stage31/isr31/chem.py <library.csv> <out_dir> <family>
Recipe follows stage30/p0/build/p0_build.py (ETKDGv3 seed 2026103001, MMFF94, distinct starts by heavy-atom RMSD > 0.25 A), extended by
the Stage-30 conformer lesson: every ring-substituent rotor also gets a +60 deg rotated start (the L21 syn-N2/syn-N4 case), and starts are
deduplicated by rotor label. Molecules whose InChIKey is in the Stage 26-30 development registry are rejected (leakage guard).
Core atoms are mapped 1..6 in the SMILES and written as xyz indices 0..5."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors, rdMolTransforms
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]
SEED = 2026103001
sys.path.append(str(Path(sys.prefix) / "share/RDKit/Contrib/SA_Score"))
try:
    import sascorer
except Exception:                                                       # noqa: BLE001
    sascorer = None
FAMILY_SITES = {"124triazine": {"labels": ["N1", "N2", "C3", "N4", "C5", "C6"], "sites": [1, 2, 4]},
                "pyrimidine": {"labels": ["N1", "C2", "N3", "C4", "C5", "C6"], "sites": [1, 3]}}


def ordered(mol):
    mp = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    core = [mp[i] for i in range(1, 7)]
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in core and a.GetAtomicNum() > 1]
    hs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    return Chem.RenumberAtoms(mol, core + heavy + hs)


def xyz_text(mol, cid, comment):
    c = mol.GetConformer(cid)
    rows = [str(mol.GetNumAtoms()), comment]
    for a in mol.GetAtoms():
        p = c.GetAtomPosition(a.GetIdx())
        rows.append(f"{a.GetSymbol():2s} {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}")
    return "\n".join(rows) + "\n"


def rotors(m):
    """(ring atom r, root, ring neighbour a, root substituent b) for every single bond core-atom -> non-ring heavy root with >= 2 more neighbours."""
    out = []
    ri = m.GetRingInfo()
    for r in range(6):
        for nb in m.GetAtomWithIdx(r).GetNeighbors():
            root = nb.GetIdx()
            if root < 6 or nb.GetAtomicNum() == 1:
                continue
            b = m.GetBondBetweenAtoms(r, root)
            if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE or nb.GetDegree() < 2:
                continue
            ring_nb = sorted(n.GetIdx() for n in m.GetAtomWithIdx(r).GetNeighbors() if n.GetIdx() < 6)
            subs = [n.GetIdx() for n in nb.GetNeighbors() if n.GetIdx() != r]
            heavy = [s for s in subs if m.GetAtomWithIdx(s).GetAtomicNum() > 1] or subs
            out.append((r, root, ring_nb, heavy))
    return out


def rotor_label(m, cid, rot):
    conf = m.GetConformer(cid)
    labs = []
    for r, root, ring_nb, heavy in rot:
        d = [(abs(rdMolTransforms.GetDihedralDeg(conf, ring_nb[0], r, root, h)), h) for h in heavy]
        best = min(d, key=lambda t: min(t[0], 180 - t[0]))
        labs.append(f"{root}@{r}:syn-{ring_nb[0] if best[0] < 90 else ring_nb[1]}")
    return "|".join(labs) or "rigid"


def embed(mol, nconf_max=4):
    m = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = SEED; ps.pruneRmsThresh = 0.1
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=60, params=ps))
    if not cids:
        raise RuntimeError("embedding failed")
    ff = "MMFF94" if AllChem.MMFFHasAllMoleculeParams(m) else "UFF"
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000) if ff == "MMFF94" else AllChem.UFFOptimizeMoleculeConfs(m, maxIters=5000)
    en = [r[1] for r in res]
    order = sorted(range(len(cids)), key=lambda i: en[i])
    rot = rotors(m)
    picked, labels = [], set()
    noH = Chem.RemoveHs(m)
    for i in order:                                       # distinct by rotor label, else by heavy RMSD > 0.25 A (ring puckers)
        lab = rotor_label(m, cids[i], rot)
        if lab in labels and not all(rdMolAlign.GetBestRMS(noH, noH, cids[j], cids[i]) > 0.25 for j in picked):
            continue
        picked.append(i); labels.add(lab)
        if len(picked) == nconf_max:
            break
    # +60 deg rotor variants of the lowest start for every rotor whose alternative label is missing (Stage-30 L21 lesson)
    extra = []
    base = cids[picked[0]]
    for r, root, ring_nb, heavy in rot:
        for step in (60.0, 120.0, 180.0):                 # +60 reaches the other tBu/CF3 rotamer, +180 the other OMe/SMe rotamer
            conf = Chem.Conformer(m.GetConformer(base))
            nid = m.AddConformer(conf, assignId=True)
            c = m.GetConformer(nid)
            a, h = ring_nb[0], heavy[0]
            rdMolTransforms.SetDihedralDeg(c, a, r, root, h, rdMolTransforms.GetDihedralDeg(c, a, r, root, h) + step)
            lab = rotor_label(m, nid, rot)
            if lab not in labels:
                extra.append(nid); labels.add(lab)
    # rotor labels have priority over extra ring puckers: drop the highest-energy ETKDG starts whose label is duplicated
    while len(picked) + len(extra) > nconf_max:
        labs = [rotor_label(m, cids[i], rot) for i in picked]
        dup = [k for k in range(len(picked)) if labs.count(labs[k]) > 1]
        if dup:
            picked.pop(max(dup, key=lambda k: en[picked[k]]))
        else:
            extra.pop()
    starts = [(cids[i], en[i] - en[order[0]], rotor_label(m, cids[i], rot), "ETKDG/" + ff) for i in picked]
    starts += [(nid, None, rotor_label(m, nid, rot), "rotor variant of start 1 (no FF re-optimisation)") for nid in extra]
    return m, starts, ff


def build(row, out, fam, devreg):
    smi = row["smiles_mapped"]
    rec = {"id": row["id"], "group": row.get("group"), "family": fam, "smiles_mapped": smi}
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return {**rec, "valid": False, "why": "parse/sanitise failure"}
    plain = Chem.Mol(mol)
    for a in plain.GetAtoms():
        a.SetAtomMapNum(0)
    rec.update({"smiles_canonical": Chem.MolToSmiles(plain), "inchikey": Chem.MolToInchiKey(plain), "formula": rdMolDescriptors.CalcMolFormula(plain),
                "formal_charge": Chem.GetFormalCharge(plain), "radical_electrons": sum(a.GetNumRadicalElectrons() for a in plain.GetAtoms()),
                "stereo_elements": len(Chem.FindPotentialStereo(plain)), "heavy_atoms": plain.GetNumHeavyAtoms(),
                "sa_score": sascorer.calculateScore(plain) if sascorer else None})
    mp = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    spec = FAMILY_SITES[fam]
    core = [mp.get(i) for i in range(1, 7)]
    ri = plain.GetRingInfo()
    rec["core_mapped"] = None not in core
    rec["core_is_aromatic_6_ring"] = rec["core_mapped"] and any(set(r) == set(core) for r in ri.AtomRings()) and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in core)
    rec["core_labels_match"] = rec["core_mapped"] and [mol.GetAtomWithIdx(core[i]).GetSymbol() for i in range(6)] == [l[0] for l in spec["labels"]]
    rec["sites_two_coordinate_no_H"] = rec["core_mapped"] and all(mol.GetAtomWithIdx(mp[k]).GetDegree() == 2 and mol.GetAtomWithIdx(mp[k]).GetTotalNumHs() == 0
                                                                  for k in spec["sites"])
    rec["small_fused_ring"] = any(len(r) <= 4 for r in ri.AtomRings())
    rec["development_overlap"] = devreg.get(rec["inchikey"])
    te = rdMolStandardize.TautomerEnumerator()
    rec["other_tautomers"] = sorted({Chem.MolToSmiles(t) for t in te.Enumerate(plain)} - {rec["smiles_canonical"]})
    rec["valid"] = bool(rec["formal_charge"] == 0 and rec["radical_electrons"] == 0 and rec["stereo_elements"] == 0 and rec["core_is_aromatic_6_ring"]
                        and rec["core_labels_match"] and rec["sites_two_coordinate_no_H"] and rec["development_overlap"] is None)
    if not rec["valid"]:
        rec["why"] = "development overlap" if rec["development_overlap"] else "validity rule"
    d = out / row["id"]
    d.mkdir(parents=True, exist_ok=True)
    m, starts, ff = embed(ordered(mol), int(row.get("max_starts") or 4))
    rec["neutral_starts"] = []
    for k, (cid, e, lab, how) in enumerate(starts, 1):
        f = d / f"neutral_start{k}.xyz"
        f.write_text(xyz_text(m, cid, f"{row['id']} neutral start {k} [{lab}] ({how}) {rec['smiles_canonical']}"))
        rec["neutral_starts"].append({"file": str(f.relative_to(ROOT)), "ff_rel_kcal": e, "rotor_label": lab, "how": how})
    rec["bonds"] = sorted(sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()]) for b in m.GetBonds())
    rec["elements"] = [a.GetSymbol() for a in m.GetAtoms()]
    rec["cations"] = {}
    for k in spec["sites"]:
        cs = smi.replace(f"[n:{k}]", f"[nH+:{k}]")
        cm = Chem.MolFromSmiles(cs)
        rec["cations"][spec["labels"][k - 1]] = {"smiles_mapped": cs, "valid": bool(cm is not None and Chem.GetFormalCharge(cm) == 1)}
    rec["valid"] = rec["valid"] and all(c["valid"] for c in rec["cations"].values())
    return rec


def main(csv_path, out_dir, fam):
    out = Path(out_dir).resolve()
    csv_path = Path(csv_path).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rep = json.loads((ROOT / "stage30/p0/library/BUILD_REPORT.json").read_text())["records"]
    devreg = {r["inchikey"]: r["id"] for r in rep.values() if r.get("inchikey")}
    rows = list(csv.DictReader(open(csv_path)))
    recs = {r["id"]: build(r, out, r.get("family") or fam, devreg) for r in rows}
    from rdkit import __version__
    (out / "BUILD_REPORT.json").write_text(json.dumps({"rdkit": __version__, "seed": SEED, "library": str(Path(csv_path).relative_to(ROOT)),
                                                       "records": recs}, indent=1))
    print(json.dumps({k: {"valid": v["valid"], "starts": len(v.get("neutral_starts", [])), "dev": v.get("development_overlap")} for k, v in recs.items()}))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
