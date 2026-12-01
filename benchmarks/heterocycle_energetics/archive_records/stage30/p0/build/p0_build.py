"""Stage 30 P0 molecular build and validation (isolated RDKit env /Users/ddas/opt/stage30_rdkit; zero QM).
Writes stage30/p0/library/: <id>/neutral_startK.xyz, <id>/cation_N1|N2|N4.xyz (start geometries), BUILD_REPORT.json.
Core atom map 1..6 = N1 N2 C3 N4 C5 C6 is written as xyz indices 0..5 in that order."""
import csv, json, re, sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors, rdMolAlign
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "stage30/p0/library"
SEED = 2026103001
CORE = "[n:1]1[n:2][c:3]({R3})[n:4][c:5]({R5})[c:6]1{R6}"
SMI = {
 "D0": "[n:1]1[n:2][cH:3][n:4][cH:5][cH:6]1",
 "D1": "[n:1]1[n:2][cH:3][n:4][c:5](C)[c:6]1C",
 "D2": "[n:1]1[n:2][cH:3][n:4][c:5]2CCC[c:6]12",
 "D3": "[n:1]1[n:2][cH:3][n:4][c:5]2CCCC[c:6]12",
 "L01": "[n:1]1[n:2][c:3](C)[n:4][cH:5][cH:6]1",
 "L02": "[n:1]1[n:2][c:3](C(C)(C)C)[n:4][cH:5][cH:6]1",
 "L03": "[n:1]1[n:2][c:3]([Si](C)(C)C)[n:4][cH:5][cH:6]1",
 "L04": "[n:1]1[n:2][c:3](-c2ccccc2)[n:4][cH:5][cH:6]1",
 "L05": "[n:1]1[n:2][c:3](F)[n:4][cH:5][cH:6]1",
 "L06": "[n:1]1[n:2][c:3](OC)[n:4][cH:5][cH:6]1",
 "L07": "[n:1]1[n:2][c:3](Cl)[n:4][cH:5][cH:6]1",
 "L08": "[n:1]1[n:2][c:3](SC)[n:4][cH:5][cH:6]1",
 "L09": "[n:1]1[n:2][c:3](N)[n:4][cH:5][cH:6]1",
 "L10": "[n:1]1[n:2][c:3](C#N)[n:4][cH:5][cH:6]1",
 "L11": "[n:1]1[n:2][c:3](C(F)(F)F)[n:4][cH:5][cH:6]1",
 "L12": "[n:1]1[n:2][cH:3][n:4][c:5]2CC[c:6]12",
 "L13": "[n:1]1[n:2][cH:3][n:4][c:5]2CCCCC[c:6]12",
 "L14": "[n:1]1[n:2][cH:3][n:4][c:5]2cccc[c:6]12",
 "L15": "[n:1]1[n:2][cH:3][n:4][c:5]2C(C)(C)CC(C)(C)[c:6]12",
 "L16": "[n:1]1[n:2][cH:3][n:4][c:5]2COC[c:6]12",
 "L17": "[n:1]1[n:2][cH:3][n:4][cH:5][c:6]1C",
 "L18": "[n:1]1[n:2][cH:3][n:4][c:5](C)[cH:6]1",
 "L19": "[n:1]1[n:2][cH:3][n:4][cH:5][c:6]1C(F)(F)F",
 "L20": "[n:1]1[n:2][cH:3][n:4][c:5](C(F)(F)F)[cH:6]1",
 "L21": "[n:1]1[n:2][c:3](C(C)(C)C)[n:4][c:5]2CCC[c:6]12",
 "L22": "[n:1]1[n:2][c:3]([Si](C)(C)C)[n:4][c:5]2CCC[c:6]12",
 "L23": "[n:1]1[n:2][c:3](C(C)(C)C)[n:4][c:5](C)[c:6]1C",
 "L24": "[n:1]1[n:2][c:3]([Si](C)(C)C)[n:4][c:5](C)[c:6]1C",
}
# imino tautomers of L09 for the predeclared tautomer check (exocyclic =NH anti to the ring N-H)
TAUT = {"L09_imino_N2H": "[n:1]1[nH:2][c:3](=N)[n:4][cH:5][cH:6]1", "L09_imino_N4H": "[n:1]1[n:2][c:3](=N)[nH:4][cH:5][cH:6]1"}


def ordered(mol):
    """Reorder atoms: mapped core 1..6 first, then other heavy atoms, then H."""
    mp = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    core = [mp[i] for i in range(1, 7)]
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in core and a.GetAtomicNum() > 1]
    hs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    return Chem.RenumberAtoms(mol, core + heavy + hs)


def xyz(mol, cid, comment):
    c = mol.GetConformer(cid)
    lines = [str(mol.GetNumAtoms()), comment]
    for a in mol.GetAtoms():
        p = c.GetAtomPosition(a.GetIdx())
        lines.append(f"{a.GetSymbol():2s} {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}")
    return "\n".join(lines) + "\n"


def embed(mol, nconf):
    m = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = SEED; ps.pruneRmsThresh = 0.1
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=60, params=ps))
    if not cids:
        raise RuntimeError("embedding failed")
    if AllChem.MMFFHasAllMoleculeParams(m):
        res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000); ff = "MMFF94"
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(m, maxIters=5000); ff = "UFF"
    en = [r[1] for r in res]
    order = sorted(range(len(cids)), key=lambda i: en[i])
    heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    picked = []
    for i in order:                                   # distinct starts: heavy-atom RMSD > 0.25 A after alignment from all already picked
        if all(rdMolAlign.GetBestRMS(Chem.RemoveHs(m), Chem.RemoveHs(m), cids[j], cids[i]) > 0.25 for j in picked):
            picked.append(i)
        if len(picked) == nconf:
            break
    return m, [cids[i] for i in picked], [en[i] - en[order[0]] for i in picked], ff


def check(id_, smi, nconf, formula=None):
    mol = Chem.MolFromSmiles(smi)
    rec = {"id": id_, "smiles_mapped": smi}
    if mol is None:
        return {**rec, "valid": False, "why": "parse/sanitize failure"}
    plain = Chem.Mol(mol)
    for a in plain.GetAtoms():
        a.SetAtomMapNum(0)
    rec["smiles_canonical"] = Chem.MolToSmiles(plain)
    rec["inchikey"] = Chem.MolToInchiKey(plain)
    rec["formula"] = rdMolDescriptors.CalcMolFormula(plain)
    rec["formula_matches_csv"] = (formula is None) or (rec["formula"] == formula)
    rec["formal_charge"] = Chem.GetFormalCharge(plain)
    rec["radical_electrons"] = sum(a.GetNumRadicalElectrons() for a in plain.GetAtoms())
    rec["stereo_elements"] = len(Chem.FindPotentialStereo(plain))
    ri = plain.GetRingInfo()
    mp = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    core = [mp[i] for i in range(1, 7)]
    rec["core_is_6_ring"] = any(set(r) == set(core) for r in ri.AtomRings())
    rec["core_aromatic"] = all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in core)
    ring_n = {k: mol.GetAtomWithIdx(mp[k]) for k in (1, 2, 4)}
    rec["ring_N_two_coordinate_no_H"] = all(a.GetSymbol() == "N" and a.GetDegree() == 2 and a.GetTotalNumHs() == 0 and a.GetFormalCharge() == 0
                                            for a in ring_n.values())
    te = rdMolStandardize.TautomerEnumerator()
    tauts = [Chem.MolToSmiles(t) for t in te.Enumerate(plain)]
    rec["n_tautomers_enumerated"] = len(tauts)
    rec["other_tautomers"] = sorted(t for t in tauts if t != rec["smiles_canonical"])
    rec["valid"] = bool(rec["formula_matches_csv"] and rec["formal_charge"] == 0 and rec["radical_electrons"] == 0 and rec["stereo_elements"] == 0
                        and rec["core_is_6_ring"] and rec["core_aromatic"] and rec["ring_N_two_coordinate_no_H"])
    d = OUT / id_
    d.mkdir(parents=True, exist_ok=True)
    m, cids, rel, ff = embed(ordered(mol), nconf)
    rec["force_field"] = ff
    rec["neutral_starts"] = []
    for k, (cid, e) in enumerate(zip(cids, rel)):
        f = d / f"neutral_start{k+1}.xyz"
        f.write_text(xyz(m, cid, f"{id_} neutral start {k+1} ({ff} rel {e:.2f} kcal/mol) {rec['smiles_canonical']}"))
        rec["neutral_starts"].append({"file": str(f.relative_to(ROOT)), "ff_rel_kcal": e})
    rec["n_starts_built"] = len(cids)
    rec["n_starts_declared"] = nconf
    rec["bonds"] = sorted([sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()]) for b in m.GetBonds()])
    rec["elements"] = [a.GetSymbol() for a in m.GetAtoms()]
    # cations (P2 starts; validated now)
    rec["cations"] = {}
    for k in (1, 2, 4):
        cs = smi.replace(f"[n:{k}]", f"[nH+:{k}]")
        cm = Chem.MolFromSmiles(cs)
        ok = cm is not None and Chem.GetFormalCharge(cm) == 1
        entry = {"smiles_mapped": cs, "valid": bool(ok)}
        if ok:
            cmo, ccid, _, cff = embed(ordered(cm), 1)
            f = d / f"cation_N{k}_start1.xyz"
            f.write_text(xyz(cmo, ccid[0], f"{id_} N{k}H+ start ({cff})"))
            entry.update({"file": str(f.relative_to(ROOT)), "proton_index": [a.GetIdx() for a in cmo.GetAtomWithIdx(k - 1 if k < 3 else 3).GetNeighbors() if a.GetAtomicNum() == 1]})
        rec["cations"][f"N{k}"] = entry
    return rec


if __name__ == "__main__":
    rows = {r["id"]: r for r in csv.DictReader(open(ROOT / "stage30/CANDIDATE_LIBRARY_L1.csv"))}
    rep = {"rdkit": __import__("rdkit").__version__, "seed": SEED, "records": {}}
    for id_, smi in SMI.items():
        r = rows[id_]
        rep["records"][id_] = check(id_, smi, int(r["n_conformer_starts"]), r["formula"])
        x = rep["records"][id_]
        print(id_, x["formula"], "valid" if x["valid"] else "INVALID", "starts", x["n_starts_built"], "/", x["n_starts_declared"], x["force_field"],
              "tautomers", x["n_tautomers_enumerated"], x["other_tautomers"][:2])
    for id_, smi in TAUT.items():
        mol = Chem.MolFromSmiles(smi)
        plain = Chem.Mol(mol); [a.SetAtomMapNum(0) for a in plain.GetAtoms()]
        d = OUT / "L09"
        m, cids, rel, ff = embed(ordered(mol), 1)
        f = d / f"{id_}_start1.xyz"
        f.write_text(xyz(m, cids[0], f"{id_} ({ff})"))
        rep["records"].setdefault("L09", {}).setdefault("tautomer_check_starts", {})[id_] = {"smiles": Chem.MolToSmiles(plain), "file": str(f.relative_to(ROOT)),
                                                                                            "formula": rdMolDescriptors.CalcMolFormula(plain)}
    (OUT / "BUILD_REPORT.json").write_text(json.dumps(rep, indent=1))
    print("all valid:", all(v["valid"] for v in rep["records"].values()))
