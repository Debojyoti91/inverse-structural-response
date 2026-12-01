#!/usr/bin/env python3
"""Recover structures from archived atom-mapped graphs; draw 2D depictions only.
Run with <HOME>/opt/stage30_rdkit/bin/python generate_chemical_structures.py
No force fields, 3-D embedding, QM, or optimization are performed.
"""
from pathlib import Path
import sys, csv, json, ast, math, hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor

OUT=Path(__file__).resolve().parent
ROOT=Path('<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run')
sys.path.insert(0,str(OUT.parent/'ISR_Publication_Figures'))
import isr_plot_style as style
INK='#344054'; BLUE='#376985'

def rows(path):
    with path.open(newline='') as f: return list(csv.DictReader(f))
def savecsv(path, data):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
def rel(p):
    try:return str(p.relative_to(ROOT))
    except ValueError:return str(p)
def read_xyz(path):
    lines=path.read_text().splitlines(); n=int(lines[0]); vals=[line.split() for line in lines[2:2+n]]
    return [a[0] for a in vals],np.array([[float(x) for x in a[1:4]] for a in vals])
def ordered(m):
    core={a.GetAtomMapNum():a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    order=[core[i] for i in range(1,7)] + [a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum() not in range(1,7) and a.GetAtomicNum()>1]
    return Chem.AddHs(Chem.RenumberAtoms(m,order))

def depict(ax, mol, label, fontsize=8):
    m=Chem.Mol(mol)
    mapnums=[a.GetAtomMapNum() for a in m.GetAtoms()]
    for a in m.GetAtoms(): a.SetAtomMapNum(0)
    rdDepictor.Compute2DCoords(m)
    Chem.Kekulize(m,clearAromaticFlags=True)
    xy=np.array([[m.GetConformer().GetAtomPosition(i).x,m.GetConformer().GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    core=[mapnums.index(i) for i in range(1,7)]
    origin=xy[core].mean(axis=0); xy-=origin
    angles=np.arange(6)*np.pi/3; target=np.column_stack((np.cos(angles),np.sin(angles)))
    u,_,vt=np.linalg.svd(xy[core].T@target); xy=xy@(u@vt)
    ax.set_aspect('equal'); ax.axis('off')
    for b in m.GetBonds():
        i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx(); p=xy[i].copy(); q=xy[j].copy(); v=q-p; v=v/np.linalg.norm(v); normal=np.array([-v[1],v[0]])
        if m.GetAtomWithIdx(i).GetSymbol()!='C':p+=v*.26
        if m.GetAtomWithIdx(j).GetSymbol()!='C':q-=v*.26
        count=int(b.GetBondTypeAsDouble()); offsets={1:[0],2:[-.065,.065],3:[-.085,0,.085]}.get(count,[0])
        for d in offsets: ax.plot([p[0]+d*normal[0],q[0]+d*normal[0]],[p[1]+d*normal[1],q[1]+d*normal[1]],lw=.85,color=INK,solid_capstyle='round',zorder=1)
    for a in m.GetAtoms():
        if a.GetSymbol()!='C':
            x,y=xy[a.GetIdx()]; ax.text(x,y,a.GetSymbol()+(r'$_{%s}$' % mapnums[a.GetIdx()] if a.GetSymbol()=='N' and mapnums[a.GetIdx()] else ''),fontsize=fontsize,color=BLUE if a.GetSymbol()=='N' else INK,ha='center',va='center',zorder=3, bbox=dict(facecolor='white',edgecolor='none',pad=.2))
    lo=xy.min(axis=0)-.45; hi=xy.max(axis=0)+.45
    ax.set_xlim(lo[0],hi[0]); ax.set_ylim(lo[1]-.38,hi[1]+.15)
    ax.text(.5,-.04,label,transform=ax.transAxes,ha='center',va='top',fontsize=fontsize,color=INK)

def savefig(fig,base):
    for ext in ('png','pdf','svg'): fig.savefig(str(base)+'.'+ext,dpi=600,facecolor='white')
    plt.close(fig)

libs={r['id']:r for group in (1,2) for r in rows(ROOT/f'stage31/library/group{group}/library.csv')}
devrows={r['id']:r for r in rows(ROOT/'stage30/CANDIDATE_LIBRARY_L1.csv')}
tree=ast.parse((ROOT/'stage30/p0/build/p0_build.py').read_text())
smis=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='SMI' for t in n.targets))
build31={}
for group in (1,2):build31.update(json.loads((ROOT/f'stage31/library/group{group}/build/BUILD_REPORT.json').read_text())['records'])
build30=json.loads((ROOT/'stage30/p0/library/BUILD_REPORT.json').read_text())
if 'records' in build30: build30=build30['records']
release=json.loads((ROOT/'stage31/run/pilot/RELEASE1_REPORT.json').read_text())['collect']['groups']
ids=['D0','D1','D2','D3','L02','L06','L12','L21','L23']+[f'T{i:02d}' for i in range(1,7)]+['Q00']+[f'Q{i:02d}' for i in range(1,8)]
alias={'D0':'1,2,4-triazine parent','D1':'M','D2':'P5','D3':'T6','Q00':'pyrimidine parent','Q07':'matched reference'}
master=[]; prov=[]; mols={}; discrepancies=[]
sdf=Chem.SDWriter(str(OUT/'structures.sdf'))
for ident in ids:
    is31=ident in libs
    entry=libs[ident] if is31 else devrows[ident]
    mapped=entry['smiles_mapped'] if is31 else smis[ident]
    src=ROOT/(f"stage31/library/group{1 if ident.startswith('T') else 2}/library.csv" if is31 else 'stage30/p0/build/p0_build.py')
    bpath=ROOT/(f"stage31/library/group{1 if ident.startswith('T') else 2}/build/BUILD_REPORT.json" if is31 else 'stage30/p0/library/BUILD_REPORT.json')
    br=build31[ident] if is31 else build30[ident]
    m=Chem.MolFromSmiles(mapped)
    if m is None: raise ValueError(ident)
    ordered_m=ordered(m); explicit=Chem.Mol(ordered_m)
    elems=[a.GetSymbol() for a in explicit.GetAtoms()]
    bonds={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in explicit.GetBonds()}
    archived_elems=br.get('elements'); archived_bonds=br.get('bonds')
    elem_ok=(archived_elems==elems) if archived_elems is not None else None
    bond_ok=({tuple(sorted(x)) for x in archived_bonds}==bonds) if archived_bonds is not None else None
    plain=Chem.Mol(m)
    for a in plain.GetAtoms(): a.SetAtomMapNum(0)
    smi=Chem.MolToSmiles(plain,canonical=True,isomericSmiles=False); iso=Chem.MolToSmiles(plain,canonical=True,isomericSmiles=True)
    formula=rdMolDescriptors.CalcMolFormula(plain); archived_formula=br.get('formula','')
    if formula!=archived_formula or elem_ok is False or bond_ok is False: discrepancies.append(f'{ident}: archive graph/formula mismatch')
    geom=None; conformer=''; result_path=None
    if is31:
        group='G1' if ident.startswith('T') else 'G2'
        c=release[group].get('candidates',{}).get(ident,{})
        uid=c.get('kept_neutral')
        if uid:
            geom=ROOT/f'stage31/run/pilot/units/{uid}/opt.xyz'; result_path=geom.parent/'result.json'
            if result_path.exists():
                res=json.loads(result_path.read_text()); conformer=uid+'; '+str(res.get('conformer',''))
        if geom is None or not geom.exists():
            geom=ROOT/f'stage31/library/group{1 if group=="G1" else 2}/build/{ident}/neutral_start1.xyz'; conformer='archived preparation start 1; retained QM reference not located'
    else:
        key={'D1':'M','D2':'P5','D3':'T6'}.get(ident)
        candidate=(ROOT/f'stage28/phaseA/run/sp/{key}/opt.xyz') if key else None
        if ident=='L21': candidate=ROOT/'stage30/p4/run/units/T1_L21_s2/opt.xyz'; conformer='T1_L21_s2; syn-N2 retained (P4 amendment)'
        if ident=='L23': candidate=ROOT/'stage30/p4/run/units/T1_L23_s2/opt.xyz'; conformer='T1_L23_s2; archived optimized conformer; selection not independently established'
        if candidate and candidate.exists():geom=candidate; conformer=conformer or f'stage28 {key} archived optimized geometry'
        else: geom=ROOT/f'stage30/p0/library/{ident}/neutral_start1.xyz'; conformer='preparation start 1; selected optimized reference not established'
    geom_ok=None; xyz_note='not available'
    if geom.exists():
        xyz_e,xyz=read_xyz(geom); geom_ok=xyz_e==elems
        xyz_note='ordered atom symbols match' if geom_ok else 'ordered atom symbols differ; atom mapping to this geometry unresolved'
        if geom_ok:
            rad=Chem.GetPeriodicTable(); bad=[]
            for i,j in bonds:
                r=np.linalg.norm(xyz[i]-xyz[j]); total=rad.GetRcovalent(explicit.GetAtomWithIdx(i).GetAtomicNum())+rad.GetRcovalent(explicit.GetAtomWithIdx(j).GetAtomicNum())
                if not (.55*total < r < 1.45*total):bad.append((i+1,j+1,round(float(r),2)))
            xyz_note += '; archived-graph bond distances plausible' if not bad else '; bond-distance anomalies '+str(bad)
            if bad: discrepancies.append(ident+': '+xyz_note)
    qmp=''; flag=''
    if result_path and result_path.exists():
        qmp=rel(result_path); flag=str(json.loads(result_path.read_text()).get('graph_preserved','not reported'))
    family='1,2,4-triazine' if ident[0] in 'DTL' else 'pyrimidine'
    sites='N1, N2, N4; primary N2 versus N1' if family.startswith('1,') else 'N1, N3; primary N3 versus N1'
    mapping='N1,N2,C3,N4,C5,C6' if family.startswith('1,') else 'N1,C2,N3,C4,C5,C6'
    source_name=entry['name']; mods={'T01':'C3 tert-butyl; C5–C6 cyclobutane fusion','T02':'C3 isopropyl; C5–C6 cyclopentane fusion','T03':'C3 tert-butyl; C5–C6 oxygen-containing five-membered fusion','T04':'C3 cyclopropyl; C5–C6 cyclopentane fusion','T05':'C3 methyl; C5–C6 cycloheptane fusion','T06':'C3 methoxy; C5–C6 cyclopentane fusion','Q00':'Unsubstituted pyrimidine parent','Q01':'C4 methyl','Q02':'C4 tert-butyl','Q03':'C4–C5 cyclopentane fusion','Q04':'C4–C5 cyclohexane fusion','Q05':'C4 trifluoromethyl','Q06':'C4 methoxy','Q07':'C4 and C5 methyl; matched reference'}; mod=mods.get(ident,entry.get('modification',''))
    status='ARCHIVE GRAPH VERIFIED' if formula==archived_formula and elem_ok is not False and bond_ok is not False else 'UNRESOLVED ARCHIVE MISMATCH'
    if geom_ok and flag=='True':status='ARCHIVE GRAPH + RETAINED QM GEOMETRY VERIFIED'
    if geom_ok is False:status+='; QM ATOM ORDER UNRESOLVED'
    master.append(dict(identifier=ident,aliases=alias.get(ident,''),chemical_name=source_name,systematic_name_as_archived='' if ident=='L21' else source_name,systematic_name_status='Archive-supplied; independent systematic nomenclature not certified',family=family,molecular_formula=formula,canonical_smiles=smi,isomeric_smiles=iso,mapped_smiles=mapped,structural_modification=mod,formal_charge=Chem.GetFormalCharge(plain),spin_multiplicity='1 (closed-shell neutral)',reference_conformer=conformer,protonation_sites=sites,core_atom_numbering=mapping,verification_status=status,source_graph=rel(src),build_record=rel(bpath),geometry_path=rel(geom) if geom.exists() else 'not found',geometry_check=xyz_note,qm_result=qmp,archived_graph_preserved=flag))
    prov.append(dict(identifier=ident,archive_graph=rel(src),archive_build_record=rel(bpath),archived_formula=archived_formula,rdkit_formula=formula,archived_atom_sequence_match=elem_ok,archived_bond_list_match=bond_ok,geometry=rel(geom) if geom.exists() else '',geometry_check=xyz_note,qm_result=qmp,archived_qm_graph_preserved=flag,scope='Bond order from mapped graph, not inferred from coordinates; XYZ test checks atom sequence and expected bond distances only.'))
    mols[ident]=m
    sdfmol=Chem.Mol(plain); rdDepictor.Compute2DCoords(sdfmol); sdfmol.SetProp('_Name',ident); sdfmol.SetProp('archive_name',source_name); sdfmol.SetProp('graph_source',rel(src)); sdf.write(sdfmol)
    fig,ax=plt.subplots(figsize=(2.35,2.0)); depict(ax,m,ident,fontsize=9); fig.subplots_adjust(left=.04,right=.96,top=.95,bottom=.13); savefig(fig,OUT/'individual_structures'/ident)
sdf.close()
savecsv(OUT/'COMPOUND_IDENTITY_MASTER.csv',master); savecsv(OUT/'COMPOUND_IDENTITY_PROVENANCE.csv',prov)
savecsv(OUT/'SUPPLEMENTARY_COMPOUND_TABLE.csv',[dict(identifier=r['identifier'],aliases=r['aliases'],chemical_name=r['chemical_name'],molecular_formula=r['molecular_formula'],canonical_smiles=r['canonical_smiles'],isomeric_smiles=r['isomeric_smiles'],structural_modification=r['structural_modification'],verification_status=r['verification_status']) for r in master])
sections=[('a','Parent and development',['D0','D1','D2','D3','L02','L06','L12','L21','L23']),('b','Prospective triazines',[f'T{i:02d}' for i in range(1,7)]),('c','Pyrimidines and matched reference',['Q00']+[f'Q{i:02d}' for i in range(1,8)])]
fig=plt.figure(figsize=(7.09,12.2)); gs=fig.add_gridspec(8,6,left=.035,right=.99,top=.97,bottom=.035,hspace=.65,wspace=.25)
for sect,title,seq in sections:
    row={'a':0,'b':3,'c':5}[sect]
    fig.text(.025,[.986,.625,.381][['a','b','c'].index(sect)],sect,fontsize=10,color=INK,va='top',fontweight='bold')
    for k,ident in enumerate(seq):
        if sect=='a': rr=row+k//3; cc=(k%3)*2; span=2
        else: rr=row+k//3; cc=(k%3)*2; span=2
        ax=fig.add_subplot(gs[rr,cc:cc+span]); lab=ident+(' / '+alias[ident] if ident in ('D1','D2','D3') else (' (parent)' if ident=='D0' else ''))
        depict(ax,mols[ident],lab,fontsize=7.4)
fig.text(.22,.97,'Parent and development',fontsize=8,color=INK)
fig.text(.22,.61,'Prospective triazines',fontsize=8,color=INK)
fig.text(.22,.365,'Pyrimidines and matched reference',fontsize=8,color=INK)
savefig(fig,OUT/'publication_figures'/'compound_structure_overview')
print('Rendered',len(master),'structures; discrepancies:',discrepancies)
for r in master: print(r['identifier'],r['molecular_formula'],r['verification_status'],r['geometry_check'])
