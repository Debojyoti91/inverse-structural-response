"""Copy immutable inputs; performs no quantum chemistry. Run once in original workspace."""
from pathlib import Path
import shutil, hashlib,csv
OUT=Path(__file__).resolve().parents[1]
TV=OUT.parent
SI=Path('/Users/ddas/Desktop/SI_GEOMETRIES')
REL=SI/'ISR_KSI_Release'
WB=REL/'validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark'
records=[]
def copy(src,dest):
    dest=OUT/dest; dest.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(src,dest)
    records.append([str(src),str(dest.relative_to(OUT)),hashlib.sha256(src.read_bytes()).hexdigest()])
for p in WB.rglob('*'):
    if p.is_file() and (p.suffix in ('.json','.csv','.md','.sha256','.xyz') or (p.parent.name=='scripts' and p.suffix=='.py')):
        copy(p,Path('source_data/archive/wu_boxer')/p.relative_to(WB))
for p in (REL/'manuscript').glob('*.md'): copy(p,Path('source_data/archive/release_manuscript')/p.name)
copy(REL/'README.md','source_data/archive/release_README.md')
copy(REL/'original_ksi_audit/EVIDENCE_INDEX_SHA256.csv','source_data/archive/EVIDENCE_INDEX_SHA256.csv')
for name in ['tv_final_summary.csv','tv_targets_summary.csv']: copy(TV/'tables'/name,Path('source_data/archive/ksi')/name)
copy(TV/'TARGET_VERIFICATION_FINAL.md','source_data/archive/ksi/TARGET_VERIFICATION_FINAL.md')
for p in (TV/'figures_pymol/verified').glob('*'): 
    if p.is_file(): copy(p,Path('assets/structures')/p.name)
for name in ['protein_full_white.png','protein_closeup_white.png','protein_meta.json','isr_minus5_white.png','isr_plus5_white.png','isr_meta.json']:
    copy(TV/'figures_pymol/output_v2/renders'/name,Path('assets')/name)
for name in ['protein.pse','isr.pse']: copy(TV/'figures_pymol/output_v2/sessions'/name,Path('assets/sessions')/name)
for name in ['render_protein.py','render_isr.py','style2.py']: copy(TV/'figures_pymol/v2'/name,Path('assets/original_render_scripts')/name)
copy(TV.parents[4]/'sources/5KP4.pdb','assets/structures/5KP4.pdb')
copy(TV/'figures_pymol/provenance_verification.json','assets/provenance_verification.json')
copy(SI/'Figure6_KSI_Benchmark_Draft.png','assets/LOCKED_GRAPHICAL_REFERENCE.png')
with open(OUT/'source_data/INPUT_MANIFEST_SHA256.csv','w') as f:
    w=csv.writer(f); w.writerow(['original_path','packaged_path','sha256']); w.writerows(records)
print('Copied',len(records),'inputs')
