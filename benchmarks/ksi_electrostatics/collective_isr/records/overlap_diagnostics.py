"""Read-only occupied-overlap diagnostics from saved SCF orbitals. No SCF, response or stability calculations.

Original gate metric (qm.py:107, tv.py electronic_consistency): s = singular values of
  M = C_ref,occ^T  S_x  C_occ,   S_x[mu,nu] = <chi_mu(R_ref) | chi_nu(R_disp)>   (cross-geometry AO overlap)
aggregated as min(s). Diagnostics here do NOT alter that gate or its 0.8 threshold.
  null model   : reference occupied coefficients rigidly carried by the atom-centred basis to R_disp,
                 Loewdin-orthonormalized there (no electronic change); same metric.
  transported  : singular values of C_t^T S_disp C_occ, both at R_disp (removes AO translation).
"""
import os,sys,json
os.environ.setdefault('OMP_NUM_THREADS','2')
from pathlib import Path
import numpy as np
T=Path(__file__).resolve().parent;sys.path.insert(0,str(T.parent))
from pyscf import gto,lib
from pyscf.scf import chkfile
lib.num_threads(2)
import common
from common import readj,writej,ah,V
from numerics import BOHR
import tv
from tv import PLAN,label,Context,responses,displaced
common.R=T
HARTREE_EV=27.211386245988
def inv_sqrt(A):
 w,U=np.linalg.eigh(A);return (U/np.sqrt(w))@U.T
def character(mol,C,coef,energies):
 """Atom with largest Mulliken share and orbital-energy expectation of a principal occupied vector."""
 c=C@coef;S=mol.intor('int1e_ovlp');pop=c*(S@c);atoms=np.zeros(mol.natm)
 for mu,(a,*_) in enumerate(mol.ao_labels(fmt=False)):atoms[a]+=pop[mu]
 a=int(np.argmax(atoms));return {'atom':a,'symbol':mol.atom_symbol(a),'atom_population_share':float(atoms[a]/atoms.sum()),'energy_expectation_Eh':float(coef**2@energies)}
def analyse(kind,rm,rs,coords,C,occ,e,sy,disp_A):
 mol=gto.M(atom=list(zip(sy,coords)),unit='Bohr',basis='6-31g(d,p)',charge=0,spin=0,verbose=0)
 Cr=rs['mo_coeff'][:,rs['mo_occ']>0];er=rs['mo_energy'][rs['mo_occ']>0];Co=C[:,occ>0];eo=e[occ>0]
 Sx=gto.intor_cross('int1e_ovlp',rm,mol);Sd=mol.intor('int1e_ovlp')
 U,s,Vt=np.linalg.svd(Cr.T@Sx@Co);Ct=Cr@inv_sqrt(Cr.T@Sd@Cr)
 sn=np.linalg.svd(Cr.T@Sx@Ct,compute_uv=False);Ut,st,Vtt=np.linalg.svd(Ct.T@Sd@Co)
 worst=character(rm,Cr,U[:,-1],er);worst['reference_atom_displacement_A']=float(disp_A[worst['atom']])
 tw=character(mol,Co,Vtt[-1],eo)
 count=lambda x,c:int((x<c).sum())
 return {'kind':kind,'n_occupied':int(len(s)),'metric_min':float(s.min()),'metric_count_below_0p99':count(s,.99),'metric_count_below_0p9':count(s,.9),'metric_count_below_0p8':count(s,.8),'metric_10_smallest':np.sort(s)[:10].tolist(),
  'determinant_overlap_log10':float(2*np.log10(s).sum()),'worst_vector':worst,
  'null_model_min':float(sn.min()),'null_model_count_below_0p8':count(sn,.8),'metric_minus_null_min':float(s.min()-sn.min()),'max_abs_sorted_spectrum_difference_vs_null':float(abs(np.sort(s)-np.sort(sn)).max()),
  'transported_min':float(st.min()),'transported_count_below_0p99':count(st,.99),'transported_10_smallest':np.sort(st)[:10].tolist(),'transported_determinant_overlap_log10':float(2*np.log10(st).sum()),'transported_worst_vector':tw}
def main():
 ctx=Context(with_qm=False);resp=responses(ctx);ref={k:(chkfile.load_mol(str(V/'logs'/f'hessian_reference_{k}.chk')),chkfile.load(str(V/'logs'/f'hessian_reference_{k}.chk'),'scf')) for k in ['complex','probe']}
 rows,flat=[],[]
 cases=[('reference',0,np.zeros(147),None)]+[(v,t,t*resp[v]['q'],label(v,t)) for v,t in PLAN]
 for v,t,dq,lb in cases:
  z=displaced(ctx,dq);disp=np.linalg.norm(z-ctx.x,axis=1)*BOHR;heavy=[i for i,s in enumerate(ctx.sy) if s!='H']
  if lb:rec=readj(T/'checkpoints'/(lb+'.json'));folders={'complex':Path(rec['complex_folder']),'probe':Path(rec['probe_folder'])};assert rec['coordinate_hash']==ah(z)
  else:folders={k:ORIGF/k/(ah(z if k=='complex' else z[47:])+'_warm') for k in ['complex','probe']}
  out={'label':lb or 'reference','variant':v,'target_MVcm':t,'max_displacement_A':float(disp.max()),'max_heavy_atom_displacement_A':float(disp[heavy].max()),'max_heavy_atom':int(heavy[int(np.argmax(disp[heavy]))])}
  for kind in ['complex','probe']:
   with np.load(folders[kind]/'scf.npz') as f:C,e,occ=f['C'],f['e'],f['occ']
   a=analyse(kind,*ref[kind],z if kind=='complex' else z[47:],C,occ,e,ctx.sy if kind=='complex' else ctx.sy[47:],disp if kind=='complex' else disp[47:])
   if kind=='probe':a['worst_vector']['atom']+=47;a['transported_worst_vector']['atom']+=47
   if lb:
    stored=rec['electronic_consistency'][kind]['minimum_occupied_overlap_singular'];a['stored_gate_value']=stored;a['reproduces_stored_gate_value']=bool(abs(stored-a['metric_min'])<1e-9)
    a['original_gate_pass']=rec['electronic_consistency'][kind]['occupied_overlap_ok']
   out[kind]=a;flat.append({'label':out['label'],'kind':kind,'max_displacement_A':out['max_displacement_A'],'max_heavy_atom_displacement_A':out['max_heavy_atom_displacement_A'],**{k:a[k] for k in a if not isinstance(a[k],(dict,list))},'worst_atom':f"{a['worst_vector']['symbol']}{a['worst_vector']['atom']}",'worst_atom_displacement_A':a['worst_vector']['reference_atom_displacement_A'],'worst_energy_expectation_Eh':a['worst_vector']['energy_expectation_Eh'],'worst_atom_population_share':a['worst_vector']['atom_population_share'],'transported_worst_atom':f"{a['transported_worst_vector']['symbol']}{a['transported_worst_vector']['atom']}",'transported_worst_energy_expectation_Eh':a['transported_worst_vector']['energy_expectation_Eh']})
  rows.append(out);print(json.dumps({'label':out['label'],**{k:{x:out[k][x] for x in ['metric_min','null_model_min','transported_min','transported_count_below_0p99']} for k in ['complex','probe']},'worst':out['complex']['worst_vector']}),flush=True)
 writej(T/'results/overlap_diagnostics.json',{'status':'DIAGNOSTIC (read-only; original overlap gate and threshold unchanged)','metric_definition':__doc__,'rows':rows});common.csvout('tv_overlap_diagnostics.csv',flat)
ORIGF=tv.ORIG/'points'
if __name__=='__main__':main()
