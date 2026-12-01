"""Exploratory ISR target verification: independent forward DFT tests of provisional ISR predictions.

Predictions use the unmodified analytical mobile Hessian and analytical field gradient. Structures are
never optimized, rescaled or refitted. This stage never writes the original reduced workflow state; the
failed eig0-2 Hessian-vector validation stays FAIL. Projected/secant Hessian models are UNVERIFIED.
Primary stage (record_version primary_v2): converged SCF, original field definition and inexpensive
electronic-state consistency checks. Full orbital stability is a separate deferred stage, run only for
targets whose inexpensive checks fail; otherwise it is reported DEFERRED/UNVERIFIED, never PASS.
"""
import os,sys,json,time,fcntl,traceback
from pathlib import Path
import numpy as np
T=Path(__file__).resolve().parent
sys.path.insert(0,str(T.parent))
import common
from common import readj,writej,saven,ah,sha,jd,ScientificFailure,IncompatibleData
ORIG=common.R;V=common.V
import pipeline as base
from numerics import *
from pyscf.data import radii
from pyscf.data.elements import charge
# Reused target_record, xyz and csvout write checkpoints/structures/tables beneath this stage.
# qm.R is unchanged: geometry-keyed SCF caches remain shared in ksi_isr_final_001/points.
common.R=T;base.R=T
ESSENTIAL=['isr','eig0','eig1','eig2']
PLAN=[('unrestricted',t) for t in (-5,5,-10,10)]+[('probe_frozen',t) for t in (-5,5)]+[('bond_preserving',t) for t in (-5,5)]
PRESERVED=[('C=O',47,53),('Tyr16_OH',6,12),('Tyr32_OH',19,25),('Tyr57_OH',32,38),('Asp103_OH',42,46)]
VARIANTS={'unrestricted':'Unrestricted ISR: minimum analytical-harmonic energy at fixed linear field change, original frozen boundary',
 'probe_frozen':'ISR with every mobile probe atom additionally frozen',
 'bond_preserving':'ISR with C=O and the four O-H bond lengths constrained to zero first-order change'}
RECORD_VERSION='primary_v2'
STABILITY_DEFERRED='DEFERRED_UNVERIFIED'
CERTIFICATION='NOT CERTIFIED: provisional ISR prediction from the analytical Hessian (eig0-2 HVP validation FAIL); geometry not optimized; forward test only'
def label(variant,target):return f'tv_{variant}_{target:+d}'

class Context:
 """Attributes required by the reused Pipeline.target_record, loaded as the reduced pipeline does."""
 target_record=base.Pipeline.target_record
 def __init__(self,with_qm=True):
  self.x=np.load(V/'results/reference.npy');self.model=readj(V.parent.parent/'inputs/model.json');self.sy=self.model['symbols'];self.mob=readj(V/'inputs/boundaries.json')['mobile_atoms_zero_based']
  H=np.load(V/'hessian_recovery_001/mobile_hessian.npy');self.H=(H+H.T)/2;self.g=np.load(ORIG/'results/field_gradient.npy');self.G0=np.load(V/'results/reference_gradient.npy')
  ref=readj(V/'results/hessian_reference_field.json');self.energy0=ref['energy_Eh'];self.field0=ref['bond_average_MVcm'];self.policy=readj(ORIG/'NUMERICAL_PROTOCOL.json');self.stage='target_verification'
  (T/'logs').mkdir(parents=True,exist_ok=True);self.qm=None
  if with_qm:
   from qm import QM
   self.qm=QM(self.x,self.sy,self.log)
 def log(self,obj):
  row={'time':time.strftime('%Y-%m-%d %H:%M:%S %Z'),'epoch':time.time(),'stage':self.stage,**obj};line=json.dumps(row,default=jd);print(line,flush=True)
  with open(T/'logs/events.jsonl','a') as f:f.write(line+'\n')

def constrained_response(H,g,C=None):
 """Minimum of dq.H.dq/2 subject to g.dq=1 and C dq=0 (null-space solve, no clipping)."""
 if C is None or not len(C):return compliance(H,g)
 _,s,vt=np.linalg.svd(np.asarray(C));rank=int((s>s[0]*1e-10).sum());N=vt[rank:].T
 chi,u=compliance(N.T@H@N,N.T@g);return chi,N@u
def constraints(ctx,variant):
 if variant=='unrestricted':return None
 if variant=='probe_frozen':
  ids=[3*j+c for j,a in enumerate(ctx.mob) if ctx.model['mapping'][a]['fragment']=='probe' for c in range(3)];return np.eye(147)[ids]
 return np.array([distance_grad(ctx.x,i,j,ctx.mob) for _,i,j in PRESERVED])
def responses(ctx,H=None):
 H=ctx.H if H is None else H;out={}
 for variant in VARIANTS:
  C=constraints(ctx,variant);chi,q=constrained_response(H,ctx.g,C);out[variant]={'chi':chi,'q':q,'C':C}
 return out

def bonds(ctx):
 rc=np.array([radii.COVALENT[charge(s)] for s in ctx.sy]);x=ctx.x
 return [(i,j) for i in range(len(x)) for j in range(i+1,len(x)) if norm(x[i]-x[j])<1.2*(rc[i]+rc[j])]
def structure(ctx,dq,bond_list):
 x=ctx.x;z=x.copy();z[ctx.mob]+=dq.reshape(-1,3);disp=np.zeros_like(x);disp[ctx.mob]=dq.reshape(-1,3);per=np.linalg.norm(disp,axis=1)*BOHR;top=np.argsort(per)[::-1][:5]
 rows=[]
 for i,j in bond_list:
  r0=norm(x[i]-x[j]);r1=norm(z[i]-z[j]);lin=float((x[i]-x[j])@(disp[i]-disp[j])/r0)
  rows.append({'atom_i':i,'atom_j':j,'bond':f'{ctx.sy[i]}{i}-{ctx.sy[j]}{j}','fragment_i':ctx.model['mapping'][i]['fragment'],'fragment_j':ctx.model['mapping'][j]['fragment'],'reference_A':r0*BOHR,'predicted_structure_A':r1*BOHR,'delta_A':(r1-r0)*BOHR,'first_order_delta_A':lin*BOHR})
 g0=geometry(x)['hbonds'];g1=geometry(z)['hbonds'];hb=[]
 for a,b in zip(g0,g1):hb.append({'name':a['name'],**{k+'_reference':a[k] for k in ['OO_A','OH_A','HA_A','angle_deg']},**{k+'_structure':b[k] for k in ['OO_A','OH_A','HA_A','angle_deg']},**{'delta_'+k:b[k]-a[k] for k in ['OO_A','OH_A','HA_A','angle_deg']},'proton_transfer':b['proton_transfer']})
 named={n:next(r['delta_A'] for r in rows if {r['atom_i'],r['atom_j']}=={i,j}) for n,i,j in PRESERVED}
 summary={'max_abs_covalent_delta_A':max(abs(r['delta_A']) for r in rows),'max_abs_covalent_bond':max(rows,key=lambda r:abs(r['delta_A']))['bond'],'rms_covalent_delta_A':float(np.sqrt(np.mean([r['delta_A']**2 for r in rows]))),**{'delta_'+n+'_A':v for n,v in named.items()},'max_abs_hbond_delta_HA_A':max(abs(h['delta_HA_A']) for h in hb),'max_abs_hbond_delta_OO_A':max(abs(h['delta_OO_A']) for h in hb),'top_displaced_atoms':[{'atom':int(a),'symbol':ctx.sy[a],'fragment':ctx.model['mapping'][a]['fragment'],'displacement_A':float(per[a])} for a in top]}
 return summary,rows,hb

def load_hvp(ctx):
 dirs=directions(ctx.x,ctx.mob,ctx.H,ctx.g);out={}
 for name in ESSENTIAL:
  key=f'hvp_analytic_{name}_{ah(dirs[name])[:12]}_{ah(ctx.H)[:10]}';p=ORIG/'checkpoints'/(key+'.npz')
  if not p.exists():raise IncompatibleData('Missing HVP checkpoint '+key)
  with np.load(p) as z:rec={k:z[k] for k in z.files}
  if str(rec['H_sha256'])!=ah(ctx.H) or not np.array_equal(rec['direction'],dirs[name]):raise IncompatibleData('HVP checkpoint provenance mismatch '+name)
  out[name]={**rec,'record':readj(ORIG/'checkpoints'/(key+'.json')),'checkpoint':key}
 return out
def projected_analysis(ctx):
 """Numerical Hessian projected on span(ISR, eig0-2) from the 16 existing displaced gradients only."""
 hv=load_hvp(ctx);D=np.column_stack([hv[n]['direction'] for n in ESSENTIAL]);Y=np.column_stack([hv[n]['column'] for n in ESSENTIAL]);Y5=np.column_stack([hv[n]['fd'] for n in ESSENTIAL])
 Q,Rq=np.linalg.qr(D);Ri=np.linalg.inv(Rq);H=ctx.H;g=ctx.g;f=np.array([hv[n]['record']['field_directional_fd'] for n in ESSENTIAL])
 chi0,q0=compliance(H,g);Ma=Q.T@H@Q
 def project(Yc):
  M=Q.T@Yc@Ri;A=M-M.T;return M,{'relative_antisymmetry_frobenius':float(norm(A)/norm(M)),'max_abs_antisymmetry':float(abs(A).max()),'antisymmetry_spectral_over_min_eig':float(np.linalg.norm(A/2,2)/np.linalg.eigvalsh((M+M.T)/2).min()),'eigenvalues_symmetrized':np.linalg.eigvalsh((M+M.T)/2).tolist(),'positive_definite':bool(np.linalg.eigvalsh((M+M.T)/2).min()>1e-7)}
 Mn,sym=project(Y);Mn5,sym5=project(Y5);Ms=(Mn+Mn.T)/2
 gs={'analytical_g':Q.T@g,'numerical_field_fd':np.linalg.solve(Rq.T,f)}
 models={}
 for hl,M in [('analytical',Ma),('numerical_projected',Ms),('numerical_projected_h0p005',(Mn5+Mn5.T)/2)]:
  for gl,gv in gs.items():
   chi,u=compliance(M,gv);qs=Q@u;c=float(qs@q0/norm(qs)/norm(q0))
   models[hl+'|'+gl]={'hessian':hl,'field_gradient':gl,'chi_MVcm2_per_Eh':chi,'chi_change_vs_full_analytical':chi/chi0-1,'energy_coefficient_Eh_per_MVcm2':1/(2*chi),**{f'harmonic_energy_{t:+d}_kcal':t*t/(2*chi)*KCAL for t in (-10,-5,5,10)},'unit_response_norm_bohr_per_MVcm':float(norm(qs)),'relative_displacement_change_vs_analytical_ISR':float(norm(qs-q0)/norm(q0)),'angle_vs_analytical_ISR_deg':float(np.degrees(np.arccos(np.clip(c,-1,1)))),'coefficients_on_ISR_eig0_eig1_eig2':(np.linalg.pinv(D)@qs).tolist()}
 d=hv['isr']['direction'];rec=hv['isr']['record']
 directional={'curvature_analytic':float(d@H@d),'curvature_numerical':rec['curvature_fd'],'curvature_relative_error':rec['curvature_relative_error'],'field_derivative_analytic':float(g@d),'field_derivative_numerical':rec['field_directional_fd'],'chi_directional_analytic':float((g@d)**2/(d@H@d)),'chi_directional_numerical':float(rec['field_directional_fd']**2/rec['curvature_fd']),'chi_full_analytical':chi0}
 directional['directional_discrepancy']=directional['chi_directional_numerical']/directional['chi_full_analytical']-1
 w,L=np.linalg.eigh(H);soft=[]
 for i,n in enumerate(ESSENTIAL[1:]):
  y=hv[n]['column'];lam_n=float(L[:,i]@y);r=y-H@L[:,i];share=(L[:,i]@g)**2/w[i]/chi0
  chi_sub=chi0+(L[:,i]@g)**2*(1/lam_n-1/w[i])
  soft.append({'mode':n,'eigenvalue_analytic':float(w[i]),'rayleigh_numerical':lam_n,'curvature_relative_change':lam_n/w[i]-1,'hvp_relative_error':hv[n]['record']['hvp_relative_error'],'hvp_error_fraction_inside_subspace':float(norm(Q@(Q.T@r))/norm(r)),'hvp_error_fraction_outside_subspace':float(norm(r-Q@(Q.T@r))/norm(r)),'analytic_compliance_share':float(share),'ISR_unit_response_overlap_squared':float((L[:,i]@q0)**2/(q0@q0)),'chi_if_only_this_eigenvalue_replaced':float(chi_sub),'chi_change_if_only_this_eigenvalue_replaced':float(chi_sub/chi0-1),'validation':hv[n]['record']['passes']})
 Hc,info=secant_model(H,D,Y);wc=np.linalg.eigvalsh(Hc);secant={'status':'UNVERIFIED: symmetric secant fit to the same 16 gradients; not tested on independent directions','min_eigenvalue':float(wc.min()),'positive_definite':bool(wc.min()>1e-7),**info}
 if secant['positive_definite']:
  for variant,r in responses(ctx,Hc).items():
   ra=responses(ctx)[variant];secant['chi_'+variant]=r['chi'];secant['chi_change_'+variant]=r['chi']/ra['chi']-1;secant['relative_displacement_change_'+variant]=float(norm(r['q']-ra['q'])/norm(ra['q']))
 Hb=H+Q@(Ms-Ma)@Q.T;saven(T/'results/secant_hessian_UNVERIFIED.npy',Hc);saven(T/'results/subspace_block_hessian_UNVERIFIED.npy',Hb)
 out={'status':'UNVERIFIED','scope':'Numerical Hessian projected into span(ISR, eig0, eig1, eig2) using the existing 16 displaced gradients (Richardson columns; h=0.005 variant reported). No new QM. Original eig0-2 failures unchanged.','checkpoints':[hv[n]['checkpoint'] for n in ESSENTIAL],'subspace_basis':'QR of [isr,eig0,eig1,eig2]','projected_analytical':Ma.tolist(),'projected_numerical':Mn.tolist(),'symmetry_richardson':sym,'symmetry_h0p005':sym5,'analytical_projected_eigenvalues':np.linalg.eigvalsh(Ma).tolist(),'subspace_models':list(models.values()),'directional_ISR':directional,'soft_modes':soft,'secant':secant,'created_epoch':time.time()}
 writej(T/'results/projected_analysis.json',out);common.csvout('tv_projected_subspace_models.csv',list(models.values()));common.csvout('tv_soft_mode_sensitivity.csv',soft);return out

def electronic_consistency(ctx,z,o):
 """Inexpensive checks on the accepted SCF orbitals; orbital Hessian stability is not tested here."""
 from pyscf import gto
 out={'orbital_stability':STABILITY_DEFERRED,'thresholds':{'gap_min_eV':ctx.policy['target_gap_min_eV'],'occupied_overlap_min':ctx.policy['target_occupied_overlap_min'],'electron_count_abs':1e-6,'density_orbital_consistency':1e-8}}
 for kind,xx,sy in [('complex',z,ctx.sy),('probe',z[47:],ctx.sy[47:])]:
  folder=Path(o[kind+'_folder']);rec=o[kind+'_scf'];rm,rs=ctx.qm.ref[kind]
  with np.load(folder/'scf.npz') as f:C,e,occ,dm=f['C'],f['e'],f['occ'],f['dm']
  mol=gto.M(atom=list(zip(sy,xx)),unit='Bohr',basis='6-31g(d,p)',charge=0,spin=0,verbose=0);S=mol.intor('int1e_ovlp');nref=float(rs['mo_occ'].sum())
  sv=np.linalg.svd(rs['mo_coeff'][:,rs['mo_occ']>0].T@gto.intor_cross('int1e_ovlp',rm,mol)@C[:,occ>0],compute_uv=False)
  gap=float(e[occ==0].min()-e[occ>0].max())*27.211386245988;ho=float(e[occ>0].max());lu=float(e[occ==0].min());rho=float(rs['mo_energy'][rs['mo_occ']>0].max());rlu=float(rs['mo_energy'][rs['mo_occ']==0].min())
  c={'scf_converged_within_tolerance':bool(rec['converged'] and rec['orbital_gradient_norm'] is not None and rec['orbital_gradient_norm']<=rec['settings']['orbital_gradient_tol']),'orbital_gradient_norm':rec['orbital_gradient_norm'],
   'closed_shell_integer_occupations':bool(set(np.unique(occ).tolist())<={0.0,2.0}),'electron_count':float(occ.sum()),'electron_count_matches_reference':bool(abs(occ.sum()-nref)<1e-8 and (kind!='complex' or mol.nelectron==234)),
   'density_trace_electrons':float(np.einsum('ij,ji->',dm,S)),'density_trace_ok':bool(abs(np.einsum('ij,ji->',dm,S)-nref)<1e-6),'density_matches_orbitals':bool(abs(dm-(C*occ)@C.T).max()<1e-8),
   'aufbau_ordering':bool(ho<lu),'gap_eV':gap,'gap_ok':bool(gap>=ctx.policy['target_gap_min_eV']),'minimum_occupied_overlap_singular':float(sv.min()),'occupied_overlap_ok':bool(sv.min()>=ctx.policy['target_occupied_overlap_min']),
   'HOMO_shift_eV':(ho-rho)*27.211386245988,'LUMO_shift_eV':(lu-rlu)*27.211386245988}
  c['passes']=all(v for k,v in c.items() if k.endswith(('_ok','_matches_reference','_within_tolerance','_occupations','_orbitals','_ordering')));out[kind]=c
 out['passes']=bool(out['complex']['passes'] and out['probe']['passes']);out['full_stability_recommended']=not out['passes'];return out
def tv_record(ctx,method,target,dq,label):
 """Same quantities and formulas as Pipeline.target_record, with stability=False and inexpensive electronic checks."""
 p=T/'checkpoints'/f'{label}.json'
 if p.exists():return readj(p)
 z=displaced(ctx,dq);common.xyz(label+'.xyz',ctx.sy,z,f'{method}, nominal target {target} MV/cm; independently evaluated structure');o=ctx.qm.evaluate(z,fresh=True,stability=False,local_fields=True);geo=geometry(z);ach=o['bond_average_MVcm']-ctx.field0;harm=float(dq@ctx.H@dq/2);linear=float(ctx.G0[ctx.mob].ravel()@dq);actual=o['energy_Eh']-ctx.energy0;predicted=harm+linear;energy_error=abs(actual-predicted);en_tol=max(.2*abs(predicted),3*ctx.policy['target_energy_noise_Eh']);u0=(ctx.x[53]-ctx.x[47])/norm(ctx.x[53]-ctx.x[47]);u1=(z[53]-z[47])/norm(z[53]-z[47]);ec=electronic_consistency(ctx,z,o)
 row={'record_version':RECORD_VERSION,'method':method,'target_MVcm':target,'field_MVcm':o['bond_average_MVcm'],'actual_delta_field_MVcm':ach,'predicted_delta_field_MVcm':float(ctx.g@dq),'field_prediction_error_MVcm':ach-float(ctx.g@dq),'absolute_nominal_error_MVcm':abs(ach-target),'relative_nominal_error':abs(ach-target)/max(abs(target),1e-12),'field_tolerance_MVcm':max(1,.1*abs(target)),'harmonic_energy_Eh':harm,'reference_linear_energy_Eh':linear,'predicted_total_energy_Eh':predicted,'actual_energy_Eh':actual,'actual_energy_kcal_mol':actual*KCAL,'stationarity_corrected_energy_Eh':actual-linear,'energy_prediction_error_Eh':actual-predicted,'energy_relative_error':energy_error/max(abs(predicted),1e-12),'energy_noise_aware_tolerance_Eh':en_tol,'harmonic_energy_pass':bool(energy_error<=en_tol),'max_displacement_A':float(np.linalg.norm(dq.reshape(-1,3),axis=1).max()*BOHR),'rms_displacement_A':float(np.sqrt(np.mean(np.sum(dq.reshape(-1,3)**2,axis=1)))*BOHR),'CO_length_A':geo['CO_A'],'CO_rotation_deg':float(np.degrees(np.arccos(np.clip(u0@u1,-1,1)))),'network_intact':geo['network_intact'],
  'electronic_consistency':ec,'electronic_consistency_pass':ec['passes'],'orbital_stability':STABILITY_DEFERRED,'electronic_state_pass':'UNVERIFIED (original gate requires orbital stability; deferred)','complex_scf':o['complex_scf'],'probe_scf':o['probe_scf'],'structure_file':label+'.xyz','geometry':geo,'coordinate_hash':ah(z),'complex_folder':o['complex_folder'],'probe_folder':o['probe_folder']}
 for f in ctx.model['offsets']:
  mask=[j for j,a in enumerate(ctx.mob) if ctx.model['mapping'][a]['fragment']==f];row[f+'_displacement_share']=float(norm(dq.reshape(-1,3)[mask])**2/max(norm(dq)**2,1e-300))
 field_network=bool(abs(ach-target)<=row['field_tolerance_MVcm'] and geo['network_intact'])
 row['original_target_gate']=('UNVERIFIED (field and network pass; orbital stability deferred)' if ec['passes'] else 'FAIL (inexpensive electronic consistency)') if field_network else 'FAIL'
 writej(p,row);ctx.log({'event':'target_evaluated','label':label,**{k:row[k] for k in ['actual_delta_field_MVcm','actual_energy_Eh','original_target_gate','harmonic_energy_pass','network_intact','electronic_consistency_pass','orbital_stability']}});return row
def deferred_stability(ctx,lb,z):
 """Separate stage: original full stability analysis on the accepted SCF, only for flagged targets."""
 p=T/'checkpoints'/(lb+'.stability.json')
 if p.exists():return readj(p)
 o=ctx.qm.evaluate(z,fresh=True,stability=True,local_fields=True);el=o['stability'];r={'label':lb,'coordinate_hash':ah(z),'orbital_stability':'PASS' if el['passes'] else 'FAIL','stability':el,'epoch':time.time()};writej(p,r);ctx.log({'event':'deferred_stability_evaluated','label':lb,'orbital_stability':r['orbital_stability']});return r
def displaced(ctx,dq):
 z=ctx.x.copy();z[ctx.mob]+=dq.reshape(-1,3);return z
def model_energies(ctx,dq):
 out={'analytical_harmonic_Eh':float(dq@ctx.H@dq/2+ctx.G0[ctx.mob].ravel()@dq)}
 for name,f in [('secant_UNVERIFIED_Eh','secant_hessian_UNVERIFIED.npy'),('subspace_block_UNVERIFIED_Eh','subspace_block_hessian_UNVERIFIED.npy')]:
  if (T/'results'/f).exists():Hm=np.load(T/'results'/f);out[name]=float(dq@Hm@dq/2+ctx.G0[ctx.mob].ravel()@dq)
 return out
def augment(ctx,row,variant,target,chi,dq,bond_list):
 if row.get('record_version')!=RECORD_VERSION:raise IncompatibleData('Unexpected target record version '+str(row.get('record_version')))
 s,brows,hb=structure(ctx,dq,bond_list);tol=row['field_tolerance_MVcm'];ec=row['electronic_consistency'];sp=T/'checkpoints'/(label(variant,target)+'.stability.json');stab=readj(sp)['orbital_stability'] if sp.exists() else STABILITY_DEFERRED
 field_ok=row['absolute_nominal_error_MVcm']<=tol;gates={'field_attainment':bool(field_ok),'harmonic_energy':bool(row['harmonic_energy_pass']),'hbond_network_intact':bool(row['network_intact']),'electronic_consistency_inexpensive':bool(ec['passes'])}
 if stab=='FAIL':gates['orbital_stability']=False
 verdict='CONSISTENT' if all(gates.values()) else 'INCONSISTENT: '+','.join(k for k,v in gates.items() if not v)
 if all(gates.values()) and stab!='PASS':verdict+=' (orbital stability '+stab+')'
 a={'variant':variant,'label':label(variant,target),'description':VARIANTS[variant],'chi_variant_MVcm2_per_Eh':chi,'predicted_delta_field_MVcm':row['predicted_delta_field_MVcm'],'field_absolute_error_MVcm':row['actual_delta_field_MVcm']-row['predicted_delta_field_MVcm'],'field_relative_error':(row['actual_delta_field_MVcm']-row['predicted_delta_field_MVcm'])/target,
  'predicted_energy_kcal_mol':row['predicted_total_energy_Eh']*KCAL,'actual_energy_kcal_mol':row['actual_energy_kcal_mol'],'energy_absolute_error_kcal_mol':row['energy_prediction_error_Eh']*KCAL,'energy_relative_error_signed':row['energy_prediction_error_Eh']/row['predicted_total_energy_Eh'],
  'actual_energy_per_achieved_field2_kcal':row['actual_energy_kcal_mol']/row['actual_delta_field_MVcm']**2 if row['actual_delta_field_MVcm'] else None,
  'gap_eV':ec['complex']['gap_eV'],'probe_gap_eV':ec['probe']['gap_eV'],'minimum_occupied_overlap':ec['complex']['minimum_occupied_overlap_singular'],'probe_minimum_occupied_overlap':ec['probe']['minimum_occupied_overlap_singular'],'nelectron':ec['complex']['electron_count'],'orbital_stability':stab,'full_stability_recommended':ec['full_stability_recommended'],
  'forward_test_gates':gates,'forward_prediction':verdict,'certification':CERTIFICATION,'model_energies':{k:v*KCAL for k,v in model_energies(ctx,dq).items()},**s}
 for r in brows:r.update(label=a['label'])
 for h in hb:h.update(label=a['label'])
 return {**row,**a},brows,hb

def report(ctx,state):
 rows,brows,hrows,fails=[],[],[],[];bl=bonds(ctx);resp=responses(ctx)
 for variant,target in PLAN:
  lb=label(variant,target);p=T/'checkpoints'/(lb+'.json')
  if p.exists():
   r,b,h=augment(ctx,readj(p),variant,target,resp[variant]['chi'],target*resp[variant]['q'],bl);rows.append(r);brows+=b;hrows+=h
  elif (T/'checkpoints'/(lb+'.failed.json')).exists():fails.append(readj(T/'checkpoints'/(lb+'.failed.json')))
 keys=['label','variant','target_MVcm','predicted_delta_field_MVcm','actual_delta_field_MVcm','field_absolute_error_MVcm','field_relative_error','field_tolerance_MVcm','predicted_energy_kcal_mol','actual_energy_kcal_mol','energy_absolute_error_kcal_mol','energy_relative_error','energy_relative_error_signed','stationarity_corrected_energy_Eh','actual_energy_per_achieved_field2_kcal','max_displacement_A','rms_displacement_A','CO_length_A','CO_rotation_deg','delta_C=O_A','delta_Tyr16_OH_A','delta_Tyr32_OH_A','delta_Tyr57_OH_A','delta_Asp103_OH_A','max_abs_covalent_delta_A','max_abs_covalent_bond','rms_covalent_delta_A','max_abs_hbond_delta_HA_A','max_abs_hbond_delta_OO_A','network_intact','electronic_consistency_pass','gap_eV','probe_gap_eV','minimum_occupied_overlap','probe_minimum_occupied_overlap','orbital_stability','electronic_state_pass','original_target_gate','forward_prediction','structure_file']
 common.csvout('tv_targets_summary.csv',[{k:r.get(k) for k in keys} for r in rows]);common.csvout('tv_covalent_bond_changes.csv',brows);common.csvout('tv_hbond_changes.csv',hrows)
 common.csvout('tv_model_energy_predictions.csv',[{'label':r['label'],'actual_kcal_mol':r['actual_energy_kcal_mol'],**{k.replace('_Eh','_kcal_mol'):v for k,v in r['model_energies'].items()}} for r in rows])
 proj=readj(T/'results/projected_analysis.json') if (T/'results/projected_analysis.json').exists() else None
 orig=readj(ORIG/'results/reduced_fdcurv.json');hvp=[readj(p) for p in sorted((ORIG/'checkpoints').glob('hvp_analytic_*.json'))]
 summary={'status':state.get('status'),'scope':'EXPLORATORY forward tests of provisional ISR predictions; not certified minimum-energy solutions','original_validation':{'reduced_fdcurv_status':orig['status'],'failed_directions':orig['failed'],'records':[{k:h[k] for k in ['direction','curvature_relative_error','hvp_relative_error','step_convergence_pass','passes']} for h in hvp],'note':'Unchanged; thresholds not relaxed; full Hessian not certified'},'completed':len(rows),'planned':len(PLAN),'failed_evaluations':fails,'targets':rows,'projected_analysis':proj}
 writej(T/'results/target_verification.json',summary);(T/'TARGET_VERIFICATION_REPORT.md').write_text(markdown(summary,rows,proj,fails))
def markdown(s,rows,proj,fails):
 f=lambda v,n='.3f':'—' if v is None else format(v,n)
 L=['# KSI–ISR exploratory target verification','',f"Stage status: **{s['status']}** — {s['completed']}/{s['planned']} evaluations complete. Generated {time.strftime('%Y-%m-%d %H:%M %Z')}.",'',
  '**Scope.** Independent DFT (DF-B3LYP/6-31G(d,p), grid 4, same reference, field definition, frozen boundary and SCF convergence thresholds) single points at ISR-predicted structures from the unmodified analytical Hessian and analytical field gradient. Structures are not optimized, rescaled or fitted. A CONSISTENT row is a successful forward prediction (original field, energy and network gates plus inexpensive electronic-state consistency); it is **not** a certified minimum-energy solution.','',
  '**Electronic state.** Full orbital stability analysis was separated from this primary stage and is **DEFERRED/UNVERIFIED** unless a row states otherwise; it is run only for targets whose inexpensive checks (SCF convergence, closed-shell integer occupations, electron count/density trace, aufbau ordering, gap ≥ 0.5 eV, occupied-subspace overlap ≥ 0.8 for complex and probe) fail. The original electronic-state gate therefore remains UNVERIFIED, not PASS.','',
  '**Original validation (unchanged).** reduced_fdcurv: **'+s['original_validation']['reduced_fdcurv_status']+'**; failed directions: '+', '.join(s['original_validation']['failed_directions'])+'.']
 for h in s['original_validation']['records']:L.append(f"- {h['direction']}: curvature error {100*h['curvature_relative_error']:.4f}%, HVP error {100*h['hvp_relative_error']:.4f}%, step convergence {'PASS' if h['step_convergence_pass'] else 'FAIL'}, overall **{'PASS' if h['passes'] else 'FAIL'}**")
 L+=['','## Targets (energies kcal/mol relative to reference; ΔF in MV/cm)','','| structure | ΔF pred | ΔF actual | ΔF err | E pred | E actual | E err (rel) | max/rms disp Å | Δr(C=O) Å | max |Δr| cov Å | max |Δ(H···A)| Å | network | electronic | forward test |','|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
 for r in rows:L.append(f"| {r['label']} | {f(r['predicted_delta_field_MVcm'],'.2f')} | {f(r['actual_delta_field_MVcm'])} | {f(r['field_absolute_error_MVcm'])} ({100*r['field_relative_error']:+.1f}%) | {f(r['predicted_energy_kcal_mol'],'.4f')} | {f(r['actual_energy_kcal_mol'],'.4f')} | {f(r['energy_absolute_error_kcal_mol'],'+.4f')} ({100*r['energy_relative_error_signed']:+.1f}%) | {f(r['max_displacement_A'],'.4f')}/{f(r['rms_displacement_A'],'.4f')} | {f(r['delta_C=O_A'],'+.5f')} | {f(r['max_abs_covalent_delta_A'],'.5f')} | {f(r['max_abs_hbond_delta_HA_A'],'.4f')} | {'intact' if r['network_intact'] else 'BROKEN'} | consistency {'PASS' if r['electronic_consistency_pass'] else 'FAIL'} (gap {r['gap_eV']:.2f} eV, overlap {r['minimum_occupied_overlap']:.3f}); stability {r['orbital_stability']} | {r['forward_prediction']} |")
 for x in fails:L.append(f"| {x['label']} | evaluation failed: {x['error']} |")
 L+=['','Certification of every structure above: '+CERTIFICATION+'.']
 if proj:
  sm={m['hessian']+'|'+m['field_gradient']:m for m in proj['subspace_models']};d=proj['directional_ISR'];a=sm['analytical|analytical_g'];n=sm['numerical_projected|analytical_g'];nn=sm['numerical_projected|numerical_field_fd']
  L+=['','## Projected numerical Hessian, span(ISR, eig0–2) — UNVERIFIED','',f"Symmetry (Richardson): relative antisymmetry {proj['symmetry_richardson']['relative_antisymmetry_frobenius']:.3e}, max |A| {proj['symmetry_richardson']['max_abs_antisymmetry']:.3e}; positive definite: **{proj['symmetry_richardson']['positive_definite']}** (eigenvalues {', '.join(format(v,'.5f') for v in proj['symmetry_richardson']['eigenvalues_symmetrized'])}).",
   f"χ analytical {a['chi_MVcm2_per_Eh']:.2f}; subspace numerical Hessian with analytical g {n['chi_MVcm2_per_Eh']:.2f} ({100*n['chi_change_vs_full_analytical']:+.3f}%), with numerical directional field derivatives {nn['chi_MVcm2_per_Eh']:.2f} ({100*nn['chi_change_vs_full_analytical']:+.3f}%). Displacement change {100*n['relative_displacement_change_vs_analytical_ISR']:.3f}% (angle {n['angle_vs_analytical_ISR_deg']:.3f}°). ±5/±10 MV/cm harmonic cost: analytical {a['harmonic_energy_+5_kcal']:.4f}/{a['harmonic_energy_+10_kcal']:.4f}, projected numerical {n['harmonic_energy_+5_kcal']:.4f}/{n['harmonic_energy_+10_kcal']:.4f} kcal/mol.",
   f"ISR-direction-only numerical compliance {d['chi_directional_numerical']:.5f} vs analytical {d['chi_full_analytical']:.5f} ({100*d['directional_discrepancy']:+.3f}%).",'','| soft mode | λ analytic | Rayleigh numerical | Δλ/λ | HVP err | err in subspace | χ share | Δχ if replaced |','|---|---|---|---|---|---|---|---|']
  for m in proj['soft_modes']:L.append(f"| {m['mode']} | {m['eigenvalue_analytic']:.6f} | {m['rayleigh_numerical']:.6f} | {100*m['curvature_relative_change']:+.2f}% | {100*m['hvp_relative_error']:.2f}% | {100*m['hvp_error_fraction_inside_subspace']:.1f}% | {100*m['analytic_compliance_share']:.3f}% | {100*m['chi_change_if_only_this_eigenvalue_replaced']:+.4f}% |")
  sc=proj['secant'];L+=['',f"Symmetric secant correction ({sc['status']}): min eigenvalue {sc['min_eigenvalue']:.3e}, PD {sc['positive_definite']}"+(''.join(f"; χ change {v}: {100*sc['chi_change_'+v]:+.3f}%" for v in VARIANTS if 'chi_change_'+v in sc))+'.']
 L+=['','## Limitations','','- eig0, eig1, eig2 Hessian-vector validation FAILED under the original thresholds; the analytical Hessian is not certified and no threshold was relaxed.','- Full orbital stability (internal/external Davidson) was not performed in the primary stage: DEFERRED/UNVERIFIED; the original electronic-state gate is UNVERIFIED.','- Predicted structures are linear-response (ISR) displacements, not optimized geometries; energies are single points relative to the reference and include the reference-gradient linear term.','- Projected/secant Hessian models are fit to the same 16 gradients and are UNVERIFIED; they were not used to generate any structure.','- Full numerical Hessian, full numerical field gradient, extended controls, ±20 MV/cm, alternative functionals and figures were not run.','','Tables: `tables/tv_*.csv`; JSON: `results/target_verification.json`, `results/projected_analysis.json`; structures: `structures/tv_*.xyz`; checkpoints: `checkpoints/`.']
 return '\n'.join(L)+'\n'

def main():
 for d in ['checkpoints','structures','tables','results','logs','tmp']:(T/d).mkdir(exist_ok=True)
 own=open(T/'tv.lock','a+');fcntl.flock(own,fcntl.LOCK_EX|fcntl.LOCK_NB)
 shared=open(ORIG/'pipeline.lock','a+');fcntl.flock(shared,fcntl.LOCK_EX|fcntl.LOCK_NB)  # no concurrent original pipeline on shared SCF caches
 sp=T/'state.json';state=readj(sp) if sp.exists() else {'stages':{},'sessions':[]}
 state.setdefault('original_hashes_at_start',{n:sha(ORIG/n) for n in ['state.json','results/reduced_fdcurv.json','tables/reduced_hessian_vector_checks.csv']})
 state['status']='RUNNING';state['sessions'].append({'pid':os.getpid(),'start_epoch':time.time(),'time':time.strftime('%Y-%m-%d %H:%M:%S %Z')});state.pop('failure',None);writej(sp,state)
 ctx=Context();ctx.log({'event':'tv_session_started','pid':os.getpid()})
 try:
  resp=responses(ctx);saven(T/'results/unit_responses.npy',np.array([resp[v]['q'] for v in VARIANTS]))
  writej(T/'results/predictions.json',{v:{'chi_MVcm2_per_Eh':r['chi'],'unit_response_sha256':ah(r['q']),'description':VARIANTS[v],'targets':{str(t):{'label':label(v,t),'coordinate_hash':ah(displaced(ctx,t*r['q']))} for vv,t in PLAN if vv==v}} for v,r in resp.items()})
  for i,(variant,target) in enumerate(PLAN):
   if variant!='unrestricted' and 'projected_analysis' not in state['stages']:
    try:projected_analysis(ctx);state['stages']['projected_analysis']={'status':'COMPLETE_UNVERIFIED','finished_epoch':time.time()};writej(sp,state)
    except Exception as ex:state['stages']['projected_analysis']={'status':'ERROR','error':repr(ex)};writej(sp,state);ctx.log({'event':'projected_analysis_error','error':repr(ex)})
   if (T/'STOP').exists():state['status']='STOPPED';writej(sp,state);ctx.log({'event':'stop_requested'});return 3
   lb=label(variant,target);dq=target*resp[variant]['q'];z=displaced(ctx,dq);p=T/'checkpoints'/(lb+'.json')
   if p.exists() and readj(p)['coordinate_hash']!=ah(z):raise IncompatibleData('Incompatible checkpoint '+lb)
   if (T/'checkpoints'/(lb+'.failed.json')).exists():continue
   state['current']=lb;writej(sp,state);t0=time.time();ctx.log({'event':'target_started','label':lb,'reused':p.exists()})
   if p.exists() and readj(p).get('record_version')!=RECORD_VERSION:raise IncompatibleData('Checkpoint record version mismatch '+lb)
   try:row=tv_record(ctx,'ISR_'+variant,target,dq,lb)
   except ScientificFailure as ex:writej(T/'checkpoints'/(lb+'.failed.json'),{'label':lb,'error':str(ex),'epoch':time.time()});ctx.log({'event':'target_failed','label':lb,'error':str(ex)});continue
   state['stages'][lb]={'status':'EVALUATED','seconds':time.time()-t0,'finished_epoch':time.time()};writej(sp,state);report(ctx,state)
  if 'projected_analysis' not in state['stages']:projected_analysis(ctx);state['stages']['projected_analysis']={'status':'COMPLETE_UNVERIFIED','finished_epoch':time.time()}
  state['status']='PRIMARY_COMPLETE';state.pop('current',None);writej(sp,state);report(ctx,state)
  flagged=[(v,t) for v,t in PLAN if (T/'checkpoints'/(label(v,t)+'.json')).exists() and readj(T/'checkpoints'/(label(v,t)+'.json'))['electronic_consistency']['full_stability_recommended']]
  state['stages']['deferred_stability']={'status':'NOT_REQUIRED' if not flagged else 'RUNNING','flagged':[label(v,t) for v,t in flagged]};writej(sp,state)
  for v,t in flagged:
   if (T/'STOP').exists():state['status']='STOPPED';writej(sp,state);return 3
   state['current']=label(v,t)+' (deferred stability)';writej(sp,state);deferred_stability(ctx,label(v,t),displaced(ctx,t*resp[v]['q']));report(ctx,state)
  if flagged:state['stages']['deferred_stability']['status']='COMPLETE'
  state['original_hashes_at_end']={n:sha(ORIG/n) for n in state['original_hashes_at_start']};state['original_records_unchanged']=state['original_hashes_at_end']==state['original_hashes_at_start']
  state['status']='COMPLETE';state.pop('current',None);state['finished_epoch']=time.time();writej(sp,state);report(ctx,state);ctx.log({'event':'tv_complete'});return 0
 except IncompatibleData as ex:
  state['status']='FAIL';state['failure']=str(ex);state['traceback']=traceback.format_exc();writej(sp,state);ctx.log({'event':'incompatible','error':str(ex)});return 20
 except Exception as ex:
  state['status']='INTERRUPTED';state['failure']=repr(ex);state['traceback']=traceback.format_exc();writej(sp,state);ctx.log({'event':'runtime_failure','error':repr(ex)})
  try:report(ctx,state)
  except Exception:pass
  return 1
if __name__=='__main__':sys.exit(main())
