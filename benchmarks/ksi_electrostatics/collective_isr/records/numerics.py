"""Pure numerical KSI–ISR algebra. Cartesian coordinates bohr; energies Eh; F MV/cm."""
import numpy as np
BOHR=.529177210903
AU_FIELD=5142.20674763
KCAL=627.509474
FREQ=5140.487143715828
GATES={'vir_rel':1e-6,'occ_abs':1e-10,'idempotency_rel':1e-8,'electron_count_abs':1e-8}
HBONDS=[('Tyr16_probe',6,12,53),('Tyr32_Tyr57',19,25,32),('Tyr57_Tyr16',32,38,6),('Asp103_probe',42,46,53)]
def norm(v):return np.linalg.norm(v)
def geometry(x):
 rows=[]
 for name,d,h,a in HBONDS:
  v=x[d]-x[h];w=x[a]-x[h];oh=norm(v)*BOHR;ha=norm(w)*BOHR
  rows.append(dict(name=name,donor=d,hydrogen=h,acceptor=a,OO_A=float(norm(x[d]-x[a])*BOHR),OH_A=float(oh),HA_A=float(ha),angle_deg=float(np.degrees(np.arccos(np.clip(v@w/norm(v)/norm(w),-1,1)))),proton_transfer=bool(ha<oh or oh>=1.2)))
 return {'hbonds':rows,'CO_A':float(norm(x[53]-x[47])*BOHR),'CO_axis':((x[53]-x[47])/norm(x[53]-x[47])).tolist(),'network_intact':bool(all(r['OO_A']<3.5 and r['angle_deg']>120 and r['OH_A']<1.2 and not r['proton_transfer'] for r in rows))}
def distance_grad(x,i,j,mob):
 a=np.zeros_like(x);a[i]=(x[i]-x[j])/norm(x[i]-x[j]);a[j]=-a[i];return a[mob].ravel()
def directions(x,mob,H,g=None):
 def unit(a):
  fixed=np.setdiff1d(np.arange(len(x)),mob)
  if np.max(abs(a[fixed]),initial=0)>1e-12:raise ValueError('structural direction moves frozen atoms')
  q=a[mob].ravel();return q/norm(q)
 def stretch(i,j):
  a=np.zeros_like(x);a[i]=(x[i]-x[j])/norm(x[i]-x[j]);a[j]=-a[i];return unit(a)
 def rotate(atoms,a,b):
  axis=(x[b]-x[a])/norm(x[b]-x[a]);v=np.zeros_like(x)
  for i in atoms:v[i]=np.cross(axis,x[i]-x[a])
  return unit(v)
 d={}
 for name,i,j in [('stretch_Tyr32_Tyr57',19,32),('stretch_Tyr16_probe',6,53),('stretch_Asp103_probe',42,53),('stretch_probe_CO',53,47)]:d[name]=stretch(i,j)
 for name,c,o,h in [('Tyr16',3,6,12),('Tyr32',16,19,25),('Tyr57',29,32,38),('Asp103',40,42,46)]:d['torsion_'+name+'_OH']=rotate([h],c,o)
 d['rotor_Asp103_methyl']=rotate([43,44,45],39,40)
 d['libration_Tyr32_ring']=rotate([15,16,17,19,22,23,25],14,18)
 d['libration_Tyr16_ring']=rotate([2,3,4,6,9,10,12],1,5)
 n=np.cross(x[48]-x[47],x[52]-x[47]);a=np.zeros_like(x);a[53]=n/norm(n);d['wag_probe_CO']=unit(a)
 w,L=np.linalg.eigh((H+H.T)/2)
 for i in range(12):d['eig'+str(i)]=L[:,i]
 if g is not None:d['isr']=np.linalg.solve(H,g)/norm(np.linalg.solve(H,g));d['gradient']=g/norm(g)
 return d
CORE=['isr','eig0','eig1','eig2','stretch_Tyr32_Tyr57','torsion_Tyr32_OH','torsion_Tyr16_OH','wag_probe_CO']
EXTENDED=['eig3','gradient','stretch_Tyr16_probe','stretch_Asp103_probe','torsion_Tyr57_OH','torsion_Asp103_OH','rotor_Asp103_methyl','libration_Tyr32_ring','libration_Tyr16_ring','stretch_probe_CO']
def hvp_check(H,d,fd,h,policy,scalar=True):
 d=d/norm(d);a=H@d;ca=float(d@a);cf=float(d@fd);ve=float(norm(fd-a));se=abs(cf-ca)
 vb=max(policy['hvp_relative']*norm(a),3*max(policy['gradient_noise_vector'],1e-9)/h)
 sb=3*max(policy['gradient_noise_max'],1e-8)/h
 sp=cf>0 and (se/max(abs(ca),1e-300)<=.05 or se<=sb)
 vp=ve<=vb
 return dict(step_bohr=h,curvature_analytic=ca,curvature_fd=cf,curvature_relative_error=se/max(abs(ca),1e-300),curvature_absolute_error=se,scalar_noise_bound=sb,scalar_pass=bool(sp),hvp_error_norm=ve,hvp_relative_error=ve/max(norm(a),1e-300),hvp_noise_aware_bound=float(vb),hvp_pass=bool(vp),passes=bool(sp and vp))
def secant_model(H,D,Y):
 """Symmetric minimum-Frobenius update of tested column space, no eigenvalue clipping."""
 u,s,vt=np.linalg.svd(D,full_matrices=False);keep=s>s[0]*1e-6;Q=u[:,keep]
 B=Y@((vt[keep].T/s[keep])@u[:,keep].T)@Q
 A=Q.T@B;Bs=B-Q@((A-A.T)/2);E=Bs-H@Q
 corrected=H+E@Q.T+Q@E.T-Q@(Q.T@E)@Q.T
 return (corrected+corrected.T)/2,{'rank':int(sum(keep)),'condition_retained':float(s[0]/s[keep][-1]),'projected_fd_asymmetry':float(norm(A-A.T)),'projected_fd_asymmetry_max_abs':float(abs(A-A.T).max()),'projected_fd_antisymmetry_spectral_norm':float(np.linalg.norm((A-A.T)/2,2)),'fit_residual_norm':float(norm(corrected@Q-B))}
def compliance(H,g):
 H=(H+H.T)/2;w=np.linalg.eigvalsh(H)
 if w.min()<=1e-7:raise ValueError('nonpositive/unresolved effective Hessian; clipping prohibited')
 v=np.linalg.solve(H,g);chi=float(g@v)
 if chi<=1e-15:raise ValueError('uncontrollable field')
 return chi,v/chi

def field_contract(M,I,Co):return 4*np.einsum('xpi,pi->x',M,I@Co)
def mode_analysis(H,g,masses):
 sm=np.sqrt(np.repeat(masses,3));k,L=np.linalg.eigh(H/np.outer(sm,sm));b=L.T@(g/sm)
 if k.min()<=0:raise ValueError('Nonpositive constrained mass-weighted mode')
 contribution=b*b/k;return k,L/sm[:,None],b,contribution
