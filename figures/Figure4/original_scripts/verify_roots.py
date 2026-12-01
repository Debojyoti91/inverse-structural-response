from pathlib import Path
import numpy as np, pandas as pd
root=Path(__file__).resolve().parents[2]/'Pyscf_calc_run'; here=Path(__file__).resolve().parent
K=np.load(root/'stage10/screening/methylaminyl/stage1/K_modes.npy'); b=np.load(root/'stage10/screening/methylaminyl/stage1/b_omega_modes.npy'); W=np.load(root/'stage11/methylaminyl/W_omega_modes_0.003.npy'); ev=27.211386245988
roots=pd.read_csv(here/'fig3_roots.csv'); rows=[]
for _,r in roots.iterrows():
 l=r['lambda']; A=np.diag(K)-l*W; q=np.linalg.solve(A,l*b); station=np.linalg.norm(A@q-l*b)/max(np.linalg.norm(l*b),1e-300); constraint=(b@q+.5*q@W@q)*ev-r.target_eV
 z=b+W@q; tangent=np.linalg.svd((z/np.linalg.norm(z))[None,:])[2][1:].T; index=np.sum(np.linalg.eigvalsh(tangent.T@A@tangent)<0)
 rows.append({'target_eV':r.target_eV,'lambda':l,'selected':r.selected,'stationary_relative_residual':station,'constraint_residual_eV':constraint,'tangent_negative_eigenvalues':index,'reported_character':r.character})
pd.DataFrame(rows).to_csv(here/'root_residual_check.csv',index=False)
lam=np.linalg.eigvalsh((W/np.outer(np.sqrt(K),np.sqrt(K)))); calculated=np.sort(1/lam); archived=np.sort(pd.read_csv(here/'fig3_poles.csv').pole_lambda.to_numpy()); print('maximum pole difference:',np.max(abs(calculated-archived))); print(pd.DataFrame(rows).to_string(index=False))
