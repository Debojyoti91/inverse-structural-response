"""Energy Hessian in S by central differences of analytic gradients (grid response) along the
tangent basis B = J(q*) at the stationary reference. Every point is checkpointed (energy, full
gradient, SCF density). Usage: me_fd.py [h]"""
import json, sys
import numpy as np
import me_core as mc
import wb

h = float(sys.argv[1]) if len(sys.argv) > 1 else 0.01
opt = json.loads((mc.RAW / 'opt_result.json').read_text())
sym, x_base = wb.read_xyz(wb.GEO / 'cluster_reference.xyz')
S = mc.Subspace(x_base)
qs = np.array(opt['q'])
B = S.jacobian(qs)                       # tangent basis at the stationary point (3N x 30)
xs = S.x(qs)
np.save(mc.RAW / 'tangent_basis_B.npy', B)
dm_ref = np.load(mc.RAW / 'stationary_reference_dm.npy')
PT = mc.RAW / 'fd_points'; PT.mkdir(exist_ok=True)


def point(label, x):
    f = PT / f'{label}.npz'
    if f.exists():
        return
    mf, info, G = mc.scf_grad(x, dm0=dm_ref, log=PT / f'{label}_scf.log')
    np.savez(f, x=x, E=info['energy_Eh'], G=G, dm=mf.make_rdm1(), info=json.dumps(info))
    print(label, info['energy_Eh'], round(info['scf_seconds'] + info['grad_seconds'], 1), flush=True)


point('ref', xs)
for i in range(S.m):
    for sg, nm in ((+1, 'p'), (-1, 'm')):
        point(f'c{i:02d}{nm}', xs + sg * h * B[:, i].reshape(-1, 3))
print('FD_DONE', flush=True)
