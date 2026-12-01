"""Optimize hydrogen positions only, all 32 aligned heavy atoms frozen,
B3LYP/6-31G(d,p) (Gaussian conventions, see wb.py). Usage: 03_hopt.py A|B"""
import json, sys, time
import numpy as np
from pyscf.geomopt.geometric_solver import optimize
import wb

v = sys.argv[1]
sym, xyz = wb.read_xyz(wb.GEO / f'cluster_aligned_start_{v}.xyz')
idx = wb.load_index()
heavy1 = [i + 1 for i in idx['heavy']]
ranges, s = [], heavy1[0]
for a, b in zip(heavy1, heavy1[1:] + [None]):
    if b != a + 1:
        ranges.append(f'{s}-{a}' if s != a else f'{s}'); s = b
cfile = wb.RAW / f'hopt_{v}_constraints.txt'
cfile.write_text('$freeze\nxyz ' + ','.join(ranges) + '\n')
mol = wb.cluster_mol(sym, xyz)
mf = wb.make_rks(mol, conv_tol=1e-9)
mf.verbose = 4; mf.stdout = open(wb.RAW / f'hopt_{v}_scf.log', 'w')
t = time.perf_counter()
conv = {'convergence_energy': 1e-6, 'convergence_grms': 3e-4, 'convergence_gmax': 4.5e-4,
        'convergence_drms': 1.2e-3, 'convergence_dmax': 1.8e-3}
traj = wb.RAW / f'hopt_{v}_geomeTRIC_optim.xyz'
outlog = wb.RAW / f'03_hopt_{v}.out'
if traj.exists() and 'Converged!' in outlog.read_text(errors='ignore'):
    # finalize a completed geomeTRIC run (first pass crashed after convergence on an
    # unsupported return_conv keyword); last trajectory frame = converged geometry
    lines = traj.read_text().splitlines(); n = int(lines[0])
    frames = [lines[i:i + n + 2] for i in range(0, len(lines), n + 2)]
    xyz_eq = np.array([[float(t) for t in l.split()[1:4]] for l in frames[-1][2:]])
    conv_flag = True
else:
    # assert_convergence (PySCF default) raises if geomeTRIC does not converge
    mol_eq = optimize(mf, maxsteps=300, constraints=str(cfile),
                      prefix=str(wb.RAW / f'hopt_{v}_geomeTRIC'), **conv)
    conv_flag = True
    xyz_eq = mol_eq.atom_coords(unit='Angstrom')
moved = float(np.abs(xyz_eq[idx['heavy']] - xyz[idx['heavy']]).max())
mf2, info = wb.run_scf(sym, xyz_eq, log=wb.RAW / f'hopt_{v}_final_scf.log')
g = mf2.nuc_grad_method().kernel()
hyd = [i for i in range(len(sym)) if sym[i] == 'H']
rec = dict(variant=v, geomeTRIC_converged=bool(conv_flag), wall_s=time.perf_counter() - t,
           max_heavy_atom_shift_A=moved, final_scf=info,
           max_abs_H_gradient_Eh_bohr=float(np.abs(g[hyd]).max()),
           rms_H_gradient_Eh_bohr=float(np.sqrt(np.mean(g[hyd] ** 2))))
wb.write_xyz(wb.GEO / f'cluster_Hopt_{v}.xyz', sym, xyz_eq,
             f'H-only optimized B3LYPG/6-31G(d,p) 6D, heavy atoms frozen; E={info["energy_Eh"]:.10f}')
(wb.RAW / f'hopt_{v}.json').write_text(json.dumps(rec, indent=1))
print(json.dumps(rec, indent=1))
