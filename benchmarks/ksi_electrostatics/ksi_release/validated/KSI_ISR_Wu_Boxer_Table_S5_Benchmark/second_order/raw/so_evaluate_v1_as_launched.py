"""Second-order study: evaluate the Wu-Boxer MK field observable at rigid Tyr16
translations with many fixed grid orientations. Reuses the first-order conventions
(../../scripts/wb.py) read-only; all outputs go to second_order/.

Usage: so_evaluate.py study s1 s2 ...        densities 20/40/80 (protocol orientation counts)
       so_evaluate.py level5 s1 s2 ...       DFT grid level 5 check (density 40, 10 orientations)
       so_evaluate.py tightref               reference re-converged to 1e-12 Eh
       so_evaluate.py endpoint s1 s2 ...     requires SECOND_ORDER_FROZEN_PREDICTIONS.json
"""
import json, sys, time
from pathlib import Path
import numpy as np

SO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SO.parent / 'scripts'))
import wb  # noqa: E402  (first-order conventions; not modified)
from pyscf import gto, df  # noqa: E402
from pyscf.lib import pack_tril  # noqa: E402

RAW, CHG, GEO = SO / 'raw', SO / 'charges', SO / 'geometries'
POS = ('CO_average', 'midpoint', 'O', 'C')
NSEED = {20: 30, 40: 30, 80: 10}


def seeds(n):
    return [None] + list(range(1, n))


def tag(s):
    return f's{s:+.3f}'.replace('+', 'p').replace('-', 'm').replace('.', '_')


def geometry(s):
    sym, xyz = wb.read_xyz(wb.GEO / 'cluster_reference.xyz')
    idx = wb.load_index()
    u = xyz[idx['tyr16_O']] - xyz[idx['probe_O']]; u /= np.linalg.norm(u)
    x = xyz.copy(); x[idx['tyr16_atoms']] += s * u
    return sym, x, u


def scf(sym, xyz, conv_tol, grid_level, log):
    mol = wb.cluster_mol(sym, xyz)
    mf = wb.make_rks(mol, conv_tol=conv_tol)
    mf.grids.level = grid_level
    mf.verbose = 4; mf.stdout = open(log, 'w')
    t = time.perf_counter()
    mf.kernel(dm0=np.load(wb.RAW / 'scf_s+0.000_dm.npy'))  # reference density (first-order run)
    ok = bool(mf.converged)
    g = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ)))
    mf.stdout.close(); mf.stdout = sys.stdout; mf.verbose = 0; mol.stdout = sys.stdout
    if not ok:
        raise RuntimeError('SCF not converged')
    return mf, dict(energy_Eh=float(mf.e_tot), converged=ok, cycles=int(mf.cycles), orbital_gradient_norm=g,
                    conv_tol=conv_tol, grid_level=grid_level, seconds=time.perf_counter() - t, nao=int(mol.nao))


def esp(mol, dm, pts, chunk=1000):
    """Exact ESP (a.u.) at points (Angstrom); packed 3-centre route, equal to
    wb.esp_at to 1e-12 au (checked in the protocol pre-study)."""
    P = np.asarray(pts) / wb.ANG_PER_BOHR
    dmp = pack_tril(dm + dm.T - np.diag(np.diag(dm)))
    vel = np.empty(len(P))
    for i0 in range(0, len(P), chunk):
        fm = gto.fakemol_for_charges(P[i0:i0 + chunk]); fm.cart = True
        vel[i0:i0 + chunk] = dmp @ df.incore.aux_e2(mol, fm, intor='int3c2e', aosym='s2ij')
    Z = mol.atom_charges(); R = mol.atom_coords()
    return (Z[None] / np.linalg.norm(P[:, None] - R[None], axis=2)).sum(1) - vel


def fields(sym, xyz, mf, plan, label):
    idx = wb.load_index(); dm = mf.make_rdm1()
    rows, Q = [], {}
    for dens, sds in plan:
        for sd in sds:
            t = time.perf_counter()
            pts = wb.mk_grid(sym, xyz, dens, seed=sd)
            q, fit = wb.mk_fit(sym, xyz, pts, esp(mf.mol, dm, pts))
            r = dict(density=dens, seed=-1 if sd is None else sd, **fit, total_charge=float(q.sum()),
                     q_O16=float(q[idx['tyr16_O']]), q_H16=float(q[idx['tyr16_H']]),
                     q_O103=float(q[idx['asp103_O']]), q_H103=float(q[idx['asp103_H']]))
            for p in POS:
                f16 = wb.field_from_charges(q, xyz, [idx['tyr16_O'], idx['tyr16_H']], idx['probe_C'], idx['probe_O'], p)
                f103 = wb.field_from_charges(q, xyz, [idx['asp103_O'], idx['asp103_H']], idx['probe_C'], idx['probe_O'], p)
                r[f'F16_{p}'] = f16; r[f'F103_{p}'] = f103; r[f'Ftot_{p}'] = f16 + f103
            r['seconds'] = time.perf_counter() - t
            rows.append(r); Q[f'd{dens}_s{r["seed"]}'] = q
    np.savez_compressed(CHG / f'{label}_MK_charges.npz', **Q)
    return rows


def run(mode, s, plan, conv_tol=1e-11, grid_level=4):
    label = f'{mode}_{tag(s)}'
    out = RAW / f'{label}.json'
    if out.exists():
        print('exists', out.name); return
    sym, xyz, u = geometry(s)
    wb.write_xyz(GEO / f'{label}.xyz', sym, xyz, f'rigid Tyr16 translation s={s:+.4f} A along reference O_L->O16')
    mf, info = scf(sym, xyz, conv_tol, grid_level, RAW / f'{label}_scf.log')
    np.save(RAW / f'{label}_dm.npy', mf.make_rdm1())
    rows = fields(sym, xyz, mf, plan, label)
    idx = wb.load_index()
    rec = dict(mode=mode, s_A=s, direction_unit=u.tolist(), scf=info,
               O16_OL_A=float(np.linalg.norm(xyz[idx['tyr16_O']] - xyz[idx['probe_O']])),
               geometry_sha256=wb.sha(GEO / f'{label}.xyz'), rows=rows)
    out.write_text(json.dumps(rec, indent=1))
    print(label, info['energy_Eh'], 'n_rows', len(rows), flush=True)


if __name__ == '__main__':
    mode = sys.argv[1]; S = [float(v) for v in sys.argv[2:]]
    if mode == 'study':
        plan = [(d, seeds(n)) for d, n in NSEED.items()]
        for s in S:
            run('study', s, plan)
    elif mode == 'level5':
        for s in S:
            run('level5', s, [(40, seeds(10))], grid_level=5)
    elif mode == 'tightref':
        run('tightref', 0.0, [(40, seeds(10))], conv_tol=1e-12)
    elif mode == 'endpoint':
        if not (SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.json').exists():
            sys.exit('refusing to evaluate endpoints before predictions are frozen')
        for s in S:
            run('endpoint', s, [(40, seeds(30))])
