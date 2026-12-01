"""Second-order study: evaluate the Wu-Boxer MK field observable at rigid Tyr16
translations with many fixed grid orientations. Reuses the first-order conventions
(../../scripts/wb.py) read-only; all outputs go to second_order/.

Usage: so_evaluate.py <mode> <s> <density>:<n_orient> [...] [--level L] [--tol T]
  mode: study | level5 | tightref | tightgrad | endpoint (endpoint requires frozen predictions)
  Every evaluation is checkpointed (raw/<label>.rows.jsonl, charges/<label>/); SCF
  densities are reused, so interrupted runs resume without recomputation
  (amendment 1; v1 as launched is archived in raw/so_evaluate_v1_as_launched.py).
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


def scf(sym, xyz, conv_tol, grid_level, log, gtol=None):
    mol = wb.cluster_mol(sym, xyz)
    mf = wb.make_rks(mol, conv_tol=conv_tol)
    if gtol is not None:
        mf.conv_tol_grad = gtol  # amendment 2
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
                    conv_tol=conv_tol, conv_tol_grad=float(mf.conv_tol_grad), grid_level=grid_level, seconds=time.perf_counter() - t, nao=int(mol.nao))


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


def scf_or_resume(label, sym, xyz, conv_tol, grid_level, gtol=None):
    dmf, info_f = RAW / f'{label}_dm.npy', RAW / f'{label}_scf.json'
    mol = wb.cluster_mol(sym, xyz)
    if dmf.exists():
        if info_f.exists():
            info = json.loads(info_f.read_text())
        elif (RAW / f'{label}.json').exists():
            info = json.loads((RAW / f'{label}.json').read_text())['scf']
        else:  # SCF finished before the v1 process was stopped; recover from its log
            log = (RAW / f'{label}_scf.log').read_text()
            e = float([l for l in log.splitlines() if l.startswith('converged SCF energy')][-1].split('=')[1])
            g = float(log.split('|g|=')[-1].split()[0])
            info = dict(energy_Eh=e, converged=True, orbital_gradient_norm_last_cycle=g, conv_tol=conv_tol,
                        grid_level=grid_level, recovered_from='v1 SCF log + saved density', nao=int(mol.nao))
        info_f.write_text(json.dumps(info, indent=1))
        return mol, np.load(dmf), info
    mf, info = scf(sym, xyz, conv_tol, grid_level, RAW / f'{label}_scf.log', gtol)
    np.save(dmf, mf.make_rdm1()); info_f.write_text(json.dumps(info, indent=1))
    return mol, np.load(dmf), info


def run(mode, s, plan, conv_tol=1e-11, grid_level=4, gtol=None):
    label = f'{mode}_{tag(s)}'
    sym, xyz, u = geometry(s)
    gx = GEO / f'{label}.xyz'
    if not gx.exists():
        wb.write_xyz(gx, sym, xyz, f'rigid Tyr16 translation s={s:+.4f} A along reference O_L->O16')
    rows_f, final = RAW / f'{label}.rows.jsonl', RAW / f'{label}.json'
    if not rows_f.exists() and final.exists():  # seed checkpoint from a completed v1 record
        rows_f.write_text(''.join(json.dumps(r) + '\n' for r in json.loads(final.read_text())['rows']))
    done = {(r['density'], r['seed']) for r in map(json.loads, rows_f.read_text().splitlines())} if rows_f.exists() else set()
    todo = [(d, sd) for d, sds in plan for sd in sds if (d, -1 if sd is None else sd) not in done]
    print(label, 'requested', sum(len(x) for _, x in plan), 'already done', len(done), 'to run', len(todo), flush=True)
    if not todo:
        return
    mol, dm, info = scf_or_resume(label, sym, xyz, conv_tol, grid_level, gtol)
    idx = wb.load_index(); cdir = CHG / label; cdir.mkdir(exist_ok=True)
    for dens, sd in todo:
        t = time.perf_counter()
        pts = wb.mk_grid(sym, xyz, dens, seed=sd)
        q, fit = wb.mk_fit(sym, xyz, pts, esp(mol, dm, pts))
        r = dict(density=dens, seed=-1 if sd is None else sd, **fit, total_charge=float(q.sum()),
                 q_O16=float(q[idx['tyr16_O']]), q_H16=float(q[idx['tyr16_H']]),
                 q_O103=float(q[idx['asp103_O']]), q_H103=float(q[idx['asp103_H']]))
        for p in POS:
            f16 = wb.field_from_charges(q, xyz, [idx['tyr16_O'], idx['tyr16_H']], idx['probe_C'], idx['probe_O'], p)
            f103 = wb.field_from_charges(q, xyz, [idx['asp103_O'], idx['asp103_H']], idx['probe_C'], idx['probe_O'], p)
            r[f'F16_{p}'] = f16; r[f'F103_{p}'] = f103; r[f'Ftot_{p}'] = f16 + f103
        r['seconds'] = time.perf_counter() - t
        np.save(cdir / f'd{dens}_s{r["seed"]}.npy', q)
        with open(rows_f, 'a') as f:
            f.write(json.dumps(r) + '\n')
        print(label, dens, r['seed'], round(r['Ftot_CO_average'], 4), round(r['seconds'], 1), flush=True)
    rows = [json.loads(l) for l in rows_f.read_text().splitlines()]
    rec = dict(mode=mode, s_A=s, direction_unit=u.tolist(), scf=info,
               O16_OL_A=float(np.linalg.norm(xyz[idx['tyr16_O']] - xyz[idx['probe_O']])),
               geometry_sha256=wb.sha(gx), rows=rows)
    final.write_text(json.dumps(rec, indent=1))
    print(label, 'complete', len(rows), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    opts = {'--level': 4, '--tol': 1e-11, '--gtol': 0.0}
    for o in list(opts):
        if o in a:
            i = a.index(o); opts[o] = type(opts[o])(float(a[i + 1])) if o == '--level' else float(a[i + 1]); del a[i:i + 2]
    mode, s = a[0], float(a[1])
    plan = [(int(x.split(':')[0]), seeds(int(x.split(':')[1]))) for x in a[2:]]
    if mode == 'endpoint' and not (SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.json').exists():
        sys.exit('refusing to evaluate endpoints before predictions are frozen')
    run(mode, s, plan, conv_tol=opts['--tol'], grid_level=int(opts['--level']), gtol=opts['--gtol'] or None)
