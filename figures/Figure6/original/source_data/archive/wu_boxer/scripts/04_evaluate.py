"""Evaluate the published observable at rigid Tyr16 translations s (Angstrom) along the
reference O_L -> O16 unit vector. Every geometry gets its own SCF and its own MK fit.

Usage: 04_evaluate.py grid            reference SCF + MK grid density/orientation study
       04_evaluate.py fd   s1 s2 ...  small-displacement points for k (and d2F/ds2)
       04_evaluate.py endpoint s ...  endpoint validation (requires frozen predictions)
"""
import json, sys, time
import numpy as np
import wb

REF = wb.GEO / 'cluster_reference.xyz'
POS = ('CO_average', 'midpoint', 'O', 'C')
SEEDS = (None, 1, 2, 3, 4)  # unrotated Fibonacci grid + 4 random global grid orientations


def displaced(s):
    sym, xyz = wb.read_xyz(REF)
    idx = wb.load_index()
    u = xyz[idx['tyr16_O']] - xyz[idx['probe_O']]; u /= np.linalg.norm(u)
    x = xyz.copy(); x[idx['tyr16_atoms']] += s * u
    return sym, x, u


def tag(s):
    return f's{s:+.3f}'.replace('+', 'p').replace('-', 'm').replace('.', '_')


def dm_ref():
    f = wb.RAW / 'scf_s+0.000_dm.npy'
    return np.load(f) if f.exists() else None


def evaluate(s, densities, seeds, stage):
    sym, xyz, u = displaced(s)
    out_json = wb.RAW / f'{stage}_{tag(s)}.json'
    if out_json.exists():
        return json.loads(out_json.read_text())
    mf, info = wb.run_scf(sym, xyz, dm0=dm_ref(), log=wb.RAW / f'{stage}_{tag(s)}_scf.log')
    if s == 0.0:
        np.save(wb.RAW / 'scf_s+0.000_dm.npy', mf.make_rdm1())
    wb.write_xyz(wb.GEO / f'{stage}_{tag(s)}.xyz', sym, xyz, f'rigid Tyr16 translation s={s:+.4f} A along O_L->O16')
    idx = wb.load_index()
    rows = []
    for d in densities:
        for sd in seeds:
            t = time.perf_counter()
            r = wb.observable(sym, xyz, mf, d, seed=sd, positions=POS, tag=f'{stage}_{tag(s)}')
            r['seconds'] = time.perf_counter() - t
            rows.append(r)
    rec = dict(s_A=s, stage=stage, direction_unit=u.tolist(), scf=info,
               O16_OL_A=float(np.linalg.norm(xyz[idx['tyr16_O']] - xyz[idx['probe_O']])),
               H16_OL_A=float(np.linalg.norm(xyz[idx['tyr16_H']] - xyz[idx['probe_O']])),
               O103_OL_A=float(np.linalg.norm(xyz[idx['asp103_O']] - xyz[idx['probe_O']])),
               qm_dipole_D=np.asarray(mf.dip_moment(verbose=0)).tolist(), rows=rows)
    out_json.write_text(json.dumps(rec, indent=1))
    return rec


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'grid':
        evaluate(0.0, densities=(1, 2, 5, 10, 20, 40), seeds=SEEDS, stage='grid')
    elif mode == 'fd':
        cfg = json.loads((wb.ROOT / 'PRESPECIFIED_PROTOCOL.json').read_text())
        for s in map(float, sys.argv[2:]):
            evaluate(s, densities=(cfg['primary_density_pts_per_A2'],), seeds=SEEDS, stage='fd')
    elif mode == 'endpoint':
        frozen = wb.ROOT / 'FROZEN_PREDICTIONS.json'
        if not frozen.exists():
            sys.exit('refusing to run endpoints before predictions are frozen')
        cfg = json.loads((wb.ROOT / 'PRESPECIFIED_PROTOCOL.json').read_text())
        for s in map(float, sys.argv[2:]):
            evaluate(s, densities=(cfg['primary_density_pts_per_A2'],), seeds=SEEDS, stage='endpoint')
