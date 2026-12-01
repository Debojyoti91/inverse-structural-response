"""Numerical convergence, curvature, and frozen second-order predictions.
Uses only the |s| <= 0.05 A data (no endpoint values). Refuses to run if any
second-order endpoint result exists."""
import csv, json, time, hashlib
from pathlib import Path
import numpy as np

SO = Path(__file__).resolve().parents[1]
RAW = SO / 'raw'
BENCH = SO.parent
assert not list(RAW.glob('endpoint_*.json')), 'endpoint results already exist'
POS = ('CO_average', 'midpoint', 'O', 'C')
COMP = ('Ftot', 'F16', 'F103')
H1, H2 = 0.03, 0.05


def tag(s):
    return f's{s:+.3f}'.replace('+', 'p').replace('-', 'm').replace('.', '_')


def load(mode, s):
    return json.loads((RAW / f'{mode}_{tag(s)}.json').read_text())


def series(rec, dens, key, seeds=None):
    rows = {r['seed']: r[key] for r in rec['rows'] if r['density'] == dens}
    sd = sorted(rows) if seeds is None else seeds
    return np.array([rows[k] for k in sd]), sd


def stencil(F):
    """F: dict s -> per-orientation arrays (same orientation order)."""
    D = {h: (F[h] - F[-h]) / (2 * h) for h in (H1, H2)}
    K2 = {h: (F[h] - 2 * F[0.0] + F[-h]) / h ** 2 for h in (H1, H2)}
    w = H2 ** 2 / (H2 ** 2 - H1 ** 2), H1 ** 2 / (H2 ** 2 - H1 ** 2)
    return dict(D03=D[H1], D05=D[H2], kR=w[0] * D[H1] - w[1] * D[H2],
                k2_03=K2[H1], k2_05=K2[H2], k2R=w[0] * K2[H1] - w[1] * K2[H2])


def ms(x):
    x = np.asarray(x)
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


S = (-0.05, -0.03, 0.0, 0.03, 0.05)
S3 = (-0.05, 0.0, 0.05)
study = {s: load('study', s) for s in S}
cfg = json.loads((SO / 'SECOND_ORDER_PROTOCOL.json').read_text())
first = json.loads((BENCH / 'FROZEN_PREDICTIONS.json').read_text())
k_first = {c: first['positions']['CO_average'][c]['k'] for c in COMP}
k_first_se = {c: first['positions']['CO_average'][c]['k_h0.01_se'] for c in COMP}


def common(recs, dens):
    """Orientations present at this density in every record (amendment 1)."""
    sets = [{r['seed'] for r in rec['rows'] if r['density'] == dens} for rec in recs]
    return sorted(set.intersection(*sets))


SEED40 = common([study[s] for s in S], 40)

# ------------------------------------------------ numerical convergence table
num = []
for dens in (20, 40, 80):  # density check defined on h = 0.05 (s = -0.05, 0, +0.05)
    sd = common([study[s] for s in S3], dens)
    for c in COMP:
        key = f'{c}_CO_average'
        F = {s: series(study[s], dens, key, sd)[0] for s in S3}
        D5 = (F[0.05] - F[-0.05]) / 0.10; K5 = (F[0.05] - 2 * F[0.0] + F[-0.05]) / 0.05 ** 2
        num.append(dict(check='density', density=dens, grid_level=4, scf_tol=1e-11, n_orientations=len(sd), component=c,
                        F0_mean=float(F[0.0].mean()), F0_orientation_sd=float(F[0.0].std(ddof=1)),
                        D05_mean=ms(D5)[0], D05_se=ms(D5)[1], k2_05_mean=ms(K5)[0], k2_05_se=ms(K5)[1]))
# orientation-count convergence at the primary density (full stencil)
for n in sorted({5, 10, 20, len(SEED40)}):
    if n > len(SEED40):
        continue
    for c in COMP:
        key = f'{c}_CO_average'
        F = {s: series(study[s], 40, key, SEED40[:n])[0] for s in S}
        st = stencil(F)
        num.append(dict(check='orientation_count', density=40, grid_level=4, scf_tol=1e-11, n_orientations=n, component=c,
                        F0_mean=float(F[0.0].mean()), F0_orientation_sd=float(F[0.0].std(ddof=1)),
                        **{f'{q}_mean': ms(v)[0] for q, v in st.items()}, **{f'{q}_se': ms(v)[1] for q, v in st.items()}))
# DFT integration grid level 5 vs 4 (paired, common orientations), h = 0.05
lv = {s: load('level5', s) for s in S3}
checks = {}
sdl = common(list(lv.values()) + [study[s] for s in S3], 40)
for c in COMP:
    key = f'{c}_CO_average'
    F5 = {s: series(lv[s], 40, key, sdl)[0] for s in lv}
    F4 = {s: series(study[s], 40, key, sdl)[0] for s in lv}
    k5 = (F5[0.05] - 2 * F5[0.0] + F5[-0.05]) / 0.05 ** 2
    k4 = (F4[0.05] - 2 * F4[0.0] + F4[-0.05]) / 0.05 ** 2
    d5 = (F5[0.05] - F5[-0.05]) / 0.1; d4 = (F4[0.05] - F4[-0.05]) / 0.1
    checks[f'level5_{c}'] = dict(n_orientations=len(sdl), k2_l5=ms(k5), k2_l4=ms(k4), paired_k2_diff=ms(k5 - k4),
                                 D05_l5=ms(d5), D05_l4=ms(d4), paired_D_diff=ms(d5 - d4),
                                 F0_paired_diff=ms(F5[0.0] - F4[0.0]))
    num.append(dict(check='dft_grid_level5_minus_level4', density=40, grid_level=5, scf_tol=1e-11, n_orientations=len(sdl), component=c,
                    F0_mean=ms(F5[0.0] - F4[0.0])[0], F0_orientation_sd=float(np.std(F5[0.0] - F4[0.0], ddof=1)),
                    k2_05_mean=ms(k5 - k4)[0], k2_05_se=ms(k5 - k4)[1], D05_mean=ms(d5 - d4)[0], D05_se=ms(d5 - d4)[1]))
# SCF tightness (1e-12 vs 1e-11 at s = 0) and reproduction of the first-order reference (1e-10)
tr = load('tightgrad', 0.0)  # amendment 2
sdt = common([tr, study[0.0]], 40)
orig = json.loads((BENCH / 'raw' / 'grid_sp0_000.json').read_text())
o40 = {(-1 if r['seed'] is None else r['seed']): r['Ftot_CO_average'] for r in orig['rows'] if r['density_pts_per_A2'] == 40}
for c in COMP:
    key = f'{c}_CO_average'
    a_ = series(tr, 40, key, sdt)[0]; b_ = series(study[0.0], 40, key, sdt)[0]
    checks[f'scf_tight_{c}'] = dict(n_orientations=len(sdt), max_abs_F_diff=float(np.abs(a_ - b_).max()))
    num.append(dict(check='scf_grad1e-8_minus_production', density=40, grid_level=4, scf_tol='gtol 1e-8', n_orientations=len(sdt), component=c,
                    F0_mean=float((a_ - b_).mean()), F0_orientation_sd=float(np.abs(a_ - b_).max())))
new5 = series(study[0.0], 40, 'Ftot_CO_average', [-1, 1, 2, 3, 4])[0]
checks['reproduce_first_order_reference'] = dict(max_abs_F_diff=float(np.abs(new5 - np.array([o40[k] for k in [-1, 1, 2, 3, 4]])).max()))
num.append(dict(check='reproduce_first_order_s0_5_orientations', density=40, grid_level=4, scf_tol=1e-11, n_orientations=5, component='Ftot',
                F0_mean=float((new5 - np.array([o40[k] for k in [-1, 1, 2, 3, 4]])).mean()),
                F0_orientation_sd=checks['reproduce_first_order_reference']['max_abs_F_diff']))
keys = []
for r in num:
    keys += [k for k in r if k not in keys]
with open(SO / 'ESP_NUMERICAL_CONVERGENCE.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(num)

# ------------------------------------------------ curvature (primary density 40, 30 orientations)
curv, prim = [], {}
for p in POS:
    for c in COMP:
        key = f'{c}_{p}'
        F = {s: series(study[s], 40, key, SEED40)[0] for s in S}
        st = stencil(F)
        m = {q: ms(v) for q, v in st.items()}
        diff = ms(st['k2_03'] - st['k2_05'])  # paired
        step_ok = abs(diff[0]) <= 2 * diff[1]
        k2_choice = 'k2_05' if step_ok else 'k2R'
        dD = ms(st['D03'] - st['D05'])
        row = dict(position=p, component=c, n_orientations=len(F[0.0]),
                   D03=m['D03'][0], D03_se=m['D03'][1], D05=m['D05'][0], D05_se=m['D05'][1],
                   k_richardson=m['kR'][0], k_richardson_se=m['kR'][1],
                   k_first_order_h001=k_first[c] if p == 'CO_average' else None,
                   k2_h003=m['k2_03'][0], k2_h003_se=m['k2_03'][1], k2_h005=m['k2_05'][0], k2_h005_se=m['k2_05'][1],
                   k2_richardson=m['k2R'][0], k2_richardson_se=m['k2R'][1],
                   k2_step_diff_paired=diff[0], k2_step_diff_se=diff[1], k2_steps_consistent_2se=step_ok,
                   D_step_diff_paired=dD[0], D_step_diff_se=dD[1], k2_primary_choice=k2_choice)
        curv.append(row)
        prim[(p, c)] = dict(k=st['kR'], k2=st[k2_choice], choice=k2_choice, row=row)
with open(SO / 'CURVATURE_CONVERGENCE.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(curv[0])); w.writeheader(); w.writerows(curv)

# ------------------------------------------------ numerical acceptance (primary: total, CO_average)
P = prim[('CO_average', 'Ftot')]
k2m, k2se = ms(P['k2'])
acc_prec = k2se <= max(0.15 * abs(k2m), 25.0)
dens_k2 = {r['density']: (r['k2_05_mean'], r['k2_05_se']) for r in num if r['check'] == 'density' and r['component'] == 'Ftot'}
dens_ok = all(abs(dens_k2[a][0] - dens_k2[b][0]) <= 2 * np.hypot(dens_k2[a][1], dens_k2[b][1]) for a, b in ((20, 40), (40, 80), (20, 80)))
l5 = checks['level5_Ftot']['paired_k2_diff']
lvl_ok = abs(l5[0]) <= 2 * l5[1] if l5[1] > 0 else True
accept = dict(k2_precision=bool(acc_prec), density_convergence=bool(dens_ok), integration_grid=bool(lvl_ok),
              k2_steps_consistent=bool(P['row']['k2_steps_consistent_2se']))
numerically_validated = acc_prec and dens_ok and lvl_ok

# ------------------------------------------------ frozen predictions
pred, frows = {}, []
for c in COMP:
    Q = prim[('CO_average', c)]
    for s in (0.10, 0.20):
        d1 = Q['k'] * s; d2 = Q['k'] * s + 0.5 * Q['k2'] * s * s
        d2o = k_first[c] * s + 0.5 * Q['k2'] * s * s
        lin_first = first['forward_predictions_MVcm'][f'{s:.2f}'][c]['linear']
        pred[f'{c}_{s:.2f}'] = dict(dF1_new_k=ms(d1), dF2=ms(d2), dF2_with_first_order_k=ms(d2o), dF1_first_order_frozen=lin_first)
        for lab, v, se in (('first-order frozen (k=%.2f, h=0.01)' % k_first[c], lin_first, k_first_se[c] * s),
                           ('linear, second-order protocol k (Richardson)', *ms(d1)),
                           ('second order, k_R + k2', *ms(d2)),
                           ('second order, first-order k + k2', *ms(d2o))):
            frows.append(dict(s_A=s, component=c, prediction=lab, dF_MVcm=v, numerical_se_MVcm=se,
                              k_used=(k_first[c] if 'first' in lab else ms(Q['k'])[0]),
                              k2_used=(ms(Q['k2'])[0] if 'second' in lab else 0.0), k2_choice=Q['choice']))
with open(SO / 'SECOND_ORDER_FORWARD_PREDICTIONS.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(frows[0])); w.writeheader(); w.writerows(frows)

irows = []
kt, k2t = ms(P['k'])[0], k2m
for tgt, spub in ((8.7, 0.10), (14.7, 0.20)):
    disc = kt ** 2 + 2 * k2t * tgt
    base = dict(target_dF_MVcm=tgt, published_s_A=spub, k=kt, k2=k2t, discriminant=disc,
                turning_point_s_A=(-kt / k2t if k2t != 0 else None),
                max_reachable_dF_MVcm=(-kt ** 2 / (2 * k2t) if k2t < 0 else None), s_linear_A=tgt / kt,
                applied=bool(numerically_validated))
    if disc >= 0 and k2t != 0:
        r1 = (-kt + np.sqrt(disc)) / k2t; r2 = (-kt - np.sqrt(disc)) / k2t
        # orientation-wise propagation for the local branch
        ks, k2s = P['k'], P['k2']
        dd = ks ** 2 + 2 * k2s * tgt
        sb = np.where(dd >= 0, (-ks + np.sqrt(np.clip(dd, 0, None))) / k2s, np.nan)
        base.update(local_branch_s_A=r1, local_branch_se_A=float(np.nanstd(sb, ddof=1) / np.sqrt(np.sum(~np.isnan(sb)))),
                    other_root_s_A=r2, abs_err_local_vs_published_A=r1 - spub, rel_err_local_vs_published=(r1 - spub) / spub,
                    local_branch_inside_turning_point=bool(abs(r1) < abs(-kt / k2t)))
    else:
        base.update(local_branch_s_A=None, other_root_s_A=None, note='no real root: target beyond the quadratic maximum')
    base['note_independence'] = 'reciprocal of the forward model; not an independent validation; no minimum-energy claim'
    irows.append(base)
with open(SO / 'SECOND_ORDER_INVERSE_PREDICTIONS.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=sorted({k for r in irows for k in r}, key=lambda k: list(irows[0]).index(k) if k in irows[0] else 99))
    w.writeheader(); w.writerows(irows)

out = dict(frozen_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), numerical_acceptance=accept,
           numerically_validated=bool(numerically_validated), checks=checks,
           density_k2_h005_total=dens_k2,
           primary={c: dict(k=ms(prim[('CO_average', c)]['k']), k2=ms(prim[('CO_average', c)]['k2']),
                            k2_choice=prim[('CO_average', c)]['choice'],
                            F0=ms(series(study[0.0], 40, f'{c}_CO_average', SEED40)[0]), orientations=SEED40)
                    for c in COMP},
           first_order_k=k_first, forward=pred, inverse=irows,
           inputs_sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(RAW.glob('*.json'))})
f = SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.json'
assert not f.exists(), 'already frozen'
f.write_text(json.dumps(out, indent=1, default=float))
(SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.sha256').write_text(hashlib.sha256(f.read_bytes()).hexdigest() + '  SECOND_ORDER_FROZEN_PREDICTIONS.json\n')
print(json.dumps({k: out[k] for k in ('numerical_acceptance', 'primary', 'forward', 'inverse', 'density_k2_h005_total')}, indent=1, default=float))
