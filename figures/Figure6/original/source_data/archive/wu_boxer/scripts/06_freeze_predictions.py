"""Directional derivatives from the small-displacement data only, then freeze the
forward and inverse ISR predictions (written and hashed before any endpoint SCF)."""
import json, time
import numpy as np
import wb

cfg = json.loads((wb.ROOT / 'PRESPECIFIED_PROTOCOL.json').read_text())
D = cfg['primary_density_pts_per_A2']
assert not list(wb.RAW.glob('endpoint_*.json')), 'endpoint results already exist'


def series(stage, s, key):
    tagged = f's{s:+.3f}'.replace('+', 'p').replace('-', 'm').replace('.', '_')
    f = wb.RAW / ('grid_sp0_000.json' if s == 0 else f'{stage}_{tagged}.json')
    rec = json.loads(f.read_text())
    rows = [r for r in rec['rows'] if r['density_pts_per_A2'] == D]
    rows.sort(key=lambda r: -1 if r['seed'] is None else r['seed'])
    return np.array([r[key] for r in rows]), rec


out = {'primary_density_pts_per_A2': D, 'positions': {}}
conv_rows = []
for pos in ('CO_average', 'midpoint', 'O', 'C'):
    res = {}
    for comp in ('Ftot', 'F16', 'F103'):
        key = f'{comp}_{pos}'
        F0 = series('fd', 0.0, key)[0]
        Fp = {h: series('fd', h, key)[0] for h in (0.005, 0.010)}
        Fm = {h: series('fd', -h, key)[0] for h in (0.005, 0.010)}
        k = {h: (Fp[h] - Fm[h]) / (2 * h) for h in (0.005, 0.010)}   # per grid orientation
        d2 = {h: (Fp[h] + Fm[h] - 2 * F0) / h ** 2 for h in (0.005, 0.010)}
        n = len(F0)
        r = dict(F0=float(F0.mean()), F0_orientation_sd=float(F0.std(ddof=1)), n_orientations=n)
        for h in (0.005, 0.010):
            r[f'k_h{h}'] = float(k[h].mean()); r[f'k_h{h}_se'] = float(k[h].std(ddof=1) / np.sqrt(n))
            r[f'd2_h{h}'] = float(d2[h].mean()); r[f'd2_h{h}_se'] = float(d2[h].std(ddof=1) / np.sqrt(n))
        r['k_richardson'] = float(((4 * k[0.005] - k[0.010]) / 3).mean())
        r['k'] = r['k_h0.01']; r['d2F'] = r['d2_h0.01']
        tol = max(0.01 * abs(r['k']), 3 * np.hypot(r['k_h0.005_se'], r['k_h0.01_se']))
        r['k_step_difference'] = r['k_h0.005'] - r['k_h0.01']; r['k_converged'] = bool(abs(r['k_step_difference']) <= tol)
        r['k_convergence_tolerance'] = float(tol)
        res[comp] = r
        for h in (0.005, 0.010):
            conv_rows.append(dict(position=pos, component=comp, h_A=h, k_MVcm_per_A=r[f'k_h{h}'], k_orientation_se=r[f'k_h{h}_se'],
                                  d2F_MVcm_per_A2=r[f'd2_h{h}'], d2F_orientation_se=r[f'd2_h{h}_se'],
                                  k_richardson=r['k_richardson'], converged=r['k_converged'], tolerance=r['k_convergence_tolerance']))
    out['positions'][pos] = res

P = out['positions']['CO_average']
pred = {}
for s in (0.10, 0.20):
    pred[f'{s:.2f}'] = {c: dict(linear=P[c]['k'] * s, second_order=P[c]['k'] * s + 0.5 * P[c]['d2F'] * s * s)
                        for c in ('Ftot', 'F16', 'F103')}
inv = {}
for tgt, s_pub in ((8.7, 0.10), (14.7, 0.20)):
    k, d2 = P['Ftot']['k'], P['Ftot']['d2F']
    lin = tgt / k
    roots = np.roots([0.5 * d2, k, -tgt]) if abs(d2) > 0 else np.array([lin])
    roots = roots[np.isreal(roots)].real
    quad = float(roots[np.argmin(abs(roots - lin))]) if len(roots) else None
    inv[f'{tgt}'] = dict(target_dF_MVcm=tgt, published_s_A=s_pub, s_ISR_linear_A=lin, s_ISR_second_order_A=quad)
out['forward_predictions_MVcm'] = pred
out['inverse_predictions'] = inv
out['frozen_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
out['inputs_sha256'] = {f.name: wb.sha(f) for f in sorted(wb.RAW.glob('fd_*.json')) + [wb.RAW / 'grid_sp0_000.json']}
f = wb.ROOT / 'FROZEN_PREDICTIONS.json'
assert not f.exists(), 'predictions already frozen'
f.write_text(json.dumps(out, indent=1))
(wb.ROOT / 'FROZEN_PREDICTIONS.sha256').write_text(wb.sha(f) + '  FROZEN_PREDICTIONS.json\n')
import csv
with open(wb.ROOT / 'DIRECTIONAL_DERIVATIVE_CONVERGENCE.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(conv_rows[0])); w.writeheader(); w.writerows(conv_rows)
print(json.dumps({'CO_average': P, 'forward': pred, 'inverse': inv}, indent=1))
