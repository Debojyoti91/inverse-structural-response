"""Projected field gradient g_S (MV/cm per unit) from matched-orientation central differences on
the Hessian FD points; orientation-count convergence and first-order compliance precision."""
import csv, json
import numpy as np
import me_core as mc
import me_isr as mi

h = 0.01
FD = mc.RAW / 'field'
opt = json.loads((mc.RAW / 'opt_result.json').read_text())
labels = opt['labels']; m = len(labels)
H = np.load(mc.RAW / 'H_S.npy'); B = np.load(mc.RAW / 'tangent_basis_B.npy')


def rows(stem):
    return {json.loads(l)['seed']: json.loads(l) for l in (FD / f'{stem}.rows.jsonl').read_text().splitlines()}


R0 = rows('fd_points__ref')
pts = {(j, s): rows(f'fd_points__c{j:02d}{s}') for j in range(m) for s in 'pm'}
common = sorted(set(R0).intersection(*[set(v) for v in pts.values()]))
out = {}
for comp in ('Ftot', 'F16', 'F103'):
    D = np.array([[(pts[(j, 'p')][sd][comp] - pts[(j, 'm')][sd][comp]) / (2 * h) for j in range(m)] for sd in common])  # (n_orient, m)
    out[comp] = D
np.save(mc.RAW / 'g_S_orientations.npy', out['Ftot'])
Dt = out['Ftot']; n = len(common)
g = Dt.mean(0); se = Dt.std(0, ddof=1) / np.sqrt(n)
np.save(mc.RAW / 'g_S.npy', g)
chi_o = np.array([d @ np.linalg.solve(H, d) for d in Dt])        # per-orientation compliance
chi = g @ np.linalg.solve(H, g)
# jackknife SE of chi computed from the mean gradient
jk = np.array([(lambda gg: gg @ np.linalg.solve(H, gg))(np.delete(Dt, i, 0).mean(0)) for i in range(n)])
chi_se = np.sqrt((n - 1) / n * np.sum((jk - jk.mean()) ** 2))
rows_out = []
for j in range(m):
    r = dict(coordinate=labels[j], g_Ftot=g[j], g_Ftot_se=se[j], g_F16=out['F16'][:, j].mean(), g_F103=out['F103'][:, j].mean(),
             n_orientations=n)
    for k in (5, 10, 20, 30):
        if k <= n:
            r[f'g_Ftot_first{k}'] = Dt[:k, j].mean()
    rows_out.append(r)
rows_out.append(dict(coordinate='COMPLIANCE chi_S (MV/cm)^2/Eh', g_Ftot=chi, g_Ftot_se=chi_se, n_orientations=n,
                     **{f'g_Ftot_first{k}': (lambda gg: gg @ np.linalg.solve(H, gg))(Dt[:k].mean(0)) for k in (5, 10, 20, 30) if k <= n}))
keys = []
for r in rows_out:
    keys += [k for k in r if k not in keys]
with open(mc.ME / 'FIELD_GRADIENT_CONVERGENCE.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows_out)
F0 = np.array([R0[s]['Ftot'] for s in common])
summary = dict(n_orientations=n, F0_mean=float(F0.mean()), F0_se=float(F0.std(ddof=1) / np.sqrt(n)),
               chi=float(chi), chi_se_jackknife=float(chi_se), chi_rel_se=float(chi_se / chi),
               g_max_abs=float(np.abs(g).max()), g_snr=[(labels[j], float(g[j] / se[j])) for j in np.argsort(-np.abs(g))[:8]])
(mc.RAW / 'gradient_summary.json').write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
