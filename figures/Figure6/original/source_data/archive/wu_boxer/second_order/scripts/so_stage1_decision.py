"""Amendment 1, stage-1 rule: orientation count N for the primary density from the
precision of k2(h=0.05) over the first 10 orientations. Precision only; no endpoint data."""
import json, math, time
from pathlib import Path
import numpy as np

SO = Path(__file__).resolve().parents[1]; RAW = SO / 'raw'
assert not list(RAW.glob('endpoint_*')), 'endpoint data exist'
rec = {s: json.loads((RAW / f'study_{t}.json').read_text()) for s, t in ((-0.05, 'sm0_050'), (0.0, 'sp0_000'), (0.05, 'sp0_050'))}
sd = [-1] + list(range(1, 10))
out = {}
for c in ('Ftot', 'F16', 'F103'):
    F = {s: np.array([{r['seed']: r[f'{c}_CO_average'] for r in rec[s]['rows'] if r['density'] == 40}[k] for k in sd]) for s in rec}
    k2 = (F[0.05] - 2 * F[0.0] + F[-0.05]) / 0.05 ** 2
    D = (F[0.05] - F[-0.05]) / 0.10
    out[c] = dict(k2_05_mean=float(k2.mean()), k2_05_sd=float(k2.std(ddof=1)), k2_05_se10=float(k2.std(ddof=1) / math.sqrt(10)),
                  D05_mean=float(D.mean()), D05_se10=float(D.std(ddof=1) / math.sqrt(10)))
t = out['Ftot']
T = max(0.15 * abs(t['k2_05_mean']), 25.0)
N = min(30, max(10, math.ceil(1.5 * 10 * (t['k2_05_se10'] / T) ** 2)))
dec = dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), rule='N = min(30, max(10, ceil(1.5*10*(SE10/T)^2))), T = max(0.15|k2|, 25)',
           target_T=T, N=N, stage1=out)
(SO / 'STAGE1_ORIENTATION_DECISION.json').write_text(json.dumps(dec, indent=1))
print(json.dumps(dec, indent=1))
