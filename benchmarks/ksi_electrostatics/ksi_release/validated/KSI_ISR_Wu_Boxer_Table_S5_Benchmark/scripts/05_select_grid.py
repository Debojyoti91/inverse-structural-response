"""Apply the prespecified grid-density rule to the reference grid study and record the
primary density in PRESPECIFIED_PROTOCOL.json (as an appended, timestamped field)."""
import json, time
import numpy as np
import wb

rec = json.loads((wb.RAW / 'grid_sp0_000.json').read_text())
dens = sorted({r['density_pts_per_A2'] for r in rec['rows']})
stats = {}
for d in dens:
    v = np.array([r['Ftot_CO_average'] for r in rec['rows'] if r['density_pts_per_A2'] == d])
    stats[d] = (float(v.mean()), float(v.std(ddof=1)))
top = stats[max(dens)][0]
chosen = max(dens)
for d in dens:
    if stats[d][1] <= 0.01 and abs(stats[d][0] - top) <= 0.02:
        chosen = d; break
p = wb.ROOT / 'PRESPECIFIED_PROTOCOL.json'
cfg = json.loads(p.read_text())
cfg['primary_density_pts_per_A2'] = chosen
cfg['primary_density_selected_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
cfg['primary_density_selection_stats'] = {str(d): {'mean_Ftot_MVcm': m, 'orientation_sd_MVcm': s} for d, (m, s) in stats.items()}
p.write_text(json.dumps(cfg, indent=1))
print(json.dumps(cfg['primary_density_selection_stats'], indent=1), 'chosen', chosen)
