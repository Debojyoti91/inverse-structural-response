"""Assemble comparison tables, FINAL_VALIDATION.json and the comparison figure."""
import csv, json
import numpy as np
import wb

R = wb.ROOT
cfg = json.loads((R / 'PRESPECIFIED_PROTOCOL.json').read_text())
D = cfg['primary_density_pts_per_A2']
frozen = json.loads((R / 'FROZEN_PREDICTIONS.json').read_text())
assert wb.sha(R / 'FROZEN_PREDICTIONS.json') == (R / 'FROZEN_PREDICTIONS.sha256').read_text().split()[0]
PUB = {0.0: dict(F16=-50.8, F103=-23.7, Ftot=-74.5), 0.10: dict(F16=-41.5, F103=-24.3, Ftot=-65.8),
       0.20: dict(F16=-34.8, F103=-25.0, Ftot=-59.8)}
PUB_D = {0.10: dict(F16=9.3, F103=-0.6, Ftot=8.7), 0.20: dict(F16=16.0, F103=-1.3, Ftot=14.7)}
COMP = ('Ftot', 'F16', 'F103')
NAME = dict(Ftot='Total', F16='Tyr16', F103='Asp103')


def tagged(s):
    return f's{s:+.3f}'.replace('+', 'p').replace('-', 'm').replace('.', '_')


def load(stage, s):
    rec = json.loads((wb.RAW / ('grid_sp0_000.json' if s == 0 else f'{stage}_{tagged(s)}.json')).read_text())
    return rec


def stats(rec, key, dens=D):
    v = np.array([r[key] for r in rec['rows'] if r['density_pts_per_A2'] == dens])
    return float(v.mean()), float(v.std(ddof=1))


def write(name, rows):
    with open(R / name, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


ref = load('grid', 0.0)
build = json.loads((wb.GEO / 'cluster_build_record.json').read_text())
sel = json.loads((wb.GEO / 'reference_selection.json').read_text())

# ---------------- reference field validation
rows = []
for dens in sorted({r['density_pts_per_A2'] for r in ref['rows']}):
    for pos in ('CO_average', 'midpoint', 'O', 'C'):
        for c in COMP:
            m, sd = stats(ref, f'{c}_{pos}', dens)
            rows.append(dict(density_pts_per_A2=dens, primary_density=dens == D, field_position=pos,
                             primary_position=pos == 'CO_average', component=NAME[c], computed_MVcm=round(m, 4),
                             grid_orientation_sd_MVcm=round(sd, 5), published_MVcm=PUB[0.0][c],
                             abs_error_MVcm=round(m - PUB[0.0][c], 4), rel_error=round((m - PUB[0.0][c]) / abs(PUB[0.0][c]), 5),
                             O16_OL_model_A=round(ref['O16_OL_A'], 4), O16_OL_published_A=2.48))
write('REFERENCE_FIELD_VALIDATION.csv', rows)
ref_tot, ref_sd = stats(ref, 'Ftot_CO_average')
ref16, _ = stats(ref, 'F16_CO_average'); ref103, _ = stats(ref, 'F103_CO_average')
qrow = [r for r in ref['rows'] if r['density_pts_per_A2'] == D]
charges = {k: float(np.mean([r[k] for r in qrow])) for k in ('q_O16', 'q_H16', 'q_O103', 'q_H103')}

# ---------------- endpoints & forward
P = frozen['positions']['CO_average']
fwd, endrows = [], []
end = {}
for s in (0.10, 0.20):
    e = load('endpoint', s); end[s] = e
    for c in COMP:
        Fm, Fsd = stats(e, f'{c}_CO_average')
        F0 = P[c]['F0']
        dft = Fm - F0
        lin = frozen['forward_predictions_MVcm'][f'{s:.2f}'][c]['linear']
        quad = frozen['forward_predictions_MVcm'][f'{s:.2f}'][c]['second_order']
        pub = PUB_D[s][c]
        endrows.append(dict(s_A=s, component=NAME[c], O16_OL_model_A=round(e['O16_OL_A'], 4), F_endpoint_MVcm=round(Fm, 4),
                            grid_orientation_sd_MVcm=round(Fsd, 5), F_reference_MVcm=round(F0, 4), dF_DFT_endpoint_MVcm=round(dft, 4),
                            dF_published_MVcm=pub, F_published_MVcm=PUB[s][c], dF_endpoint_minus_published=round(dft - pub, 4),
                            rel_diff_vs_published=round((dft - pub) / abs(pub), 4), scf_converged=e['scf']['converged'],
                            scf_energy_Eh=e['scf']['energy_Eh']))
        for label, pred in (('ISR linear (k s)', lin), ('ISR second order', quad)):
            fwd.append(dict(s_A=s, component=NAME[c], prediction=label, dF_ISR_MVcm=round(pred, 4),
                            dF_DFT_endpoint_MVcm=round(dft, 4), dF_published_MVcm=pub,
                            abs_err_vs_DFT=round(pred - dft, 4), rel_err_vs_DFT=round((pred - dft) / abs(dft), 4) if abs(dft) > 1e-9 else None,
                            abs_err_vs_published=round(pred - pub, 4), rel_err_vs_published=round((pred - pub) / abs(pub), 4),
                            k_MVcm_per_A=round(P[c]['k'], 4), d2F_MVcm_per_A2=round(P[c]['d2F'], 3)))
write('FORWARD_ISR_COMPARISON.csv', fwd)
write('ENDPOINT_DFT_VALIDATION.csv', endrows)

# ---------------- inverse
inv = []
kt = P['Ftot']['k']; d2t = P['Ftot']['d2F']
for tgt, spub in ((8.7, 0.10), (14.7, 0.20)):
    fi = frozen['inverse_predictions'][f'{tgt}']
    # own-model check: the displacement our DFT model needs, by interpolating its own endpoint curve
    ss = np.array([0.0, 0.10, 0.20]); FF = np.array([0.0] + [stats(end[s], 'Ftot_CO_average')[0] - P['Ftot']['F0'] for s in (0.10, 0.20)])
    a2, a1, a0 = np.polyfit(ss, FF, 2)
    rts = np.roots([a2, a1, a0 - tgt]); rts = rts[np.isreal(rts)].real
    s_model = float(rts[np.argmin(abs(rts - tgt / kt))]) if len(rts) else None
    inv.append(dict(target_dF_MVcm=tgt, published_s_A=spub, k_MVcm_per_A=round(kt, 4),
                    s_ISR_linear_A=round(fi['s_ISR_linear_A'], 5), abs_err_linear_A=round(fi['s_ISR_linear_A'] - spub, 5),
                    rel_err_linear=round((fi['s_ISR_linear_A'] - spub) / spub, 4),
                    s_ISR_second_order_A=round(fi['s_ISR_second_order_A'], 5) if fi['s_ISR_second_order_A'] is not None else None,
                    abs_err_second_order_A=round(fi['s_ISR_second_order_A'] - spub, 5) if fi['s_ISR_second_order_A'] is not None else None,
                    s_required_by_own_DFT_endpoints_A=round(s_model, 5) if s_model is not None else None,
                    note='reciprocal of the forward prediction; not statistically independent; no minimum-energy claim'))
write('INVERSE_ISR_COMPARISON.csv', inv)

# ---------------- verdict per prespecified rule
def ok(pred, ref_, rel, absmin=0.0):
    return abs(pred - ref_) <= max(rel * abs(ref_), absmin)

d_end = {s: stats(end[s], 'Ftot_CO_average')[0] - P['Ftot']['F0'] for s in (0.10, 0.20)}
lin = {s: frozen['forward_predictions_MVcm'][f'{s:.2f}']['Ftot']['linear'] for s in (0.10, 0.20)}
quad = {s: frozen['forward_predictions_MVcm'][f'{s:.2f}']['Ftot']['second_order'] for s in (0.10, 0.20)}
recon_ok = ok(ref_tot, -74.5, 0.10) and abs(ref['O16_OL_A'] - 2.48) <= 0.03
lin_dft = all(ok(lin[s], d_end[s], 0.10, 1.0) for s in d_end)
quad_dft = all(ok(quad[s], d_end[s], 0.10, 1.0) for s in d_end)
lin_pub = all(ok(lin[s], PUB_D[s]['Ftot'], 0.20) for s in d_end)
k_conv = P['Ftot']['k_converged']
if not k_conv:
    verdict = 'NOT BENCHMARKABLE'
elif recon_ok and lin_dft and lin_pub:
    verdict = 'PASS'
elif lin_dft or quad_dft:
    verdict = 'PASS WITH QUALIFICATIONS'
elif not ok(lin[0.10], d_end[0.10], 0.10, 1.0):
    verdict = 'FAIL'
else:
    verdict = 'PASS WITH QUALIFICATIONS'
final = dict(verdict=verdict, classification='external published computational validation of electronic-structural response (not direct experimental validation)',
             benchmark='Wu & Boxer, JACS 138, 11890 (2016), SI Table S5, WT',
             reference=dict(pdb='5KP4 chain B', O16_OL_model_A=ref['O16_OL_A'], O16_OL_published_A=2.48, O16_OL_crystal_A=build['A']['crystal_OO_A']['O16-OL'],
                            H_network_selected=sel, F_total_MVcm=ref_tot, F_Tyr16_MVcm=ref16, F_Asp103_MVcm=ref103,
                            grid_orientation_sd_MVcm=ref_sd, published=PUB[0.0], MK_charges_e=charges,
                            reconstruction_within_prespecified_tolerance=recon_ok),
             derivative=dict(k_total_MVcm_per_A=P['Ftot']['k'], k_Tyr16=P['F16']['k'], k_Asp103=P['F103']['k'],
                             k_total_h0005=P['Ftot']['k_h0.005'], k_total_se=P['Ftot']['k_h0.01_se'], k_converged=k_conv,
                             d2F_total_MVcm_per_A2=P['Ftot']['d2F'], d2F_total_se=P['Ftot']['d2_h0.01_se']),
             forward={f'{s:.2f}': dict(ISR_linear=lin[s], ISR_second_order=quad[s], DFT_endpoint=d_end[s], published=PUB_D[s]['Ftot']) for s in d_end},
             gates=dict(linear_vs_own_DFT_within_10pct_or_1MVcm=lin_dft, second_order_vs_own_DFT=quad_dft,
                        linear_vs_published_within_20pct=lin_pub, reference_reconstruction=recon_ok),
             frozen_predictions_sha256=wb.sha(R / 'FROZEN_PREDICTIONS.json'), frozen_utc=frozen['frozen_utc'],
             endpoint_scf_utc={f'{s:.2f}': (wb.RAW / f'endpoint_{tagged(s)}.json').stat().st_mtime for s in d_end},
             primary_density_pts_per_A2=D)
(R / 'FINAL_VALIDATION.json').write_text(json.dumps(final, indent=1))
print(json.dumps(final, indent=1))

# ---------------- figure
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Helvetica', 'font.size': 8, 'axes.linewidth': 0.6, 'axes.spines.top': False,
                     'axes.spines.right': False, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'svg.fonttype': 'none', 'pdf.fonttype': 42})
C_PUB, C_LIN, C_QUAD, C_DFT = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
INK, MUTED = '#0b0b0b', '#52514e'
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1.25, 1.2, 0.9]))
# (a) field vs absolute Tyr16 O...O(probe) distance (the two references differ by 0.07 A)
a = ax[0]
d0 = ref['O16_OL_A']
fd_s = [-0.010, -0.005, 0.0, 0.005, 0.010]
fd_F = [stats(load('fd', s) if s else ref, 'Ftot_CO_average')[0] for s in fd_s]
xs = np.linspace(-0.03, 0.22, 100)
F0 = P['Ftot']['F0']
dft_s = np.array([0.0, 0.10, 0.20]); dft_F = np.array([F0] + [stats(end[s], 'Ftot_CO_average')[0] for s in (0.10, 0.20)])
q2 = np.polyfit(dft_s, dft_F, 2)
a.plot(d0 + xs, np.polyval(q2, xs), color=C_DFT, lw=0.8, ls=':', zorder=1)
a.plot(d0 + xs, F0 + kt * xs, color=C_LIN, lw=1.5, label='ISR linear, F(0) + k s')
a.plot(2.48 + np.array([0, 0.1, 0.2]), [PUB[s]['Ftot'] for s in (0.0, 0.1, 0.2)], 'o-', color=C_PUB, lw=0.8, ms=5, mec='white', mew=0.8, label='Published (Table S5)')
a.plot(d0 + dft_s, dft_F, 's', color=C_DFT, ms=5, mec=INK, mew=0.6, label='DFT, this work')
a.plot(d0 + np.array(fd_s), fd_F, '^', color=MUTED, ms=3, label='FD points for k')
a.axvline(d0, color=MUTED, lw=0.5, ls='--'); a.axvline(2.48, color=C_PUB, lw=0.5, ls='--')
a.text(2.48 + 0.004, -76.2, '2.48 Å published ref.', fontsize=5.5, color=MUTED, ha='left', va='bottom')
a.text(d0 + 0.004, -45, f'{d0:.3f} Å this ref.', fontsize=5.5, color=MUTED, ha='left', va='top')
a.set_ylim(-77, -44)
a.set_xlabel('Tyr16 O···O(probe) distance (Å)'); a.set_ylabel('Projected field F (MV/cm)')
a.set_title('a  Field along the C=O', loc='left', fontweight='bold', fontsize=8)
a.legend(frameon=False, fontsize=5.8, loc='lower right')
# (b) shifts
b = ax[1]
w = 0.19; xs_ = np.arange(2)
series = [('Published', [PUB_D[s]['Ftot'] for s in (0.1, 0.2)], C_PUB, None),
          ('ISR linear', [lin[s] for s in (0.1, 0.2)], C_LIN, None),
          ('ISR 2nd order (F″ unresolved)', [quad[s] for s in (0.1, 0.2)], C_QUAD, '////'),
          ('DFT endpoint, this work', [d_end[s] for s in (0.1, 0.2)], C_DFT, None)]
for i, (lab, vals, col, hatch) in enumerate(series):
    xx = xs_ + (i - 1.5) * (w + 0.015)
    b.bar(xx, vals, w, color=col, label=lab, edgecolor='white', linewidth=0.8, hatch=hatch)
    for x_, v in zip(xx, vals):
        b.text(x_, v + 0.25, f'{v:.1f}', ha='center', va='bottom', fontsize=5.5, color=INK)
b.set_xticks(xs_, ['s = 0.10 Å', 's = 0.20 Å']); b.set_ylabel('ΔF (MV/cm)')
b.set_title('b  Field shift', loc='left', fontweight='bold', fontsize=8)
b.legend(frameon=False, fontsize=5.8, loc='upper left')
b.set_ylim(0, 24)
# (c) inverse
c = ax[2]
sp = [0.10, 0.20]; si = [r['s_ISR_linear_A'] for r in inv]; sm = [r['s_required_by_own_DFT_endpoints_A'] for r in inv]
c.plot([0, 0.3], [0, 0.3], color=MUTED, lw=0.6, ls=':')
c.plot(sp, si, 'o', color=C_LIN, ms=5, mec='white', mew=0.8, label='Inverse ISR, ΔF/k')
c.plot(sp[:1], sm[:1], 's', color=C_DFT, ms=5, mec=INK, mew=0.6, label='Required by own DFT')
c.plot(sp[1:], sm[1:], 's', color='none', ms=5, mec=C_DFT, mew=1.0, label='  (extrapolated > 0.2 Å)')
for x_, y_, t in zip(sp, si, (8.7, 14.7)):
    c.annotate(f'{t} MV/cm', (x_, y_), textcoords='offset points', xytext=(5, -9), ha='left', fontsize=5.5, color=INK)
c.set_xlim(0, 0.3); c.set_ylim(0, 0.32)
c.annotate('0.281 Å', (0.2, sm[1]), textcoords='offset points', xytext=(-6, 0), ha='right', va='center', fontsize=5.5, color=INK)
c.set_xlabel('Published translation (Å)'); c.set_ylabel('Predicted translation (Å)')
c.set_title('c  Inverse (1-D)', loc='left', fontweight='bold', fontsize=8)
c.legend(frameon=False, fontsize=5.5, loc='lower right')
fig.tight_layout()
for ext in ('png', 'pdf', 'svg'):
    fig.savefig(R / f'WU_BOXER_TABLE_S5_COMPARISON.{ext}', dpi=300)
