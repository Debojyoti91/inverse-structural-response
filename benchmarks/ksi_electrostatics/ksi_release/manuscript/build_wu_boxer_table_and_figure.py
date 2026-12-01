"""Build the consolidated Wu-Boxer Table S5 benchmark table and figure from the released data.
Reads only files under ../validated/KSI_ISR_Wu_Boxer_Table_S5_Benchmark; writes into this folder.
Run: python build_wu_boxer_table_and_figure.py"""
import csv, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
B = HERE.parent / 'validated' / 'KSI_ISR_Wu_Boxer_Table_S5_Benchmark'
SO = B / 'second_order'
fv1 = json.loads((B / 'FINAL_VALIDATION.json').read_text())
fz1 = json.loads((B / 'FROZEN_PREDICTIONS.json').read_text())
fv2 = json.loads((SO / 'SECOND_ORDER_VALIDATION.json').read_text())
fz2 = json.loads((SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.json').read_text())
cmp2 = list(csv.DictReader(open(SO / 'LINEAR_VS_SECOND_ORDER_COMPARISON.csv')))
end1 = list(csv.DictReader(open(B / 'ENDPOINT_DFT_VALIDATION.csv')))
num = list(csv.DictReader(open(SO / 'ESP_NUMERICAL_CONVERGENCE.csv')))
inv2 = list(csv.DictReader(open(SO / 'SECOND_ORDER_INVERSE_PREDICTIONS.csv')))
inv1 = list(csv.DictReader(open(B / 'INVERSE_ISR_COMPARISON.csv')))

PUB = {0.0: (-74.5, -50.8, -23.7), 0.10: (-65.8, -41.5, -24.3), 0.20: (-59.8, -34.8, -25.0)}
PUB_D = {0.10: (8.7, 9.3, -0.6), 0.20: (14.7, 16.0, -1.3)}
C = ('Total', 'Tyr16', 'Asp103'); K = ('Ftot', 'F16', 'F103')

# published curve: exact quadratic through the three Table S5 totals (diagnostic interpolation only)
pq = np.polyfit([0, 0.1, 0.2], [PUB[s][0] for s in (0, 0.1, 0.2)], 2)
u_ref = fv1['reference']['O16_OL_model_A'] - 2.48
rows = []
add = lambda **r: rows.append(r)
ref = fv1['reference']
add(section='Reference', quantity='Tyr16 O...O(probe) distance', unit='A', published=2.48, this_work=ref['O16_OL_model_A'],
    uncertainty='', note='5KP4 chain B crystal 2.570; 1OH0 chain A 2.536; published value not traceable to either')
for c, i, k in zip(C, range(3), ('F_total_MVcm', 'F_Tyr16_MVcm', 'F_Asp103_MVcm')):
    add(section='Reference', quantity=f'Field, {c}', unit='MV/cm', published=PUB[0.0][i], this_work=ref[k],
        uncertainty=f"orientation SD {ref['grid_orientation_sd_MVcm']:.2f} (total)" if c == 'Total' else '',
        note='MK charges, density 40 pts/A^2, 5 orientations (first-order protocol)')
add(section='Reference', quantity='Published field interpolated to 2.552 A (quadratic through Table S5)', unit='MV/cm',
    published=float(np.polyval(pq, u_ref)), this_work=ref['F_total_MVcm'], uncertainty='', note='distance-matched diagnostic')
add(section='Reference', quantity='Field at s=0, 30 orientations (second-order protocol)', unit='MV/cm', published='',
    this_work=fz2['primary']['Ftot']['F0'][0], uncertainty=f"SE {fz2['primary']['Ftot']['F0'][1]:.3f}", note='reproduces first-order reference to 2.2e-5 MV/cm on shared orientations')
d1 = fv1['derivative']
add(section='Derivative', quantity='k (dF/ds), first-order protocol, h=0.010 A', unit='MV/cm/A', published='', this_work=d1['k_total_MVcm_per_A'],
    uncertainty=f"SE {d1['k_total_se']:.2f}", note='5 orientations; h=0.005 gives 82.06')
for c, k in zip(C, K):
    pk = fz2['primary'][k]
    add(section='Derivative', quantity=f'k, second-order protocol (Richardson, h=0.03/0.05), {c}', unit='MV/cm/A', published='',
        this_work=pk['k'][0], uncertainty=f"SE {pk['k'][1]:.2f}", note='30 orientations')
add(section='Derivative', quantity='Published initial slope (quadratic through Table S5)', unit='MV/cm/A', published=float(pq[1]),
    this_work='', uncertainty='', note='at 2.48 A')
add(section='Derivative', quantity='Published slope at 2.552 A (distance-matched)', unit='MV/cm/A', published=float(2 * pq[0] * u_ref + pq[1]),
    this_work=fz2['primary']['Ftot']['k'][0], uncertainty=f"SE {fz2['primary']['Ftot']['k'][1]:.2f}", note='diagnostic; published curve used for comparison only')
add(section='Curvature', quantity='k2, first-order protocol (h=0.010 A, 5 orientations)', unit='MV/cm/A^2', published='',
    this_work=d1['d2F_total_MVcm_per_A2'], uncertainty=f"SE {d1['d2F_total_se']:.0f}", note='UNRESOLVED')
for c, k in zip(C, K):
    pk = fz2['primary'][k]
    add(section='Curvature', quantity=f'k2, second-order protocol (h=0.05 A, 30 orientations), {c}', unit='MV/cm/A^2', published='',
        this_work=pk['k2'][0], uncertainty=f"SE {pk['k2'][1]:.1f}", note=f"choice {pk['k2_choice']}")
add(section='Curvature', quantity='Published curvature (quadratic through Table S5)', unit='MV/cm/A^2', published=float(2 * pq[0]),
    this_work='', uncertainty='', note='three-point estimate')
for s in (0.10, 0.20):
    for c in C:
        R = {r['prediction']: r for r in cmp2 if float(r['s_A']) == s and r['component'] == c}
        e1 = [r for r in end1 if float(r['s_A']) == s and r['component'] == c][0]
        so, lin = R['second order (k_R + k2)'], R['first-order frozen linear']
        i = C.index(c)
        add(section=f'Endpoint s={s:.2f} A', quantity=f'dF published, {c}', unit='MV/cm', published=PUB_D[s][i], this_work='', uncertainty='', note='Table S5, relative to 2.48 A reference')
        add(section=f'Endpoint s={s:.2f} A', quantity=f'dF ISR first order (frozen), {c}', unit='MV/cm', published='',
            this_work=float(lin['dF_pred_MVcm']), uncertainty=f"error vs DFT {float(lin['err_vs_DFT']):+.3f} +/- {float(lin['err_vs_DFT_se']):.3f} ({100*float(lin['rel_err_vs_DFT']):+.1f}%)", note='')
        add(section=f'Endpoint s={s:.2f} A', quantity=f'dF ISR second order (frozen), {c}', unit='MV/cm', published='',
            this_work=float(so['dF_pred_MVcm']), uncertainty=f"SE {float(so['dF_pred_se']):.3f}; error vs DFT {float(so['err_vs_DFT']):+.3f} +/- {float(so['err_vs_DFT_se']):.3f} ({100*float(so['rel_err_vs_DFT']):+.1f}%)", note='')
        add(section=f'Endpoint s={s:.2f} A', quantity=f'dF DFT endpoint, {c}', unit='MV/cm', published='',
            this_work=float(so['dF_DFT_endpoint_MVcm']), uncertainty=f"SE {float(so['dF_DFT_endpoint_se']):.3f} (30 orientations)",
            note=f"first-order protocol (5 orientations): {float(e1['dF_DFT_endpoint_MVcm']):.3f}")
Fpub = lambda u: float(np.polyval(pq, u))
add(section='Distance-matched diagnostic', quantity='Published dF over 2.552-2.652 A (interpolated, quadratic through Table S5)', unit='MV/cm',
    published=Fpub(u_ref + 0.10) - Fpub(u_ref), this_work=float([r for r in cmp2 if float(r['s_A']) == 0.10 and r['component'] == 'Total'][0]['dF_DFT_endpoint_MVcm']),
    uncertainty='', note='interpolation within the published 2.48-2.68 A range')
add(section='Distance-matched diagnostic', quantity='Published dF over 2.552-2.752 A (EXTRAPOLATED beyond 2.68 A)', unit='MV/cm',
    published=Fpub(u_ref + 0.20) - Fpub(u_ref), this_work=float([r for r in cmp2 if float(r['s_A']) == 0.20 and r['component'] == 'Total'][0]['dF_DFT_endpoint_MVcm']),
    uncertainty='', note='extrapolation 0.072 A beyond published data; indicative only')
for r1, r2 in zip(inv1, inv2):
    add(section='Inverse (1-D)', quantity=f"s for dF={r1['target_dF_MVcm']} MV/cm", unit='A', published=float(r1['published_s_A']),
        this_work=f"linear {float(r1['s_ISR_linear_A']):.4f}; second order {r2['local_branch_s_A'] or 'no real root'}",
        uncertainty=(f"second-order SE {float(r2['local_branch_se_A']):.4f}" if r2.get('local_branch_se_A') else f"discriminant {float(r2['discriminant']):.1f}; quadratic max {float(r2['max_reachable_dF_MVcm']):.2f} MV/cm"),
        note=f"own DFT requires {float(r1['s_required_by_own_DFT_endpoints_A']):.4f} A; reciprocal of forward model")
add(section='Verdict', quantity='First order (prespecified rule)', unit='', published='', this_work=fv1['verdict'], uncertainty='', note='linear error 16%/33% vs own DFT')
add(section='Verdict', quantity='Second order, literal prespecified numerical gate', unit='', published='', this_work=fv2['verdict_literal_prespecified_numerical_gate'], uncertainty='', note='integration-grid significance test failed on a 0.004% effect')
add(section='Verdict', quantity='Second order, amendment-3 equivalence gate', unit='', published='', this_work=fv2['verdict_with_amendment3_equivalence_gate'], uncertainty='', note='post hoc, written before endpoints')

def fmt(v):
    return f'{v:.4g}' if isinstance(v, float) else v
with open(HERE / 'TABLE_WU_BOXER_NUMERICAL_COMPARISON.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(HERE / 'TABLE_WU_BOXER_NUMERICAL_COMPARISON.md', 'w') as f:
    f.write('| Section | Quantity | Unit | Published | This work | Uncertainty / error | Note |\n|---|---|---|---|---|---|---|\n')
    for r in rows:
        f.write('| ' + ' | '.join(str(fmt(r[k])) for k in ('section', 'quantity', 'unit', 'published', 'this_work', 'uncertainty', 'note')) + ' |\n')

# ------------------------------------------------------------------ figure
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Helvetica', 'font.size': 7.5, 'axes.linewidth': 0.6, 'axes.spines.top': False,
                     'axes.spines.right': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42})
C_PUB, C_LIN, C_SO, C_DFT = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
INK, MUTED = '#0b0b0b', '#52514e'


def study_mean(label, key='Ftot_CO_average', dens=40):
    rec = json.loads((SO / 'raw' / f'{label}.json').read_text())
    return {r['seed']: r[key] for r in rec['rows'] if r['density'] == dens}


tags = {-0.05: 'study_sm0_050', -0.03: 'study_sm0_030', 0.0: 'study_sp0_000', 0.03: 'study_sp0_030', 0.05: 'study_sp0_050',
        0.10: 'endpoint_sp0_100', 0.20: 'endpoint_sp0_200'}
F = {s: study_mean(t) for s, t in tags.items()}
seeds = sorted(set.intersection(*[set(v) for v in F.values()]))
A = {s: np.array([F[s][k] for k in seeds]) for s in F}
dF = {s: (A[s] - A[0.0]).mean() for s in A}; dFse = {s: (A[s] - A[0.0]).std(ddof=1) / np.sqrt(len(seeds)) for s in A}
F0 = A[0.0].mean(); d0 = ref['O16_OL_model_A']
k1 = fz1['positions']['CO_average']['Ftot']['k']; kR = fz2['primary']['Ftot']['k'][0]; k2 = fz2['primary']['Ftot']['k2'][0]

fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.4))
a = ax[0, 0]
xs = np.linspace(-0.06, 0.22, 200)
a.plot(2.48 + np.array([0, .1, .2]), [PUB[s][0] for s in (0, .1, .2)], 'o-', color=C_PUB, lw=0.9, ms=4.5, mec='white', mew=0.7, label='Published (Table S5)')
a.plot(d0 + xs, F0 + k1 * xs, color=C_LIN, lw=1.4, label='ISR first order')
a.plot(d0 + xs, F0 + kR * xs + 0.5 * k2 * xs ** 2, color=C_SO, lw=1.4, ls='--', label='ISR second order')
ss = sorted(s for s in A if abs(s) <= 0.05)
a.plot([d0 + s for s in ss], [F0 + dF[s] for s in ss], '^', color=MUTED, ms=3.2, label='Derivative stencil (DFT)')
a.errorbar([d0 + 0.1, d0 + 0.2], [F0 + dF[s] for s in (0.1, 0.2)], yerr=[2 * dFse[s] for s in (0.1, 0.2)], fmt='s', color=C_DFT,
           mec=INK, mew=0.5, ms=4.5, capsize=0, label='DFT endpoint (this work)')
a.axvline(2.48, color=C_PUB, lw=0.5, ls=':'); a.axvline(d0, color=MUTED, lw=0.5, ls=':')
a.text(2.483, -76.8, 'published\nreference', fontsize=5.5, color=MUTED, va='bottom')
a.text(d0 + 0.003, -76.8, 'this\nreference', fontsize=5.5, color=MUTED, va='bottom')
a.set_xlabel('Tyr16 O···O(probe) distance (Å)'); a.set_ylabel('Projected field F (MV/cm)'); a.set_ylim(-77.5, -50)
a.set_title('a  Field response', loc='left', fontweight='bold', fontsize=8)
a.legend(frameon=False, fontsize=5.6, loc='upper left')

b = ax[0, 1]
labs = [('Published', [PUB_D[s][0] for s in (.1, .2)], C_PUB, None, None),
        ('ISR first order', [k1 * s for s in (.1, .2)], C_LIN, None, None),
        ('ISR second order', [kR * s + 0.5 * k2 * s * s for s in (.1, .2)], C_SO, '////',
         [2 * float([r for r in cmp2 if float(r['s_A']) == s and r['component'] == 'Total' and r['prediction'] == 'second order (k_R + k2)'][0]['dF_pred_se']) for s in (.1, .2)]),
        ('DFT endpoint', [dF[s] for s in (.1, .2)], C_DFT, None, [2 * dFse[s] for s in (.1, .2)])]
w = 0.19
for i, (lab, vals, col, hat, err) in enumerate(labs):
    xx = np.arange(2) + (i - 1.5) * (w + 0.015)
    b.bar(xx, vals, w, color=col, hatch=hat, edgecolor='white', lw=0.7, label=lab, yerr=err, error_kw=dict(lw=0.6, ecolor=INK))
    for x_, v, e_ in zip(xx, vals, err or [0, 0]):
        b.text(x_, v + e_ + 0.4, f'{v:.1f}', ha='center', va='bottom', fontsize=5.5, color=INK)
b.set_xticks([0, 1], ['s = 0.10 Å', 's = 0.20 Å']); b.set_ylabel('ΔF (MV/cm)'); b.set_ylim(0, 21)
b.set_title('b  Field shifts', loc='left', fontweight='bold', fontsize=8)
b.legend(frameon=False, fontsize=5.6, loc='upper left')

c = ax[1, 0]
for i, (lab, key, col, hat) in enumerate((('ISR first order', 'first-order frozen linear', C_LIN, None),
                                          ('ISR second order', 'second order (k_R + k2)', C_SO, '////'))):
    R = [[r for r in cmp2 if float(r['s_A']) == s and r['component'] == 'Total' and r['prediction'] == key][0] for s in (.1, .2)]
    vals = [100 * float(r['rel_err_vs_DFT']) for r in R]
    errs = [200 * float(r['err_vs_DFT_se']) / abs(float(r['dF_DFT_endpoint_MVcm'])) for r in R]
    xx = np.arange(2) + (i - 0.5) * 0.34
    c.bar(xx, vals, 0.31, color=col, hatch=hat, edgecolor='white', lw=0.7, label=lab, yerr=errs, error_kw=dict(lw=0.6, ecolor=INK))
    for x_, v, e in zip(xx, vals, errs):
        c.text(x_, v + e + 1 if v >= 0 else v - e - 1, f'{v:+.1f}%', ha='center', va='bottom' if v >= 0 else 'top', fontsize=5.5, color=INK)
c.axhspan(-10, 10, color=MUTED, alpha=0.08, lw=0); c.axhline(0, color=MUTED, lw=0.5)
c.text(-0.45, -9.3, '±10% acceptance', fontsize=5.5, color=MUTED, va='bottom')
c.set_xticks([0, 1], ['s = 0.10 Å', 's = 0.20 Å']); c.set_ylabel('Error vs own DFT endpoint (%), ±2 SE'); c.set_ylim(-16, 46)
c.set_title('c  Truncation error', loc='left', fontweight='bold', fontsize=8)
c.legend(frameon=False, fontsize=5.6, loc='upper left')

d = ax[1, 1]
oc = [r for r in num if r['check'] == 'orientation_count' and r['component'] == 'Ftot']
n = [int(r['n_orientations']) for r in oc]; m = [float(r['k2_05_mean']) for r in oc]; e = [2 * float(r['k2_05_se']) for r in oc]
d.errorbar(n, m, yerr=e, fmt='o-', color=C_SO, ms=3.5, lw=0.9, capsize=0, label='density 40, h = 0.05 Å')
dn = [r for r in num if r['check'] == 'density' and r['component'] == 'Ftot']
for r, off in zip(dn, (-2.0, 0, 2.0)):
    if int(r['density']) != 40:
        d.errorbar([int(r['n_orientations']) + off], [float(r['k2_05_mean'])], yerr=[2 * float(r['k2_05_se'])], fmt='D', color=MUTED,
                   mfc='white', ms=3.5, capsize=0)
        left = int(r['density']) < 40
        d.annotate(f"density {r['density']}", (int(r['n_orientations']) + off, float(r['k2_05_mean'])), textcoords='offset points',
                   xytext=(-5, 0) if left else (5, 0), ha='right' if left else 'left', fontsize=5.5, color=MUTED, va='center')
d.axhline(0, color=MUTED, lw=0.5)
d.text(31, 20, f"first-order protocol: +{d1['d2F_total_MVcm_per_A2']:.0f} ± {d1['d2F_total_se']:.0f}\n(h = 0.01 Å, 5 orientations; unresolved)",
       fontsize=5.5, color=INK, ha='right', va='bottom')
d.set_xlabel('Matched grid orientations'); d.set_ylabel('k₂ (MV/cm/Å²), ±2 SE'); d.set_xlim(0, 33); d.set_ylim(-400, 80)
d.set_title('d  Curvature convergence', loc='left', fontweight='bold', fontsize=8)
d.legend(frameon=False, fontsize=5.6, loc='lower left')
fig.tight_layout()
for ext in ('pdf', 'svg', 'png'):
    fig.savefig(HERE / f'Figure_WuBoxer_TableS5_Benchmark.{ext}', dpi=300)
print('written', len(rows), 'table rows')
