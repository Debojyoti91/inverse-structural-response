"""Compare frozen second-order predictions with endpoint DFT (second-order protocol),
apply the original acceptance rule unchanged, write tables, JSON and figure."""
import csv, json, hashlib
from pathlib import Path
import numpy as np

SO = Path(__file__).resolve().parents[1]
RAW = SO / 'raw'; BENCH = SO.parent
fz_path = SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.json'
assert hashlib.sha256(fz_path.read_bytes()).hexdigest() == (SO / 'SECOND_ORDER_FROZEN_PREDICTIONS.sha256').read_text().split()[0]
fz = json.loads(fz_path.read_text())
first_final = json.loads((BENCH / 'FINAL_VALIDATION.json').read_text())
COMP = ('Ftot', 'F16', 'F103'); NAME = dict(Ftot='Total', F16='Tyr16', F103='Asp103')
PUB_D = {0.10: dict(F16=9.3, F103=-0.6, Ftot=8.7), 0.20: dict(F16=16.0, F103=-1.3, Ftot=14.7)}
PUB_F0 = dict(F16=-50.8, F103=-23.7, Ftot=-74.5)


def tag(s):
    return f's{s:+.3f}'.replace('+', 'p').replace('-', 'm').replace('.', '_')


def per_seed(mode, s, key, dens=40):
    rec = json.loads((RAW / f'{mode}_{tag(s)}.json').read_text())
    d = {r['seed']: r[key] for r in rec['rows'] if r['density'] == dens}
    return d, rec


def ms(x):
    x = np.asarray(x, float)
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


def ok(pred, ref, rel=0.10, absmin=1.0):
    return abs(pred - ref) <= max(rel * abs(ref), absmin)


# ---------------- per-orientation derivative arrays (recomputed from the frozen inputs)
S = (-0.05, -0.03, 0.0, 0.03, 0.05)
deriv = {}
for c in COMP:
    F = {s: per_seed('study', s, f'{c}_CO_average')[0] for s in S}
    seeds = sorted(set.intersection(*[set(F[s]) for s in S]))  # orientations common to the stencil (amendment 1)
    A = {s: np.array([F[s][k] for k in seeds]) for s in S}
    D3, D5 = (A[0.03] - A[-0.03]) / 0.06, (A[0.05] - A[-0.05]) / 0.10
    kR = (0.05 ** 2 * D3 - 0.03 ** 2 * D5) / (0.05 ** 2 - 0.03 ** 2)
    K3 = (A[0.03] - 2 * A[0.0] + A[-0.03]) / 0.03 ** 2; K5 = (A[0.05] - 2 * A[0.0] + A[-0.05]) / 0.05 ** 2
    k2R = (0.05 ** 2 * K3 - 0.03 ** 2 * K5) / (0.05 ** 2 - 0.03 ** 2)
    k2 = K5 if fz['primary'][c]['k2_choice'] == 'k2_05' else k2R
    deriv[c] = dict(seeds=seeds, F0=A[0.0], k=kR, k2=k2, k_first=fz['first_order_k'][c])
    assert abs(ms(kR)[0] - fz['primary'][c]['k'][0]) < 1e-9 and abs(ms(k2)[0] - fz['primary'][c]['k2'][0]) < 1e-9

# ---------------- endpoints (second-order protocol; same orientations as the reference)
rows, end, val = [], {}, {}
for s in (0.10, 0.20):
    for c in COMP:
        Fe, rec = per_seed('endpoint', s, f'{c}_CO_average')
        sd = deriv[c]['seeds']
        dF = np.array([Fe[k] for k in sd]) - deriv[c]['F0']
        end[(s, c)] = dF
        first_end = [r for r in csv.DictReader(open(BENCH / 'ENDPOINT_DFT_VALIDATION.csv'))
                     if float(r['s_A']) == s and r['component'] == NAME[c]][0]
        preds = {
            'first-order frozen linear': (np.full(len(sd), fz['forward'][f'{c}_{s:.2f}']['dF1_first_order_frozen']), None),
            'linear (second-order protocol k)': (deriv[c]['k'] * s, None),
            'second order (k_R + k2)': (deriv[c]['k'] * s + 0.5 * deriv[c]['k2'] * s * s, None),
            'second order (first-order k + k2)': (deriv[c]['k_first'] * s + 0.5 * deriv[c]['k2'] * s * s, None)}
        dft_m, dft_se = ms(dF)
        for lab, (p, _) in preds.items():
            pm, pse = ms(p) if np.ptp(p) > 0 else (float(p[0]), 0.0)
            err = p - dF  # orientation-paired error
            em, ese = ms(err)
            if lab == 'first-order frozen linear':
                ese = float(np.hypot(dft_se, first_final['derivative']['k_total_se'] * s if c == 'Ftot' else 0.0))
            pub = PUB_D[s][c]
            rows.append(dict(s_A=s, component=NAME[c], prediction=lab, dF_pred_MVcm=pm, dF_pred_se=pse,
                             dF_DFT_endpoint_MVcm=dft_m, dF_DFT_endpoint_se=dft_se,
                             dF_DFT_first_order_protocol_MVcm=float(first_end['dF_DFT_endpoint_MVcm']),
                             dF_published_MVcm=pub, err_vs_DFT=em, err_vs_DFT_se=ese,
                             rel_err_vs_DFT=em / abs(dft_m), z_vs_DFT=em / ese if ese > 0 else None,
                             err_vs_published=pm - pub, rel_err_vs_published=(pm - pub) / abs(pub),
                             reference_error_DFT_minus_published=dft_m - pub, truncation_error_pred_minus_DFT=em,
                             within_10pct_or_1MVcm_of_DFT=ok(pm, dft_m), within_20pct_of_published=ok(pm, pub, 0.20, 0.0)))
        val[(s, c)] = dict(dft=(dft_m, dft_se), endpoint_O16_OL_A=rec['O16_OL_A'], scf=rec['scf'])
with open(SO / 'LINEAR_VS_SECOND_ORDER_COMPARISON.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# ---------------- aggregate statistics (total field, s = 0.10, 0.20)
agg = {}
for lab in sorted({r['prediction'] for r in rows}):
    for c in COMP:
        R = [r for r in rows if r['prediction'] == lab and r['component'] == NAME[c]]
        e = np.array([r['err_vs_DFT'] for r in R]); ep = np.array([r['err_vs_published'] for r in R])
        agg[f'{lab} | {NAME[c]}'] = dict(MAE_vs_DFT=float(np.abs(e).mean()), RMSE_vs_DFT=float(np.sqrt((e ** 2).mean())),
                                         MAE_vs_published=float(np.abs(ep).mean()), RMSE_vs_published=float(np.sqrt((ep ** 2).mean())),
                                         max_rel_err_vs_DFT=float(max(abs(r['rel_err_vs_DFT']) for r in R)))

# ---------------- verdict: original rule, unchanged (../PRESPECIFIED_PROTOCOL.json)
get = lambda lab, s: [r for r in rows if r['prediction'] == lab and r['component'] == 'Total' and r['s_A'] == s][0]
recon_ok = first_final['gates']['reference_reconstruction']
so_lab, lin_lab = 'second order (k_R + k2)', 'linear (second-order protocol k)'
so_dft = all(get(so_lab, s)['within_10pct_or_1MVcm_of_DFT'] for s in (0.10, 0.20))
lin_dft = all(get(lin_lab, s)['within_10pct_or_1MVcm_of_DFT'] for s in (0.10, 0.20))
so_pub = all(get(so_lab, s)['within_20pct_of_published'] for s in (0.10, 0.20))
numerics_literal = fz['numerically_validated']
# amendment 3 (endpoint-blind, written before endpoints): equivalence form of the integration-grid gate
l5 = fz['checks']['level5_Ftot']; se_k2 = fz['primary']['Ftot']['k2'][1]; se_k = fz['primary']['Ftot']['k'][1]
grid_equiv = (abs(l5['paired_k2_diff'][0]) + 2 * l5['paired_k2_diff'][1] <= se_k2) and \
             (abs(l5['paired_D_diff'][0]) + 2 * l5['paired_D_diff'][1] <= se_k)
acc = fz['numerical_acceptance']
numerics_amended = acc['k2_precision'] and acc['density_convergence'] and grid_equiv


def rule(numerics):
    """Original first-order verdict rule (../PRESPECIFIED_PROTOCOL.json), unchanged."""
    if not numerics:
        return 'NOT BENCHMARKABLE'
    if recon_ok and (so_dft or lin_dft) and so_pub:
        return 'PASS'
    if so_dft or lin_dft:
        return 'PASS WITH QUALIFICATIONS'
    if not ok(get(so_lab, 0.10)['dF_pred_MVcm'], get(so_lab, 0.10)['dF_DFT_endpoint_MVcm']):
        return 'FAIL'
    return 'PASS WITH QUALIFICATIONS'


verdict_literal, verdict_amended = rule(numerics_literal), rule(numerics_amended)
verdict = verdict_amended
numerics = numerics_amended

inv = list(csv.DictReader(open(SO / 'SECOND_ORDER_INVERSE_PREDICTIONS.csv')))
# own-DFT displacement needed for each target (quadratic through own DFT at 0, 0.10, 0.20; diagnostic)
own = []
for tgt in (8.7, 14.7):
    y = [0.0, val[(0.10, 'Ftot')]['dft'][0], val[(0.20, 'Ftot')]['dft'][0]]
    a2, a1, a0 = np.polyfit([0, 0.1, 0.2], y, 2)
    r = np.roots([a2, a1, -tgt]); r = r[np.isreal(r)].real
    own.append(float(r[np.argmin(abs(r - tgt / a1))]) if len(r) else None)
out = dict(verdict=verdict, verdict_literal_prespecified_numerical_gate=verdict_literal,
           verdict_with_amendment3_equivalence_gate=verdict_amended, integration_grid_equivalence=grid_equiv,
           scope='second-order extension of the Wu-Boxer Table S5 WT benchmark; first-order verdict (FAIL) unchanged',
           classification='external published computational validation of electronic-structural response (not experimental validation)',
           numerical_acceptance=fz['numerical_acceptance'], numerically_validated_literal=numerics_literal,
           numerically_validated_amendment3=numerics_amended,
           derivatives={c: dict(k=fz['primary'][c]['k'], k2=fz['primary'][c]['k2'], k2_choice=fz['primary'][c]['k2_choice'],
                                k_first_order=fz['first_order_k'][c]) for c in COMP},
           endpoints={f'{s:.2f}': {NAME[c]: val[(s, c)]['dft'] for c in COMP} for s in (0.10, 0.20)},
           gates=dict(second_order_vs_own_DFT=so_dft, linear_new_k_vs_own_DFT=lin_dft, second_order_vs_published_20pct=so_pub,
                      reference_reconstruction=recon_ok),
           aggregate=agg, inverse=inv, own_DFT_required_s_A=dict(zip(('8.7', '14.7'), own)),
           frozen_predictions_sha256=hashlib.sha256(fz_path.read_bytes()).hexdigest(), frozen_utc=fz['frozen_utc'])
(SO / 'SECOND_ORDER_VALIDATION.json').write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: out[k] for k in ('verdict', 'gates', 'derivatives', 'endpoints', 'own_DFT_required_s_A')}, indent=1, default=float))
for r in rows:
    if r['component'] == 'Total':
        print(r['s_A'], f"{r['prediction']:38s} pred {r['dF_pred_MVcm']:7.3f}±{r['dF_pred_se']:.3f}  DFT {r['dF_DFT_endpoint_MVcm']:7.3f}±{r['dF_DFT_endpoint_se']:.3f}  err {r['err_vs_DFT']:+.3f}±{r['err_vs_DFT_se']:.3f} ({100*r['rel_err_vs_DFT']:+.1f}%)  vs pub {r['err_vs_published']:+.3f}")

# ---------------- figure
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Helvetica', 'font.size': 8, 'axes.linewidth': 0.6, 'axes.spines.top': False,
                     'axes.spines.right': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42})
C_PUB, C_LIN, C_SO, C_DFT = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
INK, MUTED = '#0b0b0b', '#52514e'
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1.25, 1.05, 1.0]))
d = deriv['Ftot']; km, k2m = ms(d['k'])[0], ms(d['k2'])[0]
xs = np.linspace(0, 0.22, 120)
band = np.array([d['k'][i] * xs + 0.5 * d['k2'][i] * xs ** 2 for i in range(len(d['k']))])
se_band = band.std(axis=0, ddof=1) / np.sqrt(len(d['k']))
a = ax[0]
a.fill_between(xs, km * xs + 0.5 * k2m * xs ** 2 - 2 * se_band, km * xs + 0.5 * k2m * xs ** 2 + 2 * se_band, color=C_SO, alpha=0.18, lw=0)
a.plot(xs, d['k_first'] * xs, color=C_LIN, lw=1.5, label='ISR 1st order (frozen)')
a.plot(xs, km * xs + 0.5 * k2m * xs ** 2, color=C_SO, lw=1.5, ls='--', label='ISR 2nd order (±2 SE)')
st = [ms(np.array([per_seed('study', s, 'Ftot_CO_average')[0][k] for k in d['seeds']]) - d['F0'])[0] for s in (0.03, 0.05)]
a.plot([0.03, 0.05], st, '^', color=MUTED, ms=3.5, label=r'stencil points ($k$, $k_2$)')
a.errorbar([0.10, 0.20], [val[(s, 'Ftot')]['dft'][0] for s in (0.1, 0.2)], yerr=[2 * val[(s, 'Ftot')]['dft'][1] for s in (0.1, 0.2)],
           fmt='s', color=C_DFT, mec=INK, mew=0.6, ms=5, capsize=0, label='DFT endpoint, this work')
a.plot([0.10, 0.20], [PUB_D[s]['Ftot'] for s in (0.1, 0.2)], 'o', mfc='none', mec=C_PUB, mew=1.0, ms=5, label='Published (2.48 Å ref.)')
a.set_xlabel('Tyr16 translation s (Å)'); a.set_ylabel('ΔF relative to own reference (MV/cm)')
a.set_title('a  Field response', loc='left', fontweight='bold', fontsize=8)
a.legend(frameon=False, fontsize=5.6, loc='upper left')
b = ax[1]
labs = [('first-order frozen linear', 'ISR 1st order', C_LIN, None), ('second order (k_R + k2)', 'ISR 2nd order', C_SO, '////')]
w = 0.32
for i, (lab, txt, col, hat) in enumerate(labs):
    vals = [100 * get(lab, s)['rel_err_vs_DFT'] for s in (0.10, 0.20)]
    errs = [200 * get(lab, s)['err_vs_DFT_se'] / abs(get(lab, s)['dF_DFT_endpoint_MVcm']) for s in (0.10, 0.20)]
    xx = np.arange(2) + (i - 0.5) * (w + 0.03)
    b.bar(xx, vals, w, color=col, hatch=hat, edgecolor='white', lw=0.8, label=txt, yerr=errs, error_kw=dict(lw=0.7, ecolor=INK))
    for x_, v, e_ in zip(xx, vals, errs):
        b.text(x_, v + e_ + 1.0 if v >= 0 else v - e_ - 1.0, f'{v:+.1f}%', ha='center', va='bottom' if v >= 0 else 'top', fontsize=5.5, color=INK)
b.axhspan(-10, 10, color=MUTED, alpha=0.08, lw=0); b.axhline(0, color=MUTED, lw=0.6)
b.text(-0.45, -9.0, '±10% criterion', fontsize=5.5, color=MUTED, ha='left', va='bottom')
b.set_xticks([0, 1], ['s = 0.10 Å', 's = 0.20 Å']); b.set_ylabel('Error vs own DFT endpoint (%), ±2 SE'); b.set_ylim(-16, 46)
b.set_title('b  Truncation error', loc='left', fontweight='bold', fontsize=8)
b.legend(frameon=False, fontsize=5.6, loc='upper left')
c = ax[2]
ys = np.linspace(0, 0.3, 200)
c.plot(ys, km * ys + 0.5 * k2m * ys ** 2, color=C_SO, lw=1.5, ls='--', label=r'$\Delta F_2(s)$')
c.plot(ys, d['k_first'] * ys, color=C_LIN, lw=1.2, label=r'$\Delta F_1(s)$')
for r_, tgt in zip(inv, (8.7, 14.7)):
    if r_.get('local_branch_s_A'):
        sl = float(r_['local_branch_s_A'])
        c.plot([sl], [tgt], 'o', color=C_SO, ms=5, mec='white', mew=0.8)
        c.annotate(f's = {sl:.3f} Å', (sl, tgt), textcoords='offset points', xytext=(5, -9), fontsize=5.5, color=INK)
    c.axhline(tgt, color=MUTED, lw=0.5, ls=':')
    if not r_.get('local_branch_s_A'):
        c.annotate(f'{tgt} MV/cm: no real root\n(quadratic max {float(r_["max_reachable_dF_MVcm"]):.2f})', (0.005, tgt), textcoords='offset points', xytext=(0, 3), fontsize=5.5, color=INK)
    c.plot([float(r_['published_s_A'])], [tgt], 'o', mfc='none', mec=C_PUB, mew=1.0, ms=5)
c.set_xlim(0, 0.3); c.set_xlabel('Tyr16 translation s (Å)'); c.set_ylabel('Target ΔF (MV/cm)')
c.set_title('c  Inverse (1-D, reciprocal)', loc='left', fontweight='bold', fontsize=8)
c.legend(frameon=False, fontsize=5.6, loc='lower right')
fig.tight_layout()
for ext in ('png', 'pdf', 'svg'):
    fig.savefig(SO / f'SECOND_ORDER_COMPARISON.{ext}', dpi=300)
