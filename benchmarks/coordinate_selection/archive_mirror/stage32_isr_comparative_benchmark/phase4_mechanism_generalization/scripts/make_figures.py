"""Phase IV exploratory figures from archived/derived data only (PDF + 400-dpi PNG + source CSV)."""
import csv
import json
import os
from pathlib import Path

P4 = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(P4 / 'scripts' / '.mplcache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

FIG, DATA = P4 / 'figures', P4 / 'data'
EV_PER_KCAL = 27.211386245988 / 627.509474
COL = {'ISR': '#2a78d6', 'GRADIENT': '#eb6834', 'CHEMISTRY': '#1baf7a', 'CONTROL': '#8a8984'}
MARK = {'ISR': 'o', 'GRADIENT': 's', 'CHEMISTRY': '^', 'CONTROL': 'D'}
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.labelsize': 8.5, 'axes.titlesize': 9, 'axes.titleweight': 'bold',
                     'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42, 'legend.frameon': False})


def rd(p):
    return list(csv.DictReader(Path(p).open()))


def wr(name, rows):
    with (FIG / name).open('w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=list(dict.fromkeys(k for r in rows for k in r))); w.writeheader(); w.writerows(rows)


def save(fig, name):
    fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight'); fig.savefig(FIG / f'{name}.png', bbox_inches='tight', dpi=400); plt.close(fig)


def grid(ax, which='both'):
    ax.grid(axis=which, color=GRID, lw=0.6); ax.set_axisbelow(True)


def title(ax, letter, text):
    ax.set_title(f'{letter}   {text}', loc='left')


def main():
    FIG.mkdir(exist_ok=True)
    resp = rd(P4 / 'ACROLEIN_RESPONSE_DATA.csv') + rd(P4 / 'VINYLACETYLENE_RESPONSE_DATA.csv')
    # ---- Figure P4-1: curvature = rho x strain decomposition
    src = []
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), layout='constrained', sharey=True)
    for ax, mol, letter in zip(axes, ('acrolein', 'vinylacetylene'), 'ab'):
        for rho in (0.01, 0.03, 0.1, 0.3):
            e = np.logspace(0, 2, 20)
            ax.plot(e, rho * e, color=GRID, lw=0.8, zorder=1)
            ax.text(100, rho * 100, f'|ρ|={rho}', fontsize=6, color=INK2, va='bottom', ha='right')
        ax.axhline(2.0, color=INK, lw=0.8, ls='--'); ax.text(1.05, 2.15, '2 meV tolerance', fontsize=6.3, color=INK2)
        for r in resp:
            if r['molecule'] != mol: continue
            E = float(r['harmonic_E_at_actual_endpoint_kcal']) * EV_PER_KCAL * 1000
            b = abs(float(r['chord_quadratic_b_eV'])) * 1000
            ax.scatter(E, b, marker=MARK[r['role']], color=COL[r['role']], s=32, zorder=3)
            if float(r['target_eV']) > 0:
                ax.annotate(r['actuator'], (E, b), xytext=(4, 3), textcoords='offset points', fontsize=6.5, color=INK2)
            src.append({'figure': 'P4-1', 'molecule': mol, 'actuator': r['actuator'], 'role': r['role'], 'target_eV': r['target_eV'],
                        'harmonic_strain_meV': E, 'abs_chord_quadratic_meV': b, 'rho': r['curvature_to_strain_ratio_rho']})
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1, 120); ax.set_ylim(5e-3, 40)
        ax.set_xlabel('Harmonic strain at realized geometry (meV)')
        title(ax, letter, mol.capitalize())
        grid(ax)
    axes[0].set_ylabel('|Second-order IP term| (meV)')
    h = [plt.Line2D([], [], marker=MARK[k], color=COL[k], lw=0, label=n) for k, n in (('ISR', 'ISR'), ('GRADIENT', 'Gradient'), ('CHEMISTRY', 'Chemistry'), ('CONTROL', 'Control'))]
    fig.legend(handles=h, loc='outside lower center', ncol=4, fontsize=7)
    wr('FIGURE_P4_1_SOURCE_DATA.csv', src); save(fig, 'FIGURE_P4_1_CURVATURE_VS_STRAIN')

    # ---- Figure P4-2: agreement of independent curvature estimates
    src = []
    fig, ax = plt.subplots(figsize=(7.2, 2.9), layout='constrained')
    fams = []
    for r in resp:
        key = (r['molecule'], r['actuator'])
        if key in [f[:2] for f in fams]: continue
        fams.append((r['molecule'], r['actuator'], r['role']))
    ests = [('pair_electronic_residual_even_eV', '½(r₊+r₋) endpoints', 'o'), ('pair_4x_half_residual_even_eV', '4×½(r₊+r₋) half-points', 's'),
            ('pair_fit_b_quadratic_eV', '4-point line fit b', '^'), ('chord_quadratic_b_eV', 'per-sign chord b (±)', 'x')]
    for k, (mol, act, role) in enumerate(fams):
        rows = [r for r in resp if r['molecule'] == mol and r['actuator'] == act]
        for j, (col, lab, mk) in enumerate(ests):
            vals = [float(r[col]) * 1000 for r in rows] if col == 'chord_quadratic_b_eV' else [float(rows[0][col]) * 1000]
            for v in vals:
                ax.scatter(k + (j - 1.5) * 0.12, v, marker=mk, color=COL[role], s=22, zorder=3, linewidths=1)
                src.append({'figure': 'P4-2', 'molecule': mol, 'actuator': act, 'estimator': lab, 'value_meV': v})
    ax.axhspan(-2, 2, color='#e8efe6', lw=0, zorder=0); ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xticks(range(len(fams)), [f"{'A' if m == 'acrolein' else 'V'} {a}" for m, a, _ in fams], fontsize=7)
    ax.set_ylabel('Electronic second-order term (meV)')
    title(ax, '', 'Four independent curvature estimates per actuator family (electronic residual ΔIP − Jᵀq)')
    ax.legend(handles=[plt.Line2D([], [], marker=m, color=INK2, lw=0, label=l) for _, l, m in ests], fontsize=6.5, loc='lower right', ncol=2)
    grid(ax, 'y'); wr('FIGURE_P4_2_SOURCE_DATA.csv', src); save(fig, 'FIGURE_P4_2_CURVATURE_ESTIMATOR_AGREEMENT')

    # ---- Figure P4-3: mode composition of the two acrolein actuators
    src = []
    mode = rd(DATA / 'MODE_COMPOSITION.csv')
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), layout='constrained', sharey=True)
    for ax, mol, acts, letter in ((axes[0], 'acrolein', (('C1···C3', 'ISR'), ('C2–C3', 'GRADIENT')), 'a'), (axes[1], 'vinylacetylene', (('C1=C2', 'ISR'), ('C2–C3', 'GRADIENT')), 'b')):
        for off, (act, role) in zip((-0.2, 0.2), acts):
            rows = [r for r in mode if r['molecule'] == mol and r['actuator'] == act and float(r['target_eV']) > 0]
            x = np.arange(len(rows))
            ax.bar(x + off, [float(r['energy_fraction_pred']) for r in rows], width=0.38, color=COL[role], label=f'{act} ({"ISR" if role == "ISR" else "gradient"})', zorder=2)
            for r in rows:
                src.append({'figure': 'P4-3', 'molecule': mol, 'actuator': act, 'mode': r['mode'], 'frequency_cm1': r['frequency_cm1'], 'energy_fraction_pred': r['energy_fraction_pred'], 'IP_fraction_pred': r['IP_fraction_pred']})
        rows = [r for r in mode if r['molecule'] == mol and r['actuator'] == acts[0][0] and float(r['target_eV']) > 0]
        ax.set_xticks(range(len(rows)), [str(round(float(r['frequency_cm1']))) for r in rows], rotation=90, fontsize=5.8)
        ax.set_xlabel('Normal mode frequency (cm⁻¹)'); title(ax, letter, mol.capitalize()); ax.legend(fontsize=6.5); grid(ax, 'y')
    axes[0].set_ylabel('Share of predicted harmonic strain energy')
    wr('FIGURE_P4_3_SOURCE_DATA.csv', src); save(fig, 'FIGURE_P4_3_MODE_COMPOSITION')

    # ---- Figure P4-4: retrospective radical survey (model level)
    src = []
    sel = rd(DATA / 'W_SURVEY_SELECTIONS.csv')
    fig, (a, c) = plt.subplots(1, 2, figsize=(7.2, 3.0), layout='constrained')
    u = 'A_all_atom_bonded'
    pts = [r for r in sel if r['universe'] == u and int(r['n_competitive']) >= 2 and float(r['competitive_E_range_ratio']) > 1.01]
    for r in pts:
        ok = r['ISR_is_min_abs_t2_in_competitive'] == 'True'
        a.scatter(float(r['competitive_E_range_ratio']), float(r['competitive_abs_rho_range_ratio']), color=COL['ISR'] if ok else 'white', edgecolors=COL['ISR'], s=30, zorder=3)
        a.annotate(r['radical'].replace('_', ' ')[:16], (float(r['competitive_E_range_ratio']), float(r['competitive_abs_rho_range_ratio'])), xytext=(3, 2), textcoords='offset points', fontsize=5.8, color=INK2)
        src.append({'figure': 'P4-4a', 'radical': r['radical'], 'universe': u, 'competitive_E_range_ratio': r['competitive_E_range_ratio'], 'competitive_abs_rho_range_ratio': r['competitive_abs_rho_range_ratio'], 'ISR_is_min_abs_t2': r['ISR_is_min_abs_t2_in_competitive']})
    for label, Er, Rr in (('acrolein (QM)', 0.0, 0.0),):
        pass
    acro = [r for r in resp if r['molecule'] == 'acrolein' and r['actuator'] in ('C1···C3', 'C2–C3')]
    Ea = [float(r['harmonic_E_at_actual_endpoint_kcal']) for r in acro]; Ra = [abs(float(r['curvature_to_strain_ratio_rho'])) for r in acro]
    a.scatter(max(Ea) / min(Ea), max(Ra) / min(Ra), marker='*', s=90, color=COL['GRADIENT'], zorder=4)
    a.annotate('acrolein ISR vs gradient (QM, IP)', (max(Ea) / min(Ea), max(Ra) / min(Ra)), xytext=(4, -10), textcoords='offset points', fontsize=6.3, color=INK)
    src.append({'figure': 'P4-4a', 'radical': 'acrolein_QM_IP', 'competitive_E_range_ratio': max(Ea) / min(Ea), 'competitive_abs_rho_range_ratio': max(Ra) / min(Ra)})
    a.plot([1, 2.2], [1, 2.2], color=INK2, lw=0.7, ls=':')
    a.set_yscale('log'); a.set(xlim=(1, 2.2), xlabel='Strain range among competitive candidates (max/min)', ylabel='|ρ| range (max/min)')
    title(a, 'a', 'Competitive actuators'); grid(a)
    vals = [(r['radical'], float(r['spearman_abs_rho_vs_retention_all_feasible'])) for r in sel if r['universe'] == u and int(r['n_distinct_retention']) >= 3]
    vals.sort(key=lambda t: t[1])
    c.barh(range(len(vals)), [v for _, v in vals], color=[COL['ISR'] if v < 0 else '#bdbcb6' for _, v in vals], height=0.7, zorder=2)
    c.set_yticks(range(len(vals)), [n.replace('_', ' ')[:18] for n, _ in vals], fontsize=6)
    for n, v in vals:
        src.append({'figure': 'P4-4b', 'radical': n, 'spearman_abs_rho_vs_retention': v})
    c.axvline(-0.8, color=COL['GRADIENT'], lw=1.2, ls='--'); c.text(-0.78, len(vals) - 0.6, 'Stage 32 (QM IP):\n−0.8 in both molecules', fontsize=6, color=INK)
    c.axvline(0, color=INK2, lw=0.6)
    c.set(xlim=(-1.05, 1.05), xlabel='Spearman(|ρ|, retention) within radical')
    title(c, 'b', 'Retention vs |ρ|'); grid(c, 'x')
    wr('FIGURE_P4_4_SOURCE_DATA.csv', src); save(fig, 'FIGURE_P4_4_RETROSPECTIVE_RADICAL_SURVEY')
    print('ok')


if __name__ == '__main__':
    main()
