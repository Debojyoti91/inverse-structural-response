"""Stage-32 finalization figures (PDF + 400-dpi PNG) with one source CSV each.

Reads only finalization tables produced by analyze_results.py. No QM, no new values.
Run with the archived interpreter from the project root.
"""
import csv
import json
import os
from pathlib import Path

FIN = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(FIN / 'scripts' / '.mplcache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

FIG = FIN / 'figures'
DATA = FIN / 'data'
COL = {'ISR': '#2a78d6', 'GRADIENT': '#eb6834', 'CHEMISTRY': '#1baf7a', 'CONTROL': '#8a8984'}
MARK = {'ISR': 'o', 'GRADIENT': 's', 'CHEMISTRY': '^', 'CONTROL': 'D'}
NAME = {'ISR': 'ISR / compliance', 'GRADIENT': 'Normalized gradient', 'CHEMISTRY': 'Chemistry heuristic', 'CONTROL': 'Control'}
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
ROLES = ['ISR', 'GRADIENT', 'CHEMISTRY', 'CONTROL']
MOL = {'acrolein': 'Acrolein', 'vinylacetylene': 'Vinylacetylene'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.labelsize': 8.5, 'axes.titlesize': 9,
                     'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'axes.titleweight': 'bold', 'legend.frameon': False, 'lines.linewidth': 1.5})


def read(path):
    return list(csv.DictReader(Path(path).open()))


def write(name, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with (FIG / name).open('w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields); w.writeheader(); w.writerows(rows)


def save(fig, name):
    fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight')
    fig.savefig(FIG / f'{name}.png', bbox_inches='tight', dpi=400)
    plt.close(fig)


def grid(ax, axis='y'):
    ax.grid(axis=axis, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)


def panel(ax, letter):
    ax.set_title(f'{letter}   ' + ax.get_title(), loc='left')
    ax.set_title('')


def b(x):
    return x == 'True'


def main():
    FIG.mkdir(exist_ok=True)
    rows = read(FIN / 'COMPLETE_QM_RESULTS.csv')
    cand = [r for r in rows if r['kind'] == 'candidate']
    pairs = read(FIN / 'PRIMARY_PAIRED_COMPARISON.csv')
    energy = read(FIN / 'ENERGY_COMPARISON.csv')
    mech = read(DATA / 'EXPLORATORY_MECHANISM_DECOMPOSITION.csv')
    tol = read(DATA / 'EXPLORATORY_TOLERANCE_SENSITIVITY.csv')
    reps = read(DATA / 'REPLICA_COMPARISON.csv')
    summary = json.loads((DATA / 'ANALYSIS_SUMMARY.json').read_text())
    offs = {'ISR': -0.27, 'GRADIENT': -0.09, 'CHEMISTRY': 0.09, 'CONTROL': 0.27}

    # ---------------- Figure 1: signed target error, all 16 candidates
    src = []
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True, layout='constrained')
    for ax, mol in zip(axes, MOL):
        ax.axhspan(-2, 2, color='#e8efe6', zorder=0, lw=0)
        ax.axhline(0, color=INK2, lw=0.6)
        for r in cand:
            if r['molecule'] != mol:
                continue
            x = (0 if r['target_sign'] == '-' else 1) + offs[r['role']]
            y = 1000 * float(r['signed_target_error_eV'])
            ok = b(r['primary_success'])
            ax.scatter(x, y, s=34, marker=MARK[r['role']], zorder=3, linewidths=1.3,
                       facecolors=COL[r['role']] if ok else 'white', edgecolors=COL[r['role']])
            src.append({'figure': 'F1', 'molecule': mol, 'target_eV': r['requested_delta_IP_eV'], 'actuator': r['actuator'],
                        'role': r['role'], 'selected_by': r['selected_by'], 'signed_target_error_meV': y,
                        'absolute_target_error_meV': abs(y), 'primary_success': r['primary_success'],
                        'failure_reason': r['failure_reason'], 'unit_id': r['unit_id']})
            if not ok or mol == 'acrolein':
                ax.annotate(r['actuator'], (x, y), xytext=(4, -2 if y < -3 else 3), textcoords='offset points',
                            fontsize=6.5, color=INK2)
        ax.set(title=MOL[mol], xticks=[0, 1], xticklabels=['Target −25 meV', 'Target +25 meV'], xlim=(-0.5, 1.5))
        grid(ax)
    axes[0].set_ylabel('Signed IP target error, ΔIP − target (meV)')
    axes[0].text(1.47, 2.4, '±2 meV acceptance band', ha='right', fontsize=6.5, color=INK2)
    handles = [plt.Line2D([], [], marker=MARK[k], color=COL[k], lw=0, ms=6, label=NAME[k]) for k in ROLES]
    handles += [plt.Line2D([], [], marker='o', color=INK2, mfc='white', lw=0, ms=6, label='Open = primary failure (target miss)')]
    fig.legend(handles=handles, loc='outside lower center', ncol=3, fontsize=7)
    write('FIGURE_1_SOURCE_DATA.csv', src)
    save(fig, 'FIGURE_1_TARGET_ATTAINMENT_ALL_CANDIDATES')

    # ---------------- Figure 2: paired ISR vs gradient primary outcome
    src = []
    fig, (a, c) = plt.subplots(1, 2, figsize=(7.2, 3.2), layout='constrained', gridspec_kw={'width_ratios': [1.6, 1]})
    labels = []
    for k, p in enumerate(pairs):
        ei, eg = 1000 * float(p['ISR_target_error_eV']), 1000 * float(p['gradient_target_error_eV'])
        a.plot([k, k], [ei, eg], color=GRID, lw=1.5, zorder=1)
        for e, role, s in ((ei, 'ISR', p['ISR_success']), (eg, 'GRADIENT', p['gradient_success'])):
            ok = s == '1'
            a.scatter(k, e, marker=MARK[role], s=40, zorder=3, linewidths=1.3,
                      facecolors=COL[role] if ok else 'white', edgecolors=COL[role])
        a.text(k, 12, {'ISR_ONLY_SUCCESS': 'ISR only', 'BOTH_SUCCESS_TIE': 'both succeed'}.get(p['outcome'], p['outcome']),
               ha='center', fontsize=6.5, color=INK2)
        labels.append(f"{MOL[p['molecule']]}\n{'−' if float(p['target_eV']) < 0 else '+'}25 meV\n{p['ISR_choice']} vs {p['gradient_choice']}")
        src.append({'figure': 'F2a', 'molecule': p['molecule'], 'target_eV': p['target_eV'], 'ISR_choice': p['ISR_choice'],
                    'gradient_choice': p['gradient_choice'], 'ISR_abs_error_meV': ei, 'gradient_abs_error_meV': eg,
                    'ISR_success': p['ISR_success'], 'gradient_success': p['gradient_success'], 'outcome': p['outcome']})
    a.axhline(2, color=INK, lw=0.8, ls='--')
    a.text(3.45, 2.25, '2 meV tolerance', ha='right', fontsize=6.5, color=INK2)
    a.set_yscale('log'); a.set_ylim(1e-4, 30)
    a.set_xticks(range(4), labels, fontsize=6.5); a.set_xlim(-0.5, 3.5)
    a.set_ylabel('Absolute IP target error (meV, log scale)')
    a.set_title('Paired selections (unit of analysis: molecule × sign)')
    grid(a); panel(a, 'a')
    meth = summary['methods']
    bars = [('ISR', 'ISR /\ncompliance', meth['ISR']['successes_of_4']), ('GRADIENT', 'Normalized\ngradient', meth['GRADIENT']['successes_of_4']),
            ('CHEMISTRY', 'Chemistry\n(C=O, C≡C)', meth['CHEMISTRY_FG']['successes_of_4']), ('CONTROL', 'Chemistry alt.\n(C=O, C=C)', meth['CHEMISTRY_ALT']['successes_of_4'])]
    for k, (role, lab, n) in enumerate(bars):
        c.bar(k, n, width=0.62, color=COL[role] if role != 'CONTROL' else '#bdbcb6', zorder=2)
        c.text(k, n + 0.08, f'{n}/4', ha='center', fontsize=7.5, color=INK)
        src.append({'figure': 'F2b', 'method': lab.replace('\n', ' '), 'primary_successes_of_4': n})
    c.set_xticks(range(4), [x[1] for x in bars], fontsize=6.5); c.set_ylim(0, 4.6); c.set_yticks(range(5))
    c.set_ylabel('Primary successes (of 4 frozen selections)')
    c.set_title(f"D_S (ISR − gradient) = {summary['primary']['D_S_molecule_weighted']:+.2f}")
    grid(c); panel(c, 'b')
    handles = [plt.Line2D([], [], marker=MARK[k], color=COL[k], lw=0, ms=6, label=NAME[k]) for k in ('ISR', 'GRADIENT')]
    handles += [plt.Line2D([], [], marker='o', color=INK2, mfc='white', lw=0, ms=6, label='Open = target miss')]
    fig.legend(handles=handles, loc='outside lower center', ncol=3, fontsize=7)
    write('FIGURE_2_SOURCE_DATA.csv', src)
    save(fig, 'FIGURE_2_PAIRED_PRIMARY_OUTCOME')

    # ---------------- Figure 3: deformation energies
    src = []
    fig, (a, c) = plt.subplots(1, 2, figsize=(7.2, 3.3), layout='constrained')
    lim = 2.4
    a.plot([0, lim], [0, lim], color=INK2, lw=0.7, ls=':')
    for r in cand:
        ok = b(r['primary_success'])
        x, y = float(r['predicted_deformation_kcal']), float(r['QM_deformation_kcal'])
        a.scatter(x, y, marker=MARK[r['role']], s=30, zorder=3, linewidths=1.2,
                  facecolors=COL[r['role']] if ok else 'white', edgecolors=COL[r['role']])
        src.append({'figure': 'F3a', 'unit_id': r['unit_id'], 'molecule': r['molecule'], 'actuator': r['actuator'], 'role': r['role'],
                    'target_eV': r['requested_delta_IP_eV'], 'harmonic_predicted_kcal': x, 'QM_deformation_kcal': y,
                    'primary_success': r['primary_success']})
    for mol, lab, xy in (('acrolein', 'C3=O4', (1.94, 1.95)), ('acrolein', 'C1···O4', (1.42, 1.42)), ('vinylacetylene', 'C1···C3', (0.52, 0.52))):
        a.annotate(f'{MOL[mol][:4]}. {lab}', xy, xytext=(6, -10), textcoords='offset points', fontsize=6.3, color=INK2)
    a.set(xlim=(0, lim), ylim=(0, lim), xlabel='Frozen harmonic prediction (kcal mol$^{-1}$)',
          ylabel='Independent QM deformation energy (kcal mol$^{-1}$)', title='All 16 candidate states')
    grid(a, 'both'); panel(a, 'a')
    # panel b: verified energies of target-attaining feasible states only, per cell
    cells = [(e['molecule'], float(e['target_eV'])) for e in energy]
    w = 0.19
    for k, (mol, t) in enumerate(cells):
        for j, role in enumerate(ROLES):
            r = next(x for x in cand if x['molecule'] == mol and x['role'] == role and float(x['requested_delta_IP_eV']) == t)
            xpos = k + (j - 1.5) * (w + 0.02)
            if b(r['primary_success']):
                c.bar(xpos, float(r['QM_deformation_kcal']), width=w, color=COL[role], zorder=2)
            else:
                c.text(xpos, 0.02, 'miss', rotation=90, ha='center', va='bottom', fontsize=5.8, color=INK2)
            src.append({'figure': 'F3b', 'molecule': mol, 'target_eV': t, 'actuator': r['actuator'], 'role': role,
                        'target_attaining_feasible': r['primary_success'],
                        'QM_deformation_kcal_plotted': r['QM_deformation_kcal'] if b(r['primary_success']) else ''})
    for k, e in enumerate(energy):
        if e['ISR_minus_gradient_kcal']:
            c.text(k, 0.62, f"ΔE(ISR−grad)\n{float(e['ISR_minus_gradient_kcal']):+.3f}", ha='center', fontsize=6.2, color=INK)
    c.set_xticks(range(4), [f"{MOL[m][:4]}.\n{'−' if t < 0 else '+'}25 meV" for m, t in cells], fontsize=7)
    c.set(ylim=(0, 0.75), ylabel='QM deformation energy (kcal mol$^{-1}$)', title='Target-attaining states only')
    grid(c); panel(c, 'b')
    handles = [plt.Line2D([], [], marker=MARK[k], color=COL[k], lw=0, ms=6, label=NAME[k]) for k in ROLES]
    handles += [plt.Line2D([], [], marker='o', color=INK2, mfc='white', lw=0, ms=6, label='Open = target miss')]
    fig.legend(handles=handles, loc='outside lower center', ncol=5, fontsize=6.8)
    write('FIGURE_3_SOURCE_DATA.csv', src)
    save(fig, 'FIGURE_3_DEFORMATION_ENERGIES')

    # ---------------- Figure 4: mechanism + candidate-set sensitivity (EXPLORATORY)
    src = []
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.0), layout='constrained', gridspec_kw={'width_ratios': [1.35, 1, 1]})
    a, c, d = axs
    xs = np.arange(len(mech))
    for k, m in enumerate(mech):
        even, odd = 1000 * float(m['even_part_eV']), 1000 * float(m['odd_part_minus_0.025_eV'])
        a.bar(k - 0.18, even, width=0.34, color=COL[m['role']], zorder=2)
        a.bar(k + 0.18, odd, width=0.34, color='white', edgecolor=COL[m['role']], lw=1.0, zorder=2)
        src.append({'figure': 'F4a', 'molecule': m['molecule'], 'actuator': m['actuator'], 'role': m['role'],
                    'even_part_meV': even, 'odd_part_minus_25meV_meV': odd,
                    'straight_line_quadratic_beta_minus_meV': 1000 * float(m['straight_line_quadratic_beta_minus_eV']),
                    'straight_line_quadratic_beta_plus_meV': 1000 * float(m['straight_line_quadratic_beta_plus_eV'])})
    a.axhspan(-2, 2, color='#e8efe6', zorder=0, lw=0)
    a.axhline(0, color=INK2, lw=0.6); a.axvline(3.5, color=GRID, lw=0.8)
    a.set_xticks(xs, [m['actuator'] for m in mech], rotation=50, ha='right', fontsize=6.5)
    a.text(1.5, 2.3, 'acrolein', ha='center', fontsize=7, color=INK2); a.text(5.5, 2.3, 'vinylacetylene', ha='center', fontsize=7, color=INK2)
    a.set(ylim=(-21, 4), ylabel='Decomposed IP response (meV)', title='Even vs odd IP response')
    a.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=INK2, label='even part ½(ΔIP₊+ΔIP₋)'),
                      plt.Rectangle((0, 0), 1, 1, fc='white', ec=INK2, label='odd part − 25 meV')], fontsize=6, loc='lower right', bbox_to_anchor=(1.0, 0.05))
    grid(a); panel(a, 'a')
    for m in mech:
        x, y = float(m['predicted_deformation_kcal']), 1000 * abs(float(m['even_part_eV']))
        c.scatter(x, y, marker=MARK[m['role']], color=COL[m['role']], s=30, zorder=3)
        c.annotate(('A ' if m['molecule'] == 'acrolein' else 'V ') + m['actuator'], (x, y), xytext=(3, 2), textcoords='offset points', fontsize=5.8, color=INK2)
        src.append({'figure': 'F4b', 'molecule': m['molecule'], 'actuator': m['actuator'], 'harmonic_predicted_kcal': x, 'abs_even_part_meV': y})
    c.set_xscale('log'); c.set_yscale('log')
    rho = summary['mechanism_spearman_vs_abs_even_part_EXPLORATORY']['predicted_deformation_kcal|both']
    c.set(xlabel='Harmonic deformation (kcal mol$^{-1}$)', ylabel='|even part| (meV)',
          title=f'Exploratory ρ = {rho:.2f} (n = 8)')
    grid(c, 'both'); panel(c, 'b')
    tv = [1000 * float(t['tolerance_eV']) for t in tol]
    dv = [float(t['D_S_target_only']) for t in tol]
    d.step(tv, dv, where='post', color=COL['ISR'], lw=1.6, label='Full frozen universe')
    d.axhline(summary['candidate_set_sensitivity']['bond_only_D_S'], color=COL['GRADIENT'], lw=1.6, ls='--', label='Bond-only universe')
    d.axvline(2, color=INK, lw=0.8, ls=':')
    d.text(2.15, 0.56, 'frozen 2 meV', fontsize=6.3, color=INK2)
    d.set_xscale('log'); d.set(ylim=(-0.1, 0.65), xlabel='Tolerance (meV, exploratory)', ylabel='D_S (ISR − gradient)',
                              title='Sensitivity of D_S')
    d.legend(fontsize=6, loc='center right')
    grid(d, 'both'); panel(d, 'c')
    for t in tol:
        src.append({'figure': 'F4c', 'tolerance_meV': 1000 * float(t['tolerance_eV']), 'D_S_full_universe_target_only': t['D_S_target_only'],
                    'D_S_bond_only': summary['candidate_set_sensitivity']['bond_only_D_S']})
    write('FIGURE_4_SOURCE_DATA.csv', src)
    save(fig, 'FIGURE_4_MECHANISM_AND_SENSITIVITY')

    # ---------------- Figure 5: cost and reproducibility
    src = []
    cost = summary['cost']
    fig, (a, c) = plt.subplots(1, 2, figsize=(7.2, 2.9), layout='constrained', gridspec_kw={'width_ratios': [1.3, 1]})
    items = [('Stage 28: R0 + analytic IP gradient (historical)', cost['historical_R0_and_gradient_alloc_core_h_total'], '#bdbcb6'),
             ('Stage 28: FD neutral Hessian stencils (historical)', cost['historical_hessian_stencil_alloc_core_h_total'], '#8a8984'),
             ('Stage 32: fresh reference checks (2)', cost['by_kind_alloc_core_h']['reference'], '#a9c7ee'),
             ('Stage 32: candidate validations (16)', cost['by_kind_alloc_core_h']['candidate'], COL['ISR']),
             ('Stage 32: numerical replicas (4)', cost['by_kind_alloc_core_h']['replica'], '#1b4f8f')]
    for k, (lab, v, colr) in enumerate(items[::-1]):
        a.barh(k, v, color=colr, height=0.6, zorder=2)
        a.text(v + 0.03, k, f'{v:.3f}', va='center', fontsize=7, color=INK)
    for lab, v, _ in items:
        src.append({'figure': 'F5a', 'component': lab, 'allocated_core_h': v})
    a.set_yticks(range(len(items)), [x[0] for x in items[::-1]], fontsize=6.6)
    a.set(xlim=(0, 2.7), xlabel='Allocated core-hours', title='Allocated cost ledger')
    grid(a, 'x'); panel(a, 'a')
    for k, r in enumerate(reps):
        v = abs(float(r['IP_difference_eV']))
        role = 'ISR' if r['selector'].startswith('ISR') else 'GRADIENT'
        c.scatter(k, v, marker=MARK[role], color=COL[role], s=36, zorder=3)
        src.append({'figure': 'F5b', 'replica': r['replica'], 'abs_IP_difference_eV': v, 'energy_difference_kcal': r['energy_difference_kcal'],
                    'aligned_RMSD_A': r['aligned_RMSD_A']})
    c.axhline(2e-4, color=INK2, lw=0.8, ls='--'); c.text(3.4, 2.6e-4, 'replica limit 2×10⁻⁴ eV', ha='right', fontsize=6.3, color=INK2)
    c.axhline(2e-3, color=INK, lw=0.8, ls=':'); c.text(3.4, 2.6e-3, 'primary tolerance 2×10⁻³ eV', ha='right', fontsize=6.3, color=INK2)
    c.set_yscale('log'); c.set_ylim(1e-11, 1e-2)
    c.set_xticks(range(4), [('Acro.\n' if r['replica'].startswith('acrolein') else 'Viny.\n') + r['actuator'] + ('\nISR' if r['selector'].startswith('ISR') else '\ngradient') for r in reps], fontsize=6.3)
    c.set(xlim=(-0.5, 3.5), ylabel='|IP replica − primary| (eV)', title='Replica reproducibility')
    grid(c); panel(c, 'b')
    write('FIGURE_5_SOURCE_DATA.csv', src)
    save(fig, 'FIGURE_5_COST_AND_REPRODUCIBILITY')
    print('figures written to', FIG)


if __name__ == '__main__':
    main()
