"""Publication plots for the static, temporal, and transfer comparisons."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import numpy as np


COLORS = {'anticommuting': '#0072B2', 'commuting': '#D55E00', 'N8_baseline': '#505A63'}
INK = '#222932'


def panel(ax, x, y):
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis='y', color='#DCE2E7', linewidth=.65)
    ax.set_axisbelow(True)


def static_heatmap(records):
    quartics, bilinears = (sorted({r[key] for r in records}) for key in ('A0', 'A1'))
    figure, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout='constrained')
    figure.suptitle('Best verifier for each fixed Alice pair', fontweight='bold')
    for ax, field, label in zip(axes, ('W_min', 'std_gap_min'), ('Minimum honest extraction / J', 'Minimum standardized separation')):
        grouped = {(a, b): max(r.get(field, 0.) for r in records if r['A0'] == a and r['A1'] == b) for a in quartics for b in bilinears}
        values = np.array([[grouped[a, b] for b in bilinears] for a in quartics])
        positive = values[values > 0]
        norm = LogNorm(vmin=positive.min(), vmax=positive.max()) if len(positive) and positive.min() < positive.max() else None
        image = ax.imshow(np.ma.masked_less_equal(values, 0), aspect='auto', cmap='viridis', norm=norm)
        figure.colorbar(image, ax=ax, label=label)
        ax.set_xticks(range(len(bilinears)), bilinears, rotation=40)
        ax.set_yticks(range(len(quartics)), quartics)
        ax.set_xlabel('Alice bilinear $A_1$')
        ax.set_ylabel('Alice quartic $A_0$')
        ax.set_title(label, loc='left')
    return figure


def comparisons(records):
    figures = []
    valid = [r for r in records if r['resolved_both']]
    figure, ax = plt.subplots(figsize=(6.6, 4.5), layout='constrained')
    for group in ('commuting', 'anticommuting'):
        cohort = [r for r in valid if r['group'] == group]
        ax.scatter([r['W0'] for r in cohort], [r['W1'] for r in cohort], s=13, alpha=.35, c=COLORS[group], label=group.capitalize())
    extent = [min(min(r['W0'], r['W1']) for r in valid), max(max(r['W0'], r['W1']) for r in valid)]
    ax.plot(extent, extent, ':', color=INK, linewidth=.9, label='Equal honest signals')
    ax.set(xscale='log', yscale='log', title='Honest-channel extraction balance')
    panel(ax, r'Honest $W_0/J$', r'Honest $W_1/J$')
    ax.legend()
    figures.append(('extraction_balance', figure))

    figure, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout='constrained')
    figure.suptitle('Commuting and anticommuting candidate ensembles', fontweight='bold')
    for ax, field, title in zip(axes, ('W_min', 'std_gap_min'), ('Minimum honest extraction / J', 'Minimum standardized separation')):
        for group in ('commuting', 'anticommuting'):
            data = np.sort([r[field] for r in valid if r['group'] == group and r[field] > 0])
            ax.step(data, np.arange(1, len(data)+1)/len(data), where='post', color=COLORS[group],
                    linestyle='--' if group == 'anticommuting' else '-',
                    linewidth=1.4 if group == 'anticommuting' else 2.0, label=group.capitalize())
        ax.set_xscale('log')
        panel(ax, title, 'Empirical cumulative fraction')
    axes[0].legend()
    figures.append(('commuting_comparison', figure))
    return figures


def tradeoff(shortlist, pareto):
    figure, ax = plt.subplots(figsize=(7.1, 4.4), layout='constrained')
    ax.set_title('Static separation and paired-access leakage at $Jt=0.95$', fontweight='bold')
    for i, (row, match) in enumerate(zip(shortlist, pareto), start=1):
        color = COLORS[row['group']]
        marker = 'o' if match['pareto_front'] else 's'
        x, y = match['D_III_at_point95'], match['std_gap_min']
        ax.scatter(x, y, s=100, c=color, marker=marker, edgecolor='white', linewidth=.6)
        ax.annotate(str(i), (x, y), xytext=(5, 5), textcoords='offset points', fontsize=8)
    panel(ax, 'Paired-access trace distance', 'Minimum standardized separation')
    handles = [Line2D([], [], marker='o', linestyle='', color=c, label=g.replace('_', ' ').capitalize()) for g, c in COLORS.items()]
    ax.legend(handles=handles, loc='best', fontsize=8)
    figure.supxlabel('Point labels follow the shortlist CSV order', fontsize=9)
    return figure


def adversaries(shortlist, dynamics):
    figure, axes = plt.subplots(1, 2, figsize=(10, 4.8), layout='constrained', sharey=True)
    figure.suptitle('One-shot acceptance and distribution agreement at zero delay', fontweight='bold')
    reference, baseline = shortlist[0], shortlist[-1]
    strategies = ('honest', 'crossed', 'sequential_0_then_1', 'sequential_1_then_0', 'random_outcome', 'approx_symmetric',
                  'coherent_A0_erase_choose', 'delayed_local_measurement')
    labels = ('Honest', 'Crossed', 'Measure 0 then 1', 'Measure 1 then 0', 'Random outcome', 'Symmetric POVM',
              'Coherent erase, choose', 'Delayed local choice')
    y = np.arange(len(labels))
    for row, offset in ((reference, -.12), (baseline, .12)):
        lookup = {name: [r for r in dynamics[row['candidate']]['adversarial'] if r['Jt'] == 0 and r['strategy'] == name]
                  for name in strategies}
        for ax, field, stat in zip(axes, ('P_accept_E_post_negative', 'joint_TV_vs_honest'), (min, max)):
            values = [stat(r[field] for r in lookup[name]) if lookup[name] else np.nan for name in strategies]
            ax.scatter(values, y+offset, s=40, color=COLORS[row['group']], label='N=10 reference' if offset < 0 else 'N=8 baseline')
    axes[0].set_yticks(y, labels)
    axes[0].invert_yaxis()
    axes[0].set_xlabel('Minimum acceptance probability over declarations')
    axes[1].set_xlabel('Maximum joint TV from honest over declarations')
    axes[1].legend(loc='lower right', fontsize=8)
    for ax in axes:
        ax.grid(axis='x', color='#DCE2E7', linewidth=.65)
        ax.set_xlim(-.01, None)
    return figure


def temporal_figure(shortlist, dynamics):
    figure, axes = plt.subplots(2, 2, figsize=(9.7, 6.4), layout='constrained')
    figure.suptitle('Temporal extraction and paired-access hiding', fontweight='bold')
    best = max((r for r in shortlist if r['group'] == 'anticommuting'),
               key=lambda r: (r['W_min'], dynamics[r['candidate']]['duration']))
    for row, color, label in ((best, '#0072B2', best['candidate']),
                               (shortlist[-1], '#505A63', 'N=8 baseline')):
        outcome = dynamics[row['candidate']]
        opening0 = [r for r in outcome['temporal'] if r['strategy'] == 'honest' and r['declared_bit'] == 0]
        opening1 = [r for r in outcome['temporal'] if r['strategy'] == 'honest' and r['declared_bit'] == 1]
        crossed0 = [r for r in outcome['temporal'] if r['strategy'] == 'crossed' and r['declared_bit'] == 0]
        crossed1 = [r for r in outcome['temporal'] if r['strategy'] == 'crossed' and r['declared_bit'] == 1]
        hiding = [r for r in outcome['hiding'] if r['model'] == 'III']
        for column in (0, 1):
            limit = 1 if column else 100
            use = [(r0['Jt'], min(r0['W'], r1['W'])) for r0, r1 in zip(opening0, opening1) if r0['Jt'] <= limit]
            crossed = [(r0['Jt'], max(r0['W'], r1['W'])) for r0, r1 in zip(crossed0, crossed1) if r0['Jt'] <= limit]
            axes[0, column].plot(*np.asarray(use).T, label=label, color=color, linewidth=1.35)
            axes[0, column].plot(*np.asarray(crossed).T, color=color, linestyle='--', linewidth=1.0, alpha=.85)
            axes[0, column].axhline(0, linewidth=.6, color=INK)
            axes[1, column].plot(*np.asarray([(r['Jt'], r['D']) for r in hiding if r['Jt'] <= limit]).T, color=color)
            axes[0, column].set_title('Full sweep' if column == 0 else 'Early sweep', loc='left')
            panel(axes[0, column], r'$Jt$', 'Bob-extracted work / J')
            panel(axes[1, column], r'$Jt$', 'Paired-access trace distance')
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].legend(handles=[Line2D([], [], color=INK, label='Minimum honest work'),
                               Line2D([], [], color=INK, linestyle='--', label='Maximum crossed work')], fontsize=8)
    return figure


def early_figure(shortlist, dynamics):
    figure, axes = plt.subplots(1, 3, figsize=(10, 3.6), layout='constrained')
    figure.suptitle('Short-time pre-opening leakage by access model', fontweight='bold')
    for row in (shortlist[0], shortlist[-1]):
        for label, ax in zip(('I', 'II', 'III'), axes):
            rows = [r for r in dynamics[row['candidate']]['hiding'] if r['model'] == label and 0 < r['Jt'] <= .1 and r['D'] > 1e-12]
            ax.loglog([r['Jt'] for r in rows], [r['D'] for r in rows], color=COLORS[row['group']],
                      label='N=10 reference' if row is shortlist[0] else 'N=8 baseline')
            ax.axhline(1e-12, color='#87929A', linestyle=':', linewidth=.8)
            ax.set_title(f'Model {label}', loc='left')
            panel(ax, 'Positive $Jt$', 'Trace distance' if label == 'I' else '')
    axes[0].legend(fontsize=8)
    return figure


def robustness_figure(records, shortlist):
    figure, axes = plt.subplots(1, 2, figsize=(9, 4), layout='constrained')
    figure.suptitle('Fixed-candidate transfer under independently generated disorder', fontweight='bold')
    for row, style in zip(shortlist[:-1], ('-', '--', '-.', ':', (0, (4, 2, 1, 2)), (0, (2, 1)), (0, (4, 3)))):
        for eta, ax in zip((.9, 1.), axes):
            lookup = [r for r in records if r['status']=='ok' and r['eta']==eta and r['candidate']==row['candidate']
                      and r['evaluation']=='fixed_baseline_selection' and r['seed']!=7]
            mus = sorted({r['mu'] for r in lookup})
            med = [np.median([r['W_min'] for r in lookup if r['mu']==mu]) for mu in mus]
            ax.plot(mus, med, marker='o', markersize=3, linestyle=style, color=COLORS[row['group']], label=row['candidate'])
            ax.set_title(rf'$\eta={eta:g}$', loc='left')
            panel(ax, r'Coupling $\mu/J$', 'Median minimum honest extraction / J')
    if any(r['seed']!=7 for r in records):
        axes[1].legend(fontsize=7)
    return figure


def plot_results(output, records, shortlist, dynamics, pareto, robustness):
    folder = output / 'experiment_004_figures'
    folder.mkdir(exist_ok=True)
    with plt.rc_context({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False}):
        figures = [('static_heatmaps', static_heatmap(records)), *comparisons(records),
                   ('separation_leakage', tradeoff(shortlist, pareto)), ('adversarial_comparison', adversaries(shortlist, dynamics)),
                   ('temporal_discrimination_hiding', temporal_figure(shortlist, dynamics)),
                   ('short_time_leakage', early_figure(shortlist, dynamics)), ('disorder_robustness', robustness_figure(robustness, shortlist))]
        files = []
        for stem, figure in figures:
            destination = folder/f'experiment_004_{stem}.png'
            figure.savefig(destination, facecolor='white', dpi=300)
            plt.close(figure)
            files.append(destination.relative_to(output).as_posix())
    return files
