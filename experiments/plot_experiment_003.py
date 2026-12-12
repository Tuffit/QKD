"""Publication figures for parity-even access and pre-opening information leakage."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np

from experiments.experiment_003_fermionic_access import FLOOR


COLORS = {'I': '#0072B2', 'II': '#D55E00', 'III': '#007A59'}
STYLES = {'I': '-', 'II': '--', 'III': '-.'}
MODEL_LABELS = {'I': 'I · R4–R7', 'II': 'II · Full right', 'III': 'III · Paired L4–L7, R4–R7'}
INK = '#20272D'
GRAY = '#7A8289'


def decorate(ax, x, y):
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis='y', color='#DCE1E6', linewidth=0.6)
    ax.set_axisbelow(True)


def draw_models(ax, times, values, index, guess=False):
    for model, data in values.items():
        ax.plot(times[index], data[index], color=COLORS[model], linestyle=STYLES[model],
                label=MODEL_LABELS[model], linewidth=1.7)
    ax.scatter([0], [0.5 if guess else 0], marker='o', s=23, facecolor='white', edgecolor=INK,
               linewidth=0.95, zorder=4, clip_on=False, label='Algebraic value at zero')


def dual_panels(result, title, ylabel, guess=False, shading=()):
    times, models = result['times'], result['models']
    values = {name: (0.5 * (1 + m['D']) if guess else m['D']) for name, m in models.items()}
    figure, axes = plt.subplots(1, 2, figsize=(9.5, 3.5), layout='constrained')
    figure.suptitle(title, fontweight='bold')
    for column, ax in enumerate(axes):
        mask = times <= 1 if column == 1 else np.ones(len(times), dtype=bool)
        draw_models(ax, times, values, mask, guess)
        if shading:
            for lo, hi in shading:
                if lo > times[mask][-1]:
                    continue
                if hi == lo:
                    ax.axvline(lo, color='#8DBBA5', linewidth=1.1, alpha=0.9)
                else:
                    ax.axvspan(lo, hi, color='#C9E6D9', alpha=0.72, linewidth=0, zorder=-2)
            ax.set_yscale('symlog', linthresh=1e-4)
            for threshold in (1e-4, 1e-3, 1e-2, 5e-2):
                ax.axhline(threshold, color=GRAY, linewidth=0.65, alpha=0.8, linestyle=':')
        ax.set_ylim(bottom=0.5 if guess else 0.)
        ax.set_title(('Full sweep', r'Early time, $Jt\leq 1$')[column], loc='left')
        decorate(ax, r'$Jt$', ylabel)
        if column == 0:
            ax.legend(fontsize=8, loc='lower right' if shading else 'center right', framealpha=0.95)
    return figure


def log_scaling(result):
    figure, ax = plt.subplots(figsize=(6.5, 4.4), layout='constrained')
    ax.set_title('Short-time leakage and the commutator expansion', fontweight='bold')
    for label, model in result['models'].items():
        early = model['early']
        mask = (early['Jt'] > 0) & (early['D'] > FLOOR)
        ax.loglog(early['Jt'][mask], early['D'][mask], color=COLORS[label], linestyle=STYLES[label],
                  label=MODEL_LABELS[label], linewidth=1.7)
        approximation = mask & (early['quadratic_D'] > FLOOR)
        ax.loglog(early['Jt'][approximation], early['quadratic_D'][approximation], color=COLORS[label],
                  linestyle=':', linewidth=0.9, alpha=0.7)
    ax.axhline(FLOOR, color=GRAY, linestyle='--', linewidth=0.9, label='Numerical resolution floor')
    ax.plot([], [], linestyle=':', color=GRAY, label='Second-order expansion')
    decorate(ax, r'Positive $Jt$', r'Trace distance $D$')
    ax.legend(fontsize=8, loc='upper left')
    figure.supxlabel(r'$D(0)=0$ by locality. Values at or below the numerical floor are omitted.', fontsize=9)
    return figure


def observable_panels(result):
    figure, axes = plt.subplots(3, 2, figsize=(9.5, 8.0), layout='constrained')
    figure.suptitle('Information leakage from individual accessible measurements', fontweight='bold')
    times = result['times']
    for row, (label, model) in enumerate(result['models'].items()):
        measurements = model['measurements']
        data = [('Optimal accessible D', model['D'], INK, '-')]
        for kind, color, style in (('bilinear', '#9A6D00', ':'), ('quartic', '#6E4DA0', '-.')):
            maxima = np.max([m['tv'] for m in measurements if m['kind'] == kind], axis=0)
            data.append((f'Best {kind}', maxima, color, style))
        for name, color, style in (('B0', '#0072B2', '--'), ('B1', '#D55E00', '--'), ('H_B', '#007A59', '-')):
            match = next((m['tv'] for m in measurements if m['name'] == name), None)
            if match is not None:
                data.append((name, match, color, style))
        for column, ax in enumerate(axes[row]):
            mask = times <= 1 if column == 1 else np.ones(len(times), dtype=bool)
            for name, series, color, style in data:
                ax.plot(times[mask], series[mask], color=color, linestyle=style, label=name, linewidth=1.35)
            ax.set_ylim(bottom=0.)
            ax.set_title(MODEL_LABELS[label] + (' · Early time' if column else ' · Full sweep'), loc='left')
            decorate(ax, r'$Jt$', 'Distance (TV or D)')
            if not column:
                ax.legend(fontsize=7, ncols=2, loc='upper left', framealpha=0.95)
    return figure


def repeated_panels(repeats):
    figure, axes = plt.subplots(1, 3, figsize=(10, 3.5), layout='constrained', sharey=True)
    figure.suptitle('Achievable guessing with independent measurements on repeated copies', fontweight='bold')
    selected = (0, 0.01, 0.1, 0.95, 50)
    colors = (GRAY, '#0072B2', '#9A6D00', '#D55E00', '#007A59')
    for label, ax in zip(MODEL_LABELS, axes):
        for t, color in zip(selected, colors):
            group = [row for row in repeats if row['model'] == label and row['Jt'] == t]
            ax.semilogx([row['K'] for row in group], [row['P_guess_independent'] for row in group],
                        marker='o', markersize=3, linewidth=1.45, color=color, label=rf'$Jt={t:g}$')
        ax.set_ylim(0.48, 1.02)
        decorate(ax, 'Independent copies K', 'Guessing probability' if label == 'I' else '')
        ax.set_title(MODEL_LABELS[label], loc='left')
        if label == 'I':
            ax.legend(fontsize=8, loc='best', framealpha=0.95)
    return figure


def plot_results(output, result, intervals, repeats):
    directory = output / 'experiment_003_figures'
    directory.mkdir(exist_ok=True)
    extraction = [(row['start_Jt'], row['end_Jt']) for row in intervals if row['model'] == 'I' and row['threshold_D'] is None]
    with plt.rc_context({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False}):
        figures = (
            ('trace_distance', dual_panels(result, 'Pre-opening distinguishability', 'Trace distance D')),
            ('guessing_probability', dual_panels(result, 'Optimal single-copy guessing', 'Guessing probability', guess=True)),
            ('short_time_scaling', log_scaling(result)),
            ('extraction_windows', dual_panels(result, 'Leakage during extraction discrimination (shaded)',
                                                'Trace distance D', shading=extraction)),
            ('observable_leakage', observable_panels(result)),
            ('repeated_copies', repeated_panels(repeats)),
        )
        paths = []
        for label, figure in figures:
            path = directory / f'experiment_003_{label}.png'
            figure.savefig(path, facecolor='white', dpi=300)
            plt.close(figure)
            paths.append(path.relative_to(output).as_posix())
    return paths
