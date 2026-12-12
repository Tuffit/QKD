"""Matplotlib figures for the temporal QET verification experiment."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np


BLUE, ORANGE, GREEN, GRAY = '#0072B2', '#D55E00', '#007A59', '#535A60'
POST_LABEL = r'Shifted Bob energy $E_{\mathrm{post}}/J$'
PRE_LABEL = r'Shifted Bob energy $E_{\mathrm{pre}}/J$'
WORK_LABEL = r'Bob-induced extraction $W/J$'


def plot_panels(path, title, times, rows):
    """Plot a full sweep and an independently scaled early-time view of each row."""
    with plt.rc_context({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.labelcolor': '#202830', 'axes.titlesize': 11}):
        figure, axes = plt.subplots(len(rows), 2, figsize=(9.4, 3.3 * len(rows) + 0.35),
                                    squeeze=False, layout='constrained')
        figure.suptitle(title, fontsize=14, fontweight='bold')
        for row, (ylabel, series, early_stop) in enumerate(rows):
            for column, selection in enumerate((slice(None), times <= early_stop)):
                ax = axes[row, column]
                ax.axhline(0, color='#78828D', linewidth=0.8, zorder=1)
                for label, data, color, style in series:
                    ax.plot(times[selection], data[selection], label=label, color=color, linestyle=style,
                            linewidth=1.65, marker='o' if len(times[selection]) == 1 else None, markersize=3)
                ax.set_xlabel(r'$Jt$')
                ax.set_ylabel(ylabel)
                ax.set_axisbelow(True)
                ax.grid(axis='y', color='#D9E0E6', linewidth=0.55)
                ax.ticklabel_format(axis='y', style='sci', scilimits=(-2, 3), useMathText=True)
                ax.margins(x=0.015)
                if column == 1:
                    ax.set_title(rf'Early time, $Jt \leq {early_stop:g}$', loc='left', pad=9)
                elif row == 0:
                    ax.set_title('Full sweep', loc='left', pad=9)
                if column == 0:
                    ax.legend(loc='best', framealpha=0.92, facecolor='white', edgecolor='#D9E0E6', ncols=2,
                              fontsize=8.5)
        figure.savefig(path, dpi=300, facecolor='white')
        plt.close(figure)


def plot_results(output_dir, times, simulation):
    figure_dir = output_dir / 'experiment_002_figures'
    figure_dir.mkdir(exist_ok=True)

    def series(name, field, label, color, style='-'):
        return label, simulation.openings[name].average[field], color, style

    def verification(field):
        return [series('honest_0', field, r'Honest $0\to0$', BLUE),
                series('honest_1', field, r'Honest $1\to1$', ORANGE),
                series('crossed_1_to_0', field, r'Crossed $1\to0$', BLUE, '--'),
                series('crossed_0_to_1', field, r'Crossed $0\to1$', ORANGE, '--')]

    def dual(field):
        return [series('honest_0', field, 'Honest, declare 0', BLUE),
                series('honest_1', field, 'Honest, declare 1', ORANGE),
                series('dual_0', field, 'Dual, declare 0', BLUE, '--'),
                series('dual_1', field, 'Dual, declare 1', ORANGE, '--')]

    def gaps(field):
        values = simulation.gaps[field]
        return [('Declare 0', values[0], BLUE, '-'), ('Declare 1', values[1], ORANGE, '--'),
                ('Minimum across declarations', np.min(values, axis=0), GRAY, ':')]

    pre = [series('no_bob_0', 'E_pre', r'Measure $A_0$', BLUE),
           series('no_bob_1', 'E_pre', r'Measure $A_1$', ORANGE, '--'),
           series('dual_0', 'E_pre', r'Measure $A_0$ and $A_1$', GREEN, '-.'),
           series('ground', 'E_pre', 'Ground-state control', GRAY, ':')]
    plots = (
        ('post_energy', 'Shifted Bob energy after verification', [(POST_LABEL, verification('E_post'), 0.1)]),
        ('extraction', 'Energy extracted by Bob’s verification operation', [(WORK_LABEL, verification('W'), 1)]),
        ('pre_energy_drift', 'Shifted Bob energy before verification', [(PRE_LABEL, pre, 1)]),
        ('dual_commit', 'Honest and dual-commit openings', [(POST_LABEL, dual('E_post'), 0.1), (WORK_LABEL, dual('W'), 1)]),
        ('discrimination_gaps', 'Honest–crossed discrimination gaps', [
            (r'$(E_{\mathrm{post,cross}}-E_{\mathrm{post,honest}})/J$', gaps('E_post'), 1),
            (r'$(W_{\mathrm{honest}}-W_{\mathrm{cross}})/J$', gaps('W'), 1),
        ]),
    )
    paths = []
    for suffix, title, rows in plots:
        path = figure_dir / f'experiment_002_{suffix}.png'
        plot_panels(path, title, times, rows)
        paths.append(path.relative_to(output_dir).as_posix())
    return paths
