import os
import argparse

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle

from qet_scan import load_results, reduce_max, TYPE_SHORT

BLUE_RAMP = ['#cde2fb', '#b7d3f6', '#9ec5f4', '#86b6ef', '#6da7ec', '#5598e7', '#3987e5',
             '#2a78d6', '#256abf', '#1c5cab', '#184f95', '#104281', '#0d366b']
SEQ = LinearSegmentedColormap.from_list('seq_blue', BLUE_RAMP)
SEQ2 = plt.get_cmap('Oranges')
CATEGORICAL = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948']
OVERFLOW = '#c3c2b7'
UNRESOLVED = '#8c8b87'
INVALID_FACE = '#e4e3de'
INVALID_HATCH = '#52514e'
SAME_PARITY_FACE = '#f4f3ef'
TEXT_1 = '#0b0b0b'
TEXT_2 = '#52514e'
SURFACE = '#fcfcfb'

plt.rcParams.update({
    'figure.facecolor': SURFACE, 'axes.facecolor': SURFACE, 'savefig.facecolor': SURFACE,
    'axes.edgecolor': TEXT_2, 'axes.labelcolor': TEXT_1, 'xtick.color': TEXT_2,
    'ytick.color': TEXT_2, 'text.color': TEXT_1, 'font.size': 9, 'axes.titlesize': 10,
    'hatch.linewidth': 0.6,
})


def edges_lin(x):
    x = np.asarray(x, float)
    mid = 0.5 * (x[1:] + x[:-1])
    return np.concatenate([[x[0] - (mid[0] - x[0])], mid, [x[-1] + (x[-1] - mid[-1])]])


def edges_log(y):
    return 10 ** edges_lin(np.log10(np.asarray(y, float)))


def draw_status(ax, status, xe, ye):
    hatch_kw = dict(facecolor=INVALID_FACE, edgecolor=INVALID_HATCH, hatch='////', linewidth=0)
    for i in range(status.shape[0]):
        for j in range(status.shape[1]):
            w, h = xe[i + 1] - xe[i], ye[j + 1] - ye[j]
            if status[i, j] == 1:
                ax.add_patch(Rectangle((xe[i], ye[j]), w, h, facecolor=UNRESOLVED, linewidth=0))
            elif status[i, j] == 2:
                ax.add_patch(Rectangle((xe[i], ye[j]), w, h, **hatch_kw))


def status_legend_handles():
    return [Patch(facecolor=UNRESOLVED, label='E_B no resuelto (máximo ≤ 10×piso)'),
            Patch(facecolor=INVALID_FACE, edgecolor=INVALID_HATCH, hatch='////',
                  label='inválido (gap < 1e-8)')]


def heat(ax, grid_eta, grid_mu, Z, status, norm, cmap=SEQ):
    xe, ye = edges_lin(grid_eta), edges_log(grid_mu)
    m = ax.pcolormesh(xe, ye, np.ma.masked_invalid(Z).T, cmap=cmap, norm=norm, shading='flat')
    draw_status(ax, status, xe, ye)
    ax.set_yscale('log')
    ax.set_xlim(xe[0], xe[-1])
    ax.set_ylim(ye[0], ye[-1])
    ax.set_xlabel('η')
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    return m


def mark_max(ax, grid_eta, grid_mu, Z, label=True):
    if not np.isfinite(Z).any():
        return None
    i, j = np.unravel_index(np.nanargmax(Z), Z.shape)
    ax.plot(grid_eta[i], grid_mu[j], marker='*', markersize=11, markerfacecolor='none',
            markeredgecolor=TEXT_1, markeredgewidth=1.2, linestyle='none',
            label='máximo del panel' if label else None)
    return i, j


def save(fig, out_dir, name):
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(os.path.join(out_dir, name + '.png'), dpi=200, bbox_inches='tight')
    fig.savefig(os.path.join(out_dir, name + '.pdf'), bbox_inches='tight')
    plt.close(fig)


def fig_partitions(res, quantity, cbar_label, title, out_dir, name):
    partitions = res['meta']['partitions']
    E, M = res['grid_eta'], res['grid_mu']
    reds = {a: reduce_max(res, a, quantity, E, M) for a in partitions}
    logs = {a: np.log10(r['value']) for a, r in reds.items()}
    finite = np.concatenate([v[np.isfinite(v)] for v in logs.values()])
    norm = Normalize(vmin=np.floor(finite.min() * 2) / 2, vmax=np.ceil(finite.max() * 2) / 2)
    gmax = max(partitions, key=lambda a: np.nanmax(logs[a]) if np.isfinite(logs[a]).any() else -np.inf)

    fig, axes = plt.subplots(1, len(partitions), figsize=(3.0 * len(partitions) + 1.2, 3.6),
                             sharey=True, constrained_layout=True)
    for ax, a in zip(axes, partitions):
        m = heat(ax, E, M, logs[a], reds[a]['status'], norm)
        mark_max(ax, E, M, logs[a], label=(a == partitions[0]))
        tag = '  (máximo global)' if a == gmax else ''
        ax.set_title(f'a = {a}:  |M_A|={a}, |M_B|={8 - a}{tag}')
    axes[0].set_ylabel('μ')
    cb = fig.colorbar(m, ax=axes, shrink=0.9, pad=0.01)
    cb.set_label(cbar_label)
    handles = status_legend_handles() + [plt.Line2D([], [], marker='*', markersize=10, markerfacecolor='none',
                                                    markeredgecolor=TEXT_1, linestyle='none',
                                                    label='máximo del panel')]
    fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.12))
    fig.suptitle(title)
    save(fig, out_dir, name)
    return reds, logs


def pair_catalog(a):
    from itertools import combinations
    def ops(modes):
        return ([('bilinear', i) for i in combinations(modes, 2)]
                + [('quartic', i) for i in combinations(modes, 4)])
    A = ops(range(a))
    B = ops(range(a, 8))
    return A, B


def short(t, idx):
    return f"{TYPE_SHORT[t]}{''.join(str(i) for i in idx)}"


def fig_argmax(res, out_dir, a=4):
    E, M = res['grid_eta'], res['grid_mu']
    red = reduce_max(res, a, 'E_B', E, M)
    A, B = pair_catalog(a)
    canon = [(short(*oa), short(*ob)) for oa in A for ob in B if oa[0] != ob[0]]
    present = {(red['arg_A'][i, j], red['arg_B'][i, j])
               for i in range(len(E)) for j in range(len(M)) if red['status'][i, j] != 2}
    ordered = [p for p in canon if p in present]
    color = {p: (CATEGORICAL[k] if k < len(CATEGORICAL) else OVERFLOW) for k, p in enumerate(ordered)}
    code = {p: k + 1 for k, p in enumerate(ordered)}

    xe, ye = edges_lin(E), edges_log(M)
    fig, ax = plt.subplots(figsize=(8.6, 6.4), constrained_layout=True)
    for i in range(len(E)):
        for j in range(len(M)):
            st = red['status'][i, j]
            w, h = xe[i + 1] - xe[i], ye[j + 1] - ye[j]
            if st == 2:
                continue
            p = (red['arg_A'][i, j], red['arg_B'][i, j])
            face = color[p] if st == 0 else UNRESOLVED
            ax.add_patch(Rectangle((xe[i], ye[j]), w, h, facecolor=face, edgecolor=SURFACE, linewidth=1.0))
            ax.text(E[i], M[j], str(code[p]), ha='center', va='center', fontsize=6.5,
                    color='white' if st == 0 else TEXT_1)
    draw_status(ax, np.where(red['status'] == 2, 2, 0), xe, ye)
    ax.set_yscale('log')
    ax.set_xlim(xe[0], xe[-1])
    ax.set_ylim(ye[0], ye[-1])
    ax.set_xlabel('η')
    ax.set_ylabel('μ')
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_title(f'Par (σ_A, σ_B) que maximiza E_B, a = {a}  (número en la celda = par)')
    handles = [Patch(facecolor=color[p], label=f'{code[p]}:  σ_A = {p[0]},  σ_B = {p[1]}') for p in ordered]
    handles += status_legend_handles()
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False,
              title='b = 2i χχ (bilineal), q = 4 χχχχ (cuártico)\níndices = modos', title_fontsize=8)
    save(fig, out_dir, 'fig3_argmax_pair_a4')
    return ordered


def _pair_matrix(res, eta, mu, a):
    sel = ((~res['on_grid']) & np.isclose(res['eta'], eta, rtol=0, atol=1e-12)
           & np.isclose(res['mu'], mu, rtol=1e-12, atol=0) & (res['a'] == a))
    k = np.flatnonzero(sel)
    if k.size == 0:
        raise RuntimeError(f"no off-grid records at eta={eta}, mu={mu}, a={a}")
    A, B = pair_catalog(a)
    la = [short(*o) for o in A]
    lb = [short(*o) for o in B]
    Z = np.full((len(A), len(B)), np.nan)
    kind = np.zeros((len(A), len(B)), dtype=int)  # 0 opposite resolved, 1 opposite unresolved, 2 same parity
    for kk in k:
        ra = la.index(TYPE_SHORT[res['type_A'][kk]] + res['idx_A'][kk].replace('-', ''))
        rb = lb.index(TYPE_SHORT[res['type_B'][kk]] + res['idx_B'][kk].replace('-', ''))
        Z[ra, rb] = np.log10(res['E_B'][kk]) if res['E_B'][kk] > 0 else -np.inf
        if not res['opposite_parity'][kk]:
            kind[ra, rb] = 2
        elif not res['E_B_resolved'][kk]:
            kind[ra, rb] = 1
    return Z, kind, la, lb


def fig_pair_matrix(res, out_dir, a_star):
    points = [tuple(p) for p in res['meta']['extra_points_off_grid']]
    cols_a = [4] if a_star == 4 else [4, a_star]
    mats = {(p, a): _pair_matrix(res, p[0], p[1], a) for p in points for a in cols_a}
    opp_vals = np.concatenate([Z[(kind == 0) & np.isfinite(Z)] for Z, kind, _, _ in mats.values()])
    norm = Normalize(vmin=np.floor(opp_vals.min()), vmax=np.ceil(opp_vals.max()))
    floor_vals = np.concatenate([Z[kind == 2] for Z, kind, _, _ in mats.values()])
    floor_finite = floor_vals[np.isfinite(floor_vals)]

    panels = [(p, a) for p in points for a in cols_a]
    cell = 0.34
    n_cols_B = [len(mats[k][3]) for k in panels]
    n_rows_A = max(len(mats[k][2]) for k in panels)
    fig_w = sum(cell * w + 1.1 for w in n_cols_B) + 0.6
    fig_h = cell * n_rows_A + 3.2
    fig, axes = plt.subplots(1, len(panels), figsize=(fig_w, fig_h), squeeze=False,
                             gridspec_kw={'width_ratios': n_cols_B}, constrained_layout=True)
    for c, (p, a) in enumerate(panels):
        if True:
            ax = axes[0, c]
            Z, kind, la, lb = mats[(p, a)]
            shown = np.where(kind == 0, Z, np.nan)
            m = ax.pcolormesh(np.arange(len(lb) + 1), np.arange(len(la) + 1), np.ma.masked_invalid(shown),
                              cmap=SEQ, norm=norm, edgecolors=SURFACE, linewidth=1.0)
            for i in range(len(la)):
                for j in range(len(lb)):
                    if kind[i, j] == 0:
                        txt_c = 'white' if norm(Z[i, j]) > 0.55 else TEXT_1
                    else:
                        face = UNRESOLVED if kind[i, j] == 1 else SAME_PARITY_FACE
                        ax.add_patch(Rectangle((j, i), 1, 1, facecolor=face, edgecolor=SURFACE,
                                               hatch='....' if kind[i, j] == 2 else None, linewidth=1.0))
                        txt_c = TEXT_2
                    v = Z[i, j]
                    ax.text(j + 0.5, i + 0.5, f'{v:.1f}' if np.isfinite(v) else '−∞', ha='center',
                            va='center', fontsize=6, color=txt_c)
            ax.set_xticks(np.arange(len(lb)) + 0.5)
            ax.set_xticklabels(lb, rotation=90, fontsize=7)
            ax.set_yticks(np.arange(len(la)) + 0.5)
            ax.set_yticklabels(la, fontsize=7)
            ax.set_xlim(0, len(lb))
            ax.set_ylim(len(la), 0)
            ax.set_aspect('equal')
            ax.set_anchor('N')
            ax.set_xlabel('σ_B')
            ax.set_ylabel('σ_A')
            star = '\n(a del máximo global)' if a == a_star else '\n'
            ax.set_title(f'(η, μ) = ({p[0]:g}, {p[1]:g})\na = {a}{star}', fontsize=8.5)
    cb = fig.colorbar(m, ax=axes, orientation='horizontal', shrink=0.5, pad=0.02, aspect=40)
    cb.set_label('log10 E_B  (paridad Θ opuesta, resuelto)')
    floor_txt = (f'igual paridad Θ: E_B en el piso numérico, log10 E_B ∈ [{floor_finite.min():.0f}, '
                 f'{floor_finite.max():.0f}] (κ ≈ 0 por simetría); no resuelto'
                 if floor_finite.size else 'igual paridad Θ: E_B = 0 exacto')
    handles = [Patch(facecolor=SAME_PARITY_FACE, edgecolor=TEXT_2, hatch='....', label=floor_txt),
               Patch(facecolor=UNRESOLVED, label='paridad opuesta, E_B no resuelto')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 0.0), frameon=False, ncol=1)
    fig.suptitle('log10 E_B por par (σ_A, σ_B); valor anotado en cada celda')
    save(fig, out_dir, 'fig4_pair_matrix')


def fig_gap(res, out_dir):
    E, M = res['grid_eta'], res['grid_mu']
    gap = res['grid_gap']
    status = np.where(res['grid_valid'], 0, 2)
    Z = np.where(res['grid_valid'], np.log10(gap), np.nan)
    norm = Normalize(vmin=np.floor(np.nanmin(Z)), vmax=np.ceil(np.nanmax(Z)))
    fig, ax = plt.subplots(figsize=(5.6, 4.4), constrained_layout=True)
    m = heat(ax, E, M, Z, status, norm)
    ax.set_ylabel('μ')
    ax.set_title('log10(gap) del Hamiltoniano total, seed 7')
    cb = fig.colorbar(m, ax=ax)
    cb.set_label('log10(E1 − E0)')
    if (status == 2).any():
        ax.legend(handles=status_legend_handles()[1:], loc='upper left', frameon=False, fontsize=8)
    save(fig, out_dir, 'fig5_gap')


def fig_disorder(dis, out_dir):
    E, M = dis['grid_eta'], dis['grid_mu']
    seeds = list(dis['seeds'])
    maps, status = dis['log10_max_E_B'], dis['status']
    finite = maps[np.isfinite(maps)]
    norm = Normalize(vmin=np.floor(finite.min() * 2) / 2, vmax=np.ceil(finite.max() * 2) / 2)
    n = len(seeds) + 2
    fig, axes = plt.subplots(1, n, figsize=(2.75 * n + 1.5, 3.6), sharey=True, constrained_layout=True)
    for k, seed in enumerate(seeds):
        m = heat(axes[k], E, M, np.where(status[k] == 0, maps[k], np.nan), status[k], norm)
        mark_max(axes[k], E, M, np.where(status[k] == 0, maps[k], np.nan))
        axes[k].set_title(f'seed {seed}')
    fig.colorbar(m, ax=axes[:len(seeds) + 1], shrink=0.9, pad=0.01).set_label('log10 max E_B')
    incomplete = np.where(np.isfinite(dis['mean']), 0, 1)
    any_invalid = np.any(status == 2, axis=0)
    incomplete[any_invalid] = 2
    heat(axes[-2], E, M, dis['mean'], incomplete, norm)
    mark_max(axes[-2], E, M, dis['mean'])
    axes[-2].set_title('media (5 seeds)')
    s_norm = Normalize(vmin=0, vmax=np.nanmax(dis['std']))
    ms = heat(axes[-1], E, M, dis['std'], incomplete, s_norm, cmap=SEQ2)
    axes[-1].set_title('desviación (ddof=1)')
    fig.colorbar(ms, ax=axes[-1], shrink=0.9, pad=0.01).set_label('σ de log10 max E_B')
    axes[0].set_ylabel('μ')
    fig.legend(handles=status_legend_handles(), loc='lower center', ncol=2, frameon=False,
               bbox_to_anchor=(0.5, -0.12))
    fig.suptitle('Robustez de desorden, a = 4: log10(máx. sobre pares de paridad opuesta de E_B)')
    save(fig, out_dir, 'fig1_disorder_a4')


def _best_kappa_per_mu(res, a, mus):
    # Index of the opposite-parity pair with the largest |kappa| at each mu, for partition a.
    idx = []
    for mu in mus:
        m = np.flatnonzero((res['a'] == a) & np.isclose(res['mu'], mu, rtol=1e-12, atol=0))
        if m.size == 0:
            raise RuntimeError(f"no records at mu={mu}, a={a}")
        idx.append(int(m[np.argmax(np.abs(res['kappa'][m]))]))
    return np.array(idx)


def _line(ax, x, y, color, label, marker='o'):
    ax.plot(x, y, color=color, linewidth=2, marker=marker, markersize=3.5, label=label)


def _direct_label(ax, x, y, text, color):
    ok = np.isfinite(y)
    if ok.any():
        k = np.flatnonzero(ok)[-1]
        ax.annotate(text, (x[k], y[k]), xytext=(6, 0), textcoords='offset points', va='center',
                    fontsize=8, color=TEXT_1)


def plot_mu_figures(mu_path, dis_path, out_dir):
    res = load_results(mu_path)
    mus = res['fine_mu']
    partitions = res['meta']['partitions']

    # F6
    fig, ax = plt.subplots(figsize=(7.4, 4.6), constrained_layout=True)
    for k, a in enumerate(partitions):
        best = _best_kappa_per_mu(res, a, mus)
        y = np.log10(np.abs(res['kappa'][best]) / 2)
        _line(ax, mus, y, CATEGORICAL[k], f'a = {a}')
        j = int(np.argmax(y))
        ax.plot(mus[j], y[j], marker='o', markersize=9, markerfacecolor='none',
                markeredgecolor=TEXT_1, markeredgewidth=1.2, linestyle='none',
                label='μ* (máximo de la curva)' if k == 0 else None)
    ax.set_xscale('log')
    ax.set_xlabel('μ')
    ax.set_ylabel('log10( max_pares |κ| / 2 )')
    ax.set_title('Cota |κ|/2 del mejor par de paridad opuesta, por partición (seed 7)')
    ax.grid(True, which='major', color='#e4e3de', linewidth=0.6)
    ax.legend(frameon=False, fontsize=8, loc='lower right')
    save(fig, out_dir, 'fig6_kappa_bound_vs_mu')

    # F7
    fig, ax = plt.subplots(figsize=(7.0, 4.4), constrained_layout=True)
    found = res['fine_eta_c_found']
    _line(ax, mus[found], res['fine_eta_c'][found], CATEGORICAL[0], 'η_c, μ fino (40)')
    gf = res['grid_eta_c_found']
    ax.plot(res['grid_mu'][gf], res['grid_eta_c'][gf], linestyle='none', marker='s', markersize=7,
            markerfacecolor='none', markeredgecolor=CATEGORICAL[1], markeredgewidth=1.4,
            label='η_c, grid original (16)')
    eta_max = res['meta']['tolerances']['eta_c_range'][1]
    nf_mu = np.concatenate([mus[~found], res['grid_mu'][~gf]])
    if nf_mu.size:
        ax.plot(nf_mu, np.full(nf_mu.size, eta_max), linestyle='none', marker='^', markersize=7,
                color=UNRESOLVED, label=f'sin cruce en [0, {eta_max:g}] (η_c > {eta_max:g})')
    ax.axhline(1.0, color=TEXT_2, linewidth=1, linestyle='--')
    ax.annotate('η = 1: por encima, SYK de R con signo invertido (apéndice)', (1.0, 1.0),
                xycoords=('axes fraction', 'data'), xytext=(-4, -12), textcoords='offset points',
                ha='right', fontsize=8, color=TEXT_2)
    ax.set_xscale('log')
    ax.set_xlabel('μ')
    ax.set_ylabel('η_c')
    ax.set_title('Primer cruce de niveles: |⟨g(0)|g(η)⟩| deja de ser 1 (seed 7)')
    ax.grid(True, which='major', color='#e4e3de', linewidth=0.6)
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    save(fig, out_dir, 'fig7_eta_c_vs_mu')

    # F8
    tags = (('eta0', 'η = 0'), ('eta1', 'η = 1'), ('etac', 'η = η_c − δ'))
    fig, axes = plt.subplots(1, len(partitions), figsize=(3.1 * len(partitions), 3.8), sharey=True,
                             constrained_layout=True)
    for ax, a in zip(axes, partitions):
        best = _best_kappa_per_mu(res, a, mus)
        for k, (tag, lab) in enumerate(tags):
            y = res[f'ratio_{tag}'][best]
            ok = res[f'resolved_{tag}'][best] & np.isfinite(y)
            yy = np.where(ok, y, np.nan)
            _line(ax, mus, yy, CATEGORICAL[k], lab if a == partitions[0] else None)
            bad = (~res[f'resolved_{tag}'][best]) & np.isfinite(y)
            if bad.any():
                ax.plot(mus[bad], y[bad], linestyle='none', marker='x', color=UNRESOLVED,
                        label='E_B no resuelto' if a == partitions[0] and k == 0 else None)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_title(f'a = {a}')
        ax.set_xlabel('μ')
        ax.grid(True, which='major', color='#e4e3de', linewidth=0.6)
    axes[0].set_ylabel('E_B / (|κ|/2)')
    fig.legend(loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.1))
    fig.suptitle('Fracción de la cota |κ|/2 alcanzada; par = argmax |κ| en cada μ. '
                 'Sin punto en η_c − δ donde no hay cruce en [0, 3]')
    save(fig, out_dir, 'fig8_ratio_vs_mu')

    # F9
    if dis_path and os.path.exists(dis_path):
        dis = load_results(dis_path)
        seeds = dis['meta']['seeds']
        parts = dis['meta']['partitions']
        mus_d = np.asarray(dis['meta']['mus'])
        fig, axes = plt.subplots(1, len(parts), figsize=(5.4 * len(parts), 4.2), sharey=True,
                                 constrained_layout=True)
        for ax, a in zip(axes, parts):
            for k, seed in enumerate(seeds):
                sub = {f: dis[f][dis['seed'] == seed] for f in ('mu', 'a', 'kappa')}
                best = _best_kappa_per_mu(sub, a, mus_d)
                y = np.log10(np.abs(sub['kappa'][best]) / 2)
                _line(ax, mus_d, y, CATEGORICAL[k], f'seed {seed}')
                j = int(np.argmax(y))
                ax.plot(mus_d[j], y[j], marker='o', markersize=9, markerfacecolor='none',
                        markeredgecolor=TEXT_1, markeredgewidth=1.2, linestyle='none',
                        label='μ* de cada seed' if k == 0 else None)
            ax.set_xscale('log')
            ax.set_xlabel('μ')
            ax.set_title(f'a = {a}')
            ax.grid(True, which='major', color='#e4e3de', linewidth=0.6)
        axes[0].set_ylabel('log10( max_pares |κ| / 2 )')
        axes[-1].legend(frameon=False, fontsize=8, loc='lower right')
        fig.suptitle('Robustez de desorden de la cota |κ|/2 (η = 0; κ no depende de η bajo η_c)')
        save(fig, out_dir, 'fig9_kappa_bound_disorder')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--results', default=os.path.join('results', 'qet_scan_seed7.npz'))
    p.add_argument('--disorder', default=os.path.join('results', 'qet_scan_disorder_a4.npz'))
    p.add_argument('--mu-fine', default=os.path.join('results', 'qet_scan_mu_fine_seed7.npz'))
    p.add_argument('--mu-disorder', default=os.path.join('results', 'qet_scan_mu_fine_disorder.npz'))
    p.add_argument('--only-mu', action='store_true')
    p.add_argument('--out', default='figures')
    args = p.parse_args()
    if os.path.exists(args.mu_fine):
        plot_mu_figures(args.mu_fine, args.mu_disorder, args.out)
    if args.only_mu:
        return

    res = load_results(args.results)
    reds, logs = fig_partitions(res, 'E_B', 'log10 max E_B', 'log10(máx. sobre pares de paridad opuesta de E_B), seed 7',
                                args.out, 'fig1_max_EB')
    fig_partitions(res, 'efficiency', 'log10 max E_B/E_A',
                   'log10(máx. sobre pares de paridad opuesta de E_B/E_A), seed 7', args.out, 'fig2_max_efficiency')
    fig_argmax(res, args.out, a=4)
    a_star = max(logs, key=lambda a: np.nanmax(logs[a]) if np.isfinite(logs[a]).any() else -np.inf)
    fig_pair_matrix(res, args.out, a_star)
    fig_gap(res, args.out)
    if os.path.exists(args.disorder):
        fig_disorder(load_results(args.disorder), args.out)


if __name__ == '__main__':
    main()
