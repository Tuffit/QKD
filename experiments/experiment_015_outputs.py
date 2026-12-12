"""Report and plot for the matched operator-growth comparison."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


COLORS={'SYK':'#14658C','quadratic':'#AF4C34','decoupled':'#367B64'}


def select(rows,**filters):
    return [r for r in rows if all(r[k]==v for k,v in filters.items())]


def fmt(x):
    return f'{x:.6g}'


def plot(output,growth,reads):
    fig,axes=plt.subplots(2,2,figsize=(10.3,7.15),layout='constrained')
    fig.suptitle('Operator growth and timed release on the matched pad rail',fontweight='bold')
    fields=('outside_initial_degree','mean_even_Bob_commutator','pad_D_region_I','fixed_decode_1000')
    titles=('Encoder weight outside degree four','Encoder commutators with Bob’s bilinears',
            'Restricted pad trace distance','Fixed autonomous decoding')
    for i,(ax,field,title) in enumerate(zip(axes.flat,fields,titles)):
        for kind,color in COLORS.items():
            data=select(growth if i<2 else reads,dynamics=kind,seed=7)
            if i<2:
                data=select(data,operator='q0123')
            ax.plot([r['clock'] for r in data],[r[field] for r in data],'.-',ms=2.5,color=color,label=kind)
        ax.set(title=title,xlabel=r'$Jt/\hbar$')
        ax.set_ylabel('Probability' if i==3 else ('Distance' if i==2 else 'Normalized weight'))
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#DDE8EB',lw=.7)
    release=axes[1,1]
    release.axhline(.95,color='#566E73',ls=':',lw=1)
    release.axvspan(4.475,5.575,color=COLORS['SYK'],alpha=.08)
    release.axvspan(14.25,14.75,color=COLORS['quadratic'],alpha=.1)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=3,frameon=False)
    fig.savefig(output/'experiment_015_operator_growth.png',dpi=300,facecolor='white')
    plt.close(fig)


def save(output,growth,reads,summary,checks):
    with plt.rc_context({'font.size':10,'axes.spines.top':False,'axes.spines.right':False}):
        plot(output,growth,reads)
    syk,quad=summary[:2]
    controls=[r for r in growth if r['dynamics']=='quadratic']
    lines=[
        '# Experiment 015 — Operator growth in coupled SYK and its quadratic control',
        '',
        '**Growth in Majorana degree is unnecessary for the observed timed release.** In the matched quadratic system the encoder remains at its original degree, acquires support in Bob’s region, and gives a reliable second release window. The interacting system changes its degree distribution and reaches the tested release window earlier. This comparison separates growth in operator size from spatial propagation and from state-dependent decoding.',
        '',
        '## Matched comparison',
        '',
        r'The 16-Majorana release rail uses the archived matched-support encoding and initial states. These are held fixed across the seed-matched interacting, quadratic and decoupled Hamiltonians. The main run uses disorder seed 7. Seeds 1301 and 1302 are spot checks. The original quadratic control retains the paired inter-side coupling and adds nearest-neighbor bilinear terms. Bob’s pad readout is the even algebra on $(12,13,14,15)$, with a separate full-right comparison in the readout table. Time is $Jt/\hbar$. The frozen, key-blind two-rail decoder and 1,000-trial count rule reproduce the earlier release calculation. Each plotted point is a numerical sample.',
        '',
        '| Model | Release window | Minimum fixed correctness | q0123 weight outside degree 4 at release onset | q0123 weight touching Bob I at onset | Pad trace distance at onset |',
        '|---|---|---:|---:|---:|---:|',
    ]
    for row in summary:
        window='—' if row['dynamics']=='decoupled' else f'{fmt(row["start"])}–{fmt(row["end"])}'
        lines.append(f'| {row["dynamics"]} | {window} | {fmt(row["minimum_fixed_decode"])} | '
                     f'{fmt(row["release_off_degree"])} | {fmt(row["release_Bob_touch"])} | {fmt(row["release_pad_D"])} |')
    lines.extend([
        '',
        f'At the SYK lock endpoint 0.575, q0123 has mean size {fmt(syk["early_size"])} and off-degree weight {fmt(syk["early_off_degree"])} while the pad is still weakly distinguishable. At the SYK and quadratic release onsets the q0123 weights lying wholly inside Bob I are {fmt(syk["release_inside_Bob"])} and {fmt(quad["release_inside_Bob"])} respectively. The decoded information depends on the initial states and accessible effects, so neither the entire-basis size nor either support weight alone is a decoding metric. In decoupled SYK the left encoders can grow in degree within their own side without acquiring right support or releasing the pad.',
        '',
        '## Diagnostics and checks',
        '',
        r'The repository Majoranas are normalized to $\gamma_j=\sqrt2\,\chi_j$. Expand each evolved operator in Hermitian products $\Gamma_S=i^{|S|(|S|-1)/2}\prod_{j\in S}\gamma_j$ and use $\operatorname{Tr}(A^\dagger B)/d$ as the operator inner product. Degree-$k$ weight is $\sum_{|S|=k}|c_S|^2$. The code computes all coefficients exactly up to floating-point error with a Walsh transform of matrix elements at each Pauli displacement. The left q0123 and b03 encoders use forward conjugation, and b1213 on Bob’s side uses Heisenberg conjugation. These are infinite-temperature operator diagnostics. [Operator growth in SYK](https://arxiv.org/abs/1802.02633)',
        '',
        r'For an even Clifford word, the normalized squared commutator with a single Majorana equals one if the index is in the word and zero otherwise. With a bilinear probe it equals one if the word intersects the pair in one index. Orthogonality gives both commutators as sums of the measured weights. The single-Majorana statistic is an operator diagnostic. The even bilinear probes are physically within the receiver algebra. The trace-distance curves use the actual encoded states and the same even algebra. The readout table separately records squared differences in bilinear and quartic moments of the reduced pad states.',
        '',
        r'For a quadratic Hamiltonian $U\gamma_i U^\dagger=\sum_j R_{ji}\gamma_j$ with real orthogonal $R$. Antisymmetrized products of $k$ distinct columns transform with the $k$th exterior power of $R$, so operator degree is conserved. The run independently integrates the one-body generator and compares its minors with the full Clifford expansion. [Fermionic linear optics](https://arxiv.org/abs/quant-ph/0404180)',
        '',
        f'The maximum quadratic off-degree weight over all sampled probes and seeds is {fmt(max(x["outside_initial_degree"] for x in controls))}. The largest validation residual is {fmt(max(checks.values()))}. Checks cover basis normalization, Parseval, parity, the squared-commutator identity, the quadratic exterior-power solution, decoupled side locality and the archived decoder minima.',
        '',
        '## Interpretation',
        '',
        f'The two coupled models have different Hamiltonian scales. Their centered RMS energies are {fmt(syk["rms_energy"])} and {fmt(quad["rms_energy"])} in repo units. The growth table includes both the physical clock and its RMS-energy rescaling. The earlier SYK release in these configurations therefore does not isolate a causal contribution from operator growth. The finite-size comparison establishes that degree growth and release are distinct in this model. It supplies neither a computational lower bound for interacting SYK nor a physical preparation certificate for escrow.',
        '',
        'Run `python -m experiments.experiment_015_operator_growth` to regenerate the three tables and figure. The metadata lists residuals and scope.',
        '',
    ])
    (output/'experiment_015_report.md').write_text('\n'.join(lines),encoding='utf-8')
