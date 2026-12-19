"""Experiment 024 figures. Plotting conversions never feed back into validation."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
from experiments.experiment_024_enclosure import Cut, S, T

INK, TEAL, RED, BLUE = "#16344a", "#007363", "#bd431b", "#21659a"
MUTED, PLUM, GOLD = "#6d7783", "#7954a2", "#986b17"
STYLE = dict(general=("Locality", MUTED, ":"), factorial=("018 factorial", BLUE, "--"),
             integral=("Cut integral", GOLD, "-."), parity=("Dyson parity", PLUM, "--"),
             source=("Fixed occupation", TEAL, "-"), passive=("Exact passive", INK, ":"))


def canvas(title, columns=1, diagram=False):
    fig, axes = plt.subplots(1, columns, figsize=(9.4, 3.45 if diagram else 4.6), layout="constrained")
    fig.suptitle(title, fontsize=15, weight="bold", color=INK)
    for ax in np.atleast_1d(axes):
        if diagram:
            ax.set(xlim=(0, 10), ylim=(0, 4))
            ax.axis("off")
        else:
            ax.set_axisbelow(True)
            ax.grid(axis="y", alpha=.19)
    return fig, axes


def label(ax, x, y, s, color=INK, size=11):
    ax.text(x, y, s, ha="center", va="center", color=color, fontsize=size, linespacing=1.55)


def box(ax, x, y, w, h, s, color):
    ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=.05,rounding_size=.11",
                                fc=color+"0e", ec=color, lw=1.4))
    label(ax, x, y, s, color)


def arrow(ax, a, b):
    ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="-|>", lw=1.6, color=INK))


def geometry(_):
    f, ax = canvas("Only the terminal cell connects to the receiver", diagram=True)
    ax.axvspan(.2, 7.42, ymin=.21, ymax=.87, color="#e5f3f0")
    ax.axvspan(7.54, 9.8, ymin=.21, ymax=.87, color="#fdf0e9")
    label(ax, 3.8, 3.08, r"Protected cells  $1,\ldots,L-1$", TEAL)
    label(ax, 8.68, 3.08, "Receiver", RED)
    for i, y in enumerate((2.42, 1.62)):
        ax.plot([1, 6.8], [y, y], color=TEAL, lw=2)
        ax.plot([6.8, 8.25], [y, y], ls="--", color=RED, lw=2)
        for x in np.linspace(1, 8.25, 6):
            ax.scatter(x, y, s=130, color=(TEAL if x < 7 else RED) if i == 0 or x > 1 else "white",
                       edgecolor=TEAL if x < 7 else RED, linewidth=1.5, zorder=5)
        label(ax, .57, y, str(i))
    label(ax, 9.12, 2, "private\nmemory", RED, 10)
    label(ax, 1.12, 1.06, "source", TEAL, 10)
    label(ax, 6.52, 1.06, r"$L-1$", TEAL)
    label(ax, 8.25, 1.06, r"$L$", RED)
    ax.plot([7.48]*2, [.85, 3.47], lw=1.25, color=RED, ls=":")
    label(ax, 5, .36, r"The comparison removes the dashed bridge only.   $g_j=2|J_j|$  on the full Fock space.")
    return f


def decomposition(_):
    f, ax = canvas("The cut evolution separates the source coefficient", diagram=True)
    box(ax, 1.8, 2.05, 3.1, 1.38, "Protected evolution\n"+r"$V=e^{-iH_{\rm cut}s/\hbar}$", BLUE)
    box(ax, 6.98, 2.94, 5.35, 1.27, r"$W(s)$   •   logical source"+"\n"+
        r"$J_{L-1} f_L(s)\sum_r b_r^\dagger c_{1r}+\mathrm{h.c.}$", PLUM)
    box(ax, 6.98, 1.15, 5.35, 1.22, r"$H_{\rm ref}(s)$   •   common exterior"+"\n"+
        "Other modes, controls, records and memory", TEAL)
    arrow(ax, (3.42, 2.16), (4.21, 2.93))
    arrow(ax, (3.42, 1.91), (4.21, 1.17))
    label(ax, 1.82, .76, r"$H'=H_{\rm ref}+W$", INK, 13)
    return f


def sectors(_):
    f, ax = canvas("Source parity removes interference after the source is traced out", diagram=True)
    box(ax, 1.3, 2.15, 2.2, 1.24, "Input\n"+r"$P=-1$", BLUE)
    box(ax, 5, 3, 3.35, 1.21, "Even insertions\n"+r"$P=-1$   •   $|10\rangle, |01\rangle$", TEAL)
    box(ax, 5, 1.32, 3.35, 1.21, "Odd insertions\n"+r"$P=+1$   •   $|00\rangle, |11\rangle$", PLUM)
    box(ax, 8.73, 2.15, 2.12, 1.33, "Reduced state\n"+r"$\rho_e+\rho_o$", INK)
    for y in (3, 1.32):
        arrow(ax, (2.52, 2.15), (3.23, y))
        arrow(ax, (6.77, y), (7.57, 2.15))
    label(ax, 5, .26, r"$\mathrm{Tr}_{\rm source}(U_e\rho U_o^\dagger)=0$   for every retained record and memory observable")
    return f


def line(ax, x, y, key):
    name, color, style = STYLE[key]
    ax.plot(x, y, style, color=color, label=name, lw=2.4 if key == "source" else 1.9)


def propagation(data):
    f, ax = canvas("The path majorant loses precision before the mirror")
    rows = [r for r in data["propagation"] if r["L"] == 64 and 20 <= r["time"] <= 100]
    t = np.array([r["time"] for r in rows])
    ax.semilogy(t, np.sqrt(63)*(t/64)**62, ls="--", color=BLUE, lw=2, label="Factorial majorant")
    ax.semilogy(t, [r["abs_f_plot"] for r in rows], color=TEAL, lw=2.3,
                label=r"Cut amplitude $|f_{64}|$ (enclosure center)")
    ax.axhline(1, ls=":", color=MUTED)
    ax.set(xlabel="Elapsed time", ylabel="Amplitude magnitude")
    ax.legend()
    return f


def certificates(_):
    f, ax = canvas("Pairwise distance for the uncoded register set")
    t = np.linspace(48, 78, 400)
    cut = Cut(64, 79)
    e = np.array([cut.energy(round(s*T))[1]/S for s in t])
    for k, y in dict(factorial=1542*(t/64)**63, integral=1542*e,
                     parity=1542*np.sinh(2*e)**2, source=3084*e**2,
                     passive=-np.expm1(771*np.log1p(-np.sin(t/64)**126))).items():
        line(ax, t, np.minimum(1., y), k)
    ax.axhline(.02, color=RED, ls=":", label="Target 0.02")
    ax.set(yscale="log", ylim=(1e-8, 1.6), xlabel="Elapsed time", ylabel="Pairwise trace distance")
    ax.legend(loc="lower right", ncol=2)
    return f


def gap(data):
    f, ax = canvas("Distance to the passive threshold shrinks in both configurations")
    keys = ["general", "factorial", "integral", "parity", "source"]
    for config, off, color in (("A", -.19, BLUE), ("B", .19, TEAL)):
        p = {r["method"]: float(r["lo_pct"]) for r in data["integrated"] if r["config"] == config}
        bars = ax.barh(np.arange(5)+off, [p["passive"]-p[k] for k in keys], .33,
                       color=color, label="Uncoded" if config == "A" else "Extended Hamming")
        ax.bar_label(bars, fmt="%.2f", padding=4)
    ax.set(yticks=np.arange(5), yticklabels=[STYLE[k][0] for k in keys], xlim=(0, 68),
           xlabel="Passive threshold minus guaranteed active duration (percentage points)")
    ax.legend()
    return f


def short_time(_):
    f, ax = canvas("Fixed source occupation doubles the small-time exponent")
    t = np.geomspace(.025, 1, 180)
    cut = Cut(4, 2)
    e = np.array([cut.energy(round(s*T))[1]/S for s in t])
    line(ax, t, 2*e, "integral")
    line(ax, t, 2*np.sinh(2*e)**2, "parity")
    line(ax, t, 4*e**2, "source")
    line(ax, t, np.sin(t/4)**6, "passive")
    label(ax, .092, 1.3e-4, r"$t^3$", GOLD, 13)
    label(ax, .12, 2e-10, r"$t^6$", TEAL, 13)
    ax.set(xscale="log", yscale="log", xlabel="Elapsed time  •  L = 4, M = 1", ylabel="Pairwise distance")
    ax.legend(loc="lower right")
    return f


def strategies(data):
    f, axes = canvas("Achievable receiver distances and upper bounds", 2)
    for ax, n in zip(axes, (2, 4)):
        rows = [r for r in data["attacks"] if r["L"] == n and r["M"] == 1]
        t = [r["t"] for r in rows]
        line(ax, t, [r["source_cap_plot"] for r in rows], "source")
        line(ax, t, [r["passive_est"] for r in rows], "passive")
        ax.scatter(t, [r["D_est"] for r in rows], c=RED, marker="^", label="Best tested (estimate)", zorder=5)
        if n == 2:
            ax.scatter([r["t"] for r in data["strategy"]], [r["finite_cap_certified"] for r in data["strategy"]],
                       edgecolors=PLUM, facecolors="none", marker="s", s=56, label="One-slot dual cap")
        ax.set(xlabel="Elapsed time", title=f"L = {n}   •   one chain", ylim=(-.03, 1.08))
        ax.legend(loc="lower right" if n == 2 else "upper left")
    axes[0].set_ylabel("Pairwise distance")
    return f


def sweep(data, length):
    f, ax = canvas("Coverage across chain lengths" if length else "Coverage under joint boundary access")
    key, fixed, val = ("L", "M", 771) if length else ("M", "L", 64)
    rows = [r for r in data["scaling"] if r[fixed] == val and r["epsilon"] == .02]
    x = [r[key] for r in rows]
    for k in STYLE:
        line(ax, x, [float(r[k+"_lo_pct"]) for r in rows], k)
    ax.scatter(x, [r["best_tested_pct_est"] for r in rows], marker="v", s=30, color=RED,
               label="Memory probe (estimate)", zorder=5)
    ax.set(xscale="log", xlabel=("Chain length  •  M = 771" if length else "Differing chains  •  L = 64"),
           ylabel="First threshold / scheduled time (%)", ylim=(0, 111))
    ax.set_xticks(x, [str(v) for v in x], rotation=20)
    ax.legend(ncol=4, loc="upper center")
    return f


def uncertainty(data):
    f, ax = canvas("Cumulative integral uncertainty through the mirror")
    for n, color in zip((16, 64, 128, 256), (GOLD, BLUE, PLUM, TEAL)):
        rows = [r for r in data["integrals"] if r["L"] == n and 0 < r["time"] <= n*np.pi/2]
        ax.semilogy([200*r["time"]/(np.pi*n) for r in rows],
                    [r["width_units"]/S for r in rows], color=color, label=f"L = {n}", lw=2)
    ax.set(xlabel="Elapsed fraction of scheduled time (%)", ylabel=r"Width of the $E_L$ enclosure")
    ax.legend()
    return f


def timeline(data):
    f, ax = canvas("The guaranteed window grows while scheduled release stays fixed")
    for i, r in enumerate(data["integrated"]):
        if r["method"] not in ("factorial", "source"):
            continue
        y = (3 if r["config"] == "A" else 1) - int(r["method"] == "source")
        t = float(r["lo_pct"])
        ax.barh(y, 100, color="#edf1f4", height=.52)
        ax.barh(y, t, color=STYLE[r["method"]][1], height=.52)
        label(ax, t-5, y, f"{t:.2f}%", "white", 10)
    for y, m in ((2.5, 771), (.5, 1548)):
        w = next(r for r in data["witnesses"] if (r["L"], r["M"], r["epsilon"]) == (64, m, .02))
        ax.vlines(float(w["upper_pct"]), y-.8, y+.8, color=RED, lw=2.3,
                  label="Verified receiver witness" if m == 771 else None)
    ax.axvline(100, color=INK, ls=":", lw=2, label="Scheduled mirror")
    ax.set(yticks=range(4), yticklabels=["Hamming  •  024", "Hamming  •  018", "Uncoded  •  024",
            "Uncoded  •  018"], xlim=(0, 103), ylim=(-.65, 4.35), xlabel="Physical exposure / scheduled time (%)")
    ax.legend(ncol=2, loc="upper center")
    return f


def render(data, output):
    folder = output/"experiment_024_figures"
    folder.mkdir(exist_ok=True)
    files = []
    with plt.rc_context({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10,
                         "legend.fontsize": 9, "axes.titlecolor": INK, "pdf.fonttype": 42}):
        jobs = [geometry, decomposition, sectors, propagation, certificates, gap, short_time,
                strategies, "length", "budget", uncertainty, timeline]
        for i, job in enumerate(jobs, 1):
            name, fig = (job, sweep(data, job == "length")) if isinstance(job, str) else (job.__name__, job(data))
            for ext in ("pdf", "png"):
                path = folder/f"{i:02}_{name}.{ext}"
                fig.savefig(path, dpi=300, metadata={"CreationDate": None} if ext == "pdf" else None)
                files.append(path.relative_to(output).as_posix())
            plt.close(fig)
    return files
