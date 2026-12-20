"""Vector diagrams and matching 300 dpi spin validation plots."""
import math
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
from experiments.experiment_024_enclosure import S, T, Cut
from experiments.experiment_024b_controls import probe_formula

INK, TEAL, GOLD, RED, BLUE, GREY = "#142e47", "#00776b", "#86561b", "#b9431b", "#2c5ca9", "#5b6979"
PALE = "#e9eef4"


def frame(title, n=1, diagram=False):
    fig, axes = plt.subplots(1, n, figsize=(10.8, 4.8), layout="constrained")
    fig.suptitle(title, weight="bold", color=INK, size=16)
    for ax in np.atleast_1d(axes):
        if diagram:
            ax.set(xlim=(0, 12), ylim=(0, 5))
            ax.axis("off")
        else:
            ax.set_axisbelow(True)
            ax.grid(axis="y", alpha=.21)
    note = ("Exact model identities    /    No simulated values or fitted optima" if diagram else
            "Solid teal   theorem      •      Blue diamonds   verified endpoints or caps      •      "
            "Warm marks   numerical samples      •      Shading   unresolved range")
    fig.supxlabel(note, color=GREY, size=9)
    return fig, axes


def label(ax, x, y, s, color=INK, size=11):
    ax.text(x, y, s, ha="center", va="center", color=color, fontsize=size, linespacing=1.45)


def panel(ax, x, y, w, h, msg, color):
    ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=.04,rounding_size=.09",
                                ec=color, facecolor=color+"0c", linewidth=1.4))
    label(ax, x, y, msg, color)


def arrow(ax, x, y, u, v, color=INK):
    ax.annotate("", xy=(u, v), xytext=(x, y), arrowprops=dict(arrowstyle="-|>", lw=1.5, color=color))


def architecture(_):
    f, ax = frame("Same transport profile, different local operator algebras", diagram=True)
    for row, title, text, color in [(3.95, "F   Fermions", "Even joint lab", BLUE),
                                     (2.56, "Q   Mapped qubits", "Ordinary lab", GOLD),
                                     (1.17, "S   Local spins", "Ordinary lab", TEAL)]:
        label(ax, 1.32, row, title, color)
        label(ax, 10.63, row, text)
        for sign in (-1, 1):
            y = row+sign*.23
            ax.plot([2.85, 8.85], [y, y], color=color, lw=1.45)
            for j in range(6):
                ax.scatter(2.85+1.2*j, y, s=84, edgecolors=color, linewidths=1.5,
                           facecolors=color if j == 0 and sign == 1 else "white", zorder=4)
        if color == GOLD:
            for j in range(5):
                label(ax, 3.45+1.2*j, row, "Z", GOLD, 9)
    ax.plot([8.5]*2, [.61, 4.48], ls="--", color=GREY)
    for x, s in ((2.85, "source"), (5.55, "protected prefix"), (8.85, "terminal")):
        label(ax, x, 4.72, s, GREY, 10)
    arrow(ax, 7.7, .56, 2.81, .56, TEAL)
    label(ax, 5.27, .22, "S    Reverse ordering on each protected rail only", TEAL, 10)
    return f


def reference(_):
    f, ax = frame("Only the source coefficient enters the perturbation", diagram=True)
    panel(ax, 2.1, 2.55, 3.8, 1.72, "Cut at the last link\n"+
          r"$V_c^\dagger \sigma^-_{d,r} V_c$"+"\n"+r"$=\sum_k F_{dk}\,a_{k,r}$", INK)
    panel(ax, 8.3, 3.68, 6.15, 1.53, "Source term   •   k = 1\n"+
          r"$J_d f_L\,\sigma^-_{1,r}\,(\prod_{\ell=2}^d Z_{\ell,r})\,\sigma^+_{L,r} + \mathrm{h.c.}$", BLUE)
    panel(ax, 8.3, 1.51, 6.15, 1.53, r"Reference   •   $k>1$  and the entire receiver lab"+"\n"+
          r"$H_{\rm ref}=I_A\otimes H_R(s)$", TEAL)
    arrow(ax, 4.12, 2.8, 5.1, 3.62)
    arrow(ax, 4.12, 2.3, 5.1, 1.55)
    label(ax, 6, .27, "No protected string is applied to a receiver gate.   Both rails use the same cut amplitude.", GREY)
    return f


def source_column(_):
    f, ax = frame("The two possible source transitions end in orthogonal states", diagram=True)
    panel(ax, 1.6, 2.52, 2.7, 1.48, "Logical source\n"+r"$|10\rangle$ or $|01\rangle$", INK)
    for y, s, c in ((3.68, "Remove occupied rail\n"+r"$|00\rangle$", BLUE),
                    (1.36, "Fill empty rail\n"+r"$|11\rangle$", TEAL)):
        panel(ax, 5.59, y, 3.02, 1.55, s, c)
        arrow(ax, 3.03, 2.52, 3.96, y)
        arrow(ax, 7.21, y, 8.35, 2.52)
    panel(ax, 10.13, 2.52, 3.34, 2.27, "Squared norms add\n"+
          r"$\|G B_b\|^2\leq 2\lambda^2$"+"\n"+r"$B_b^\dagger G B_b=0$", TEAL)
    label(ax, 6, .27, "This argument uses the input column and the source trace.   Bob may mix excitation sectors.", GREY)
    return f


def cap(n, times):
    cut = Cut(n, math.ceil(max(times)))
    return np.minimum(1., np.array([4*(cut.energy(int(x*T))[1]/S)**2 for x in times]))


def comparison(data):
    f, axes = frame("Matched samples and the common active-distance bound", 2)
    for n, ax in zip((2, 4), axes):
        g = [r for r in data["comparison"] if r["L"] == n and r["M"] == 1]
        x = np.array([r["t"] for r in g])
        u = np.linspace(.001, 3., 180)
        p = np.sin(u/n)**(2*n-2)
        b = cap(n, u)
        ax.fill_between(u, p, b, color=PALE)
        ax.plot(u, b, color=TEAL, label="Universal cap")
        ax.plot(u, p, ":", color=INK, label="Passive")
        for key, marker, color, name in (("S", "^", RED, "Spin samples"), ("F", "o", GOLD, "024 samples")):
            ax.scatter(x, [r[key+"_best_est"] for r in g], marker=marker, s=43, linewidth=1.4,
                       edgecolor=color, facecolor="none" if key == "F" else color, label=name, zorder=4)
        if n == 2:
            ax.scatter([r["t"] for r in data["duals"]], [r["finite_upper"] for r in data["duals"]],
                       marker="D", c=BLUE, s=24, label="Midpoint only", zorder=5)
        ax.set(xlabel="Elapsed time", ylabel="Trace distance", title=f"L = {n}   •   one chain",
               ylim=(0, 1.08 if n == 2 else .57))
        ax.legend(loc="lower right" if n == 2 else "upper left")
    return f


def parity_controls(data):
    f, ax = frame("Terminal parity changes are allowed in the spin model")
    rows = [r for r in data["controls"] if r["family"] == "ordinary" and r["terminal_parity_commutator"] > 1e-9]
    groups = [("X / Y", ("X", "Y")), ("Hadamard", ("Hadamard", "initial_superposition")),
              ("Rotations", ("rotation", "controlled_rotation")), ("Logic", ("CNOT", "full_pair")),
              ("Memory", ("neutral_swap",)), ("Feedback", ("feedback", "repeated_X_basis")),
              ("Full lab", ("full_lab_",))]
    for i, (_, names) in enumerate(groups):
        r = [v for v in rows if v["circuit"] in names or ("full_lab_" in names and v["circuit"].startswith("full_lab_"))]
        vals = np.array([v["S_est"]/v["upper_plot"] for v in r])
        ax.scatter(i+.21*np.sin(np.arange(len(vals))*2.4), vals, s=16, alpha=.48, c=RED)
        ax.plot([i-.26, i+.26], [np.median(vals)]*2, lw=2, color=GOLD)
    ax.axhline(1, color=TEAL, lw=2)
    ax.set(xticks=range(len(groups)), xticklabels=[x[0] for x in groups], ylim=(-.035, 1.1),
           ylabel="Spin distance / clipped universal bound", xlabel="Individual validations across devices and deadlines   •   bars show medians")
    return f


def brackets(data):
    f, axes = frame("A verified interval for the end of hiding at distance 0.02", 2)
    for row, ax in zip(data["integrated"][-2:], axes):
        m = row["M"]
        x = np.linspace(70., 75.4, 360)
        lo, hi = float(row["S_guarantee_pct"]), float(row["S_limit_pct"])
        ax.axvspan(lo, hi, color=PALE)
        t = x*math.pi*32/100
        d = [probe_formula(64, m, v, 63/64, math.pi/4)[2] for v in t]
        ax.plot(x, d, color=RED, ls="--", label="Memory estimate")
        ax.plot(x, -np.expm1(m*np.log1p(-np.sin(t/64)**126)), color=INK, ls=":", label="Passive")
        ax.axhline(.02, color=GREY, lw=.9)
        ax.hlines(.02, 70., lo, color=TEAL, lw=3, label="Guarantee")
        ax.scatter([lo, hi], [.02, .02], c=BLUE, s=37, marker="D", zorder=4)
        for p in (lo, hi):
            ax.annotate(f"{p:.4f}%", (p, .02), xytext=(4, 12), textcoords="offset points",
                        ha="right", color=BLUE, fontsize=9, bbox=dict(fc="white", ec="none", pad=1.2))
        ax.set(xlim=(70., 75.4), ylim=(.00028, .15), yscale="log", title=f"Configuration {row['config']}   •   M = {m:,}",
               xlabel="Fraction of scheduled time (%)", ylabel="Trace distance")
        ax.legend(loc="upper left")
    return f


def scope(data):
    f, (a, b) = frame("Short-time power and the cost of dropping assumptions", 2)
    t = np.geomspace(.025, 1, 110)
    a.loglog(t, cap(4, t), color=TEAL, label="Fixed occupation")
    a.loglog(t, np.sin(t/4)**6, ":", color=INK, label="Passive distance")
    label(a, .11, 2e-8, r"$t^6$", TEAL, 14)
    a.set(xlabel="Elapsed time", ylabel="Trace distance", title="Within scope   •   L = 4, M = 1")
    a.legend(loc="lower right")
    names = ["Superposition", "Source–interior", "Source–receiver", "Extra control",
             "Inter-rail", "ZZ coupling", "Wider access"]
    for i, r in enumerate(data["scope"]):
        v = r["observed_est"]/r["original_cap_plot"]
        b.barh(i, v, color=RED if v > 1 else GOLD, height=.59)
    b.axvline(1, color=INK, ls=":")
    b.set(xscale="log", yticks=range(7), yticklabels=names, xlim=(.12, 410),
          xlabel="Sample / original bound at t = 1/8", title="Outside scope   •   diagnostic only")
    b.invert_yaxis()
    return f


def render(data, folder):
    target = folder/"experiment_024b_figures"
    target.mkdir(exist_ok=True)
    files = []
    with plt.rc_context({"axes.spines.top": False, "axes.spines.right": False, "axes.titlecolor": INK,
                         "font.size": 10, "axes.titlepad": 11, "lines.linewidth": 2,
                         "pdf.fonttype": 42, "legend.fontsize": 8.5}):
        for i, fn in enumerate((architecture, reference, source_column, comparison,
                                parity_controls, brackets, scope), 1):
            f = fn(data)
            for ext in ("pdf", "png"):
                path = target/f"{i:02}_{fn.__name__}.{ext}"
                f.savefig(path, dpi=300, metadata={"CreationDate": None} if ext == "pdf" else None)
                files.append(path.relative_to(folder).as_posix())
            plt.close(f)
    return files
