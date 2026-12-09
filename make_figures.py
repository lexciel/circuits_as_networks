"""Figures for the report and the slides, from the CSVs that project_run.py wrote.

    python3 make_figures.py          # report versions: figures/*.png and figures/*.pdf
    python3 make_figures.py slides   # larger text for projection: figures/slides/*.png
"""
import csv
import os
import sys

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import powerlaw
from scipy import special

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
FAMILY = {"ISCAS'89": BLUE, "EPFL": ORANGE, "SERV": AQUA}
GRAPH = {"weighted clique": BLUE, "wire": ORANGE, "clique": AQUA}
SLIDES = "slides" in sys.argv[1:]
ONE_COL, TWO_COL = (4.6, 9.0) if SLIDES else (3.4, 7.0)   # inches: one ACM column, the full page width
OUT = "figures/slides" if SLIDES else "figures"
F = 1.45 if SLIDES else 1.0                                 # text scale for slides

plt.rcParams.update({
    "font.size": 8 * F, "axes.titlesize": 8.5 * F, "axes.labelsize": 8 * F, "legend.fontsize": 7 * F,
    "xtick.labelsize": 7 * F, "ytick.labelsize": 7 * F, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 1.5,
    "legend.frameon": False, "savefig.dpi": 300, "figure.dpi": 150})


def read(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k, v in r.items():
            try:
                r[k] = float(v)
            except (TypeError, ValueError):
                pass
    return rows


def save(fig, name):
    fig.tight_layout()
    for ext in (("png",) if SLIDES else ("png", "pdf")):
        fig.savefig(f"{OUT}/{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}/{name}")


def tail_curve(data, xmin, alpha):
    """The fitted power law drawn on the data's CCDF: P(X >= k) for k >= xmin,
    scaled by the share of the data that sits in the tail."""
    k = np.unique(np.round(np.logspace(np.log10(xmin), np.log10(data.max()), 60)))
    return k, (data >= xmin).mean() * special.zeta(alpha, k) / special.zeta(alpha, xmin)


def ccdf(data):
    x = np.sort(np.unique(data))
    return x, np.array([(data >= v).mean() for v in x])


# ---------------------------------------------------------------- 1. the 2001 paper's Fig. 4, redrawn
def fig_2001(survey):
    fig, (a, b) = plt.subplots(1, 2, figsize=(TWO_COL, 2.7))
    lim = [1.5, 13]
    a.plot(lim, lim, ls="--", color=MUTED, lw=1, label="random graph")
    for fam, col in FAMILY.items():
        rs = [r for r in survey if r["family"] == fam]
        a.scatter([np.log(r["nodes"]) for r in rs], [r["L_ln_k"] for r in rs], s=14 * F * F, color=col,
                  label=fam, zorder=3, edgecolor="white", linewidth=0.4)
    a.set_xlabel("ln N")
    a.set_ylabel("L · ln⟨k⟩")
    a.set_title("(a) path length, scaled as in the 2001 paper")
    a.set_ylim(1, 30)
    a.set_yscale("log")
    a.legend(loc="upper left")

    xs = np.array([1e-6, 1e-1])
    b.plot(xs, xs, ls="--", color=MUTED, lw=1, label="random graph: C/⟨k⟩ = 1/N")
    floor = 3e-7
    for fam, col in FAMILY.items():
        rs = [r for r in survey if r["family"] == fam]
        pos = [r for r in rs if r["C"] > 0]
        zero = [r for r in rs if r["C"] == 0]
        b.scatter([1 / r["nodes"] for r in pos], [r["C_over_k"] for r in pos], s=14 * F * F, color=col,
                  zorder=3, edgecolor="white", linewidth=0.4)
        b.scatter([1 / r["nodes"] for r in zero], [floor] * len(zero), s=14 * F * F, marker="v", color=col,
                  zorder=3, edgecolor="white", linewidth=0.4)
    b.axhline(floor * 1.9, color=GRID, lw=0.8)
    b.text(2.2e-6, floor * 1.25, "C = 0", color=MUTED, fontsize=7 * F)
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_ylim(floor / 2, 0.2)
    b.set_xlabel("1/N")
    b.set_ylabel("C / ⟨k⟩")
    b.set_title("(b) clustering, scaled as in the 2001 paper")
    b.legend(loc="upper left")
    save(fig, "fig1_2001_fig4_redrawn")


# ---------------------------------------------------------------- 2. clustering against three baselines
def fig_clustering(survey, clique):
    sv = {r["design"]: r for r in survey}
    cq = {r["design"]: r for r in clique}
    order = sorted(cq, key=lambda d: sv[d]["nodes"])
    fig, ax = plt.subplots(figsize=(ONE_COL, 4.6 if SLIDES else 3.6))
    series = [("wire graph vs random formula", BLUE, lambda d: sv[d]["C"] / sv[d]["C_random"], "o"),
              ("wire graph vs pin-level null", ORANGE, lambda d: sv[d]["C"] / sv[d]["C_null"] if sv[d]["C_null"] else 0, "s"),
              ("clique graph vs net-level null", AQUA, lambda d: cq[d]["C"] / cq[d]["C_null"], "D")]
    for i, d in enumerate(order):
        ax.axhline(i, color=GRID, lw=0.6, zorder=0)
        if sv[d]["C"] == 0:
            ax.text(12, i, "wire graph C = 0", va="center", ha="left", fontsize=6.5 * F, color=MUTED)
    for label, col, f, mk in series:
        vals = [f(d) for d in order]
        ys = [i for i, v in enumerate(vals) if v > 0]
        ax.scatter([vals[i] for i in ys], ys, color=col, marker=mk, s=16 * F * F, label=label, zorder=3,
                   edgecolor="white", linewidth=0.4)
    ax.axvline(1, color=MUTED, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{d} ({sv[d]['nodes']:,.0f})" for d in order])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("C / C of baseline (1 = no more clustered than baseline)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.35, -0.13), ncol=1)
    save(fig, "fig2_clustering_vs_baselines")


# ---------------------------------------------------------------- 3. s38417 degree: the paper's method and CSN
def fig_degree_s38417(fits):
    name = "s38417"
    data = np.load(f"results/cache/data_degree_{name}.npy")
    f = next(r for r in fits if r["design"] == name and r["quantity"] == "degree")
    fig, (a, b) = plt.subplots(1, 2, figsize=(TWO_COL, 2.6))
    edges = 2 ** np.arange(0, int(np.log2(data.max())) + 2)
    counts, _ = np.histogram(data, bins=edges)
    dens = counts / (len(data) * np.diff(edges))
    mids = np.sqrt(edges[:-1] * (edges[1:] - 1).clip(min=edges[:-1]))
    use = counts > 0
    a.scatter(mids[use], dens[use], color=INK, s=16, zorder=3, label="octave bins")
    fit_bins = use & (edges[:-1] >= 4)
    c0 = np.polyfit(np.log10(mids[fit_bins]), np.log10(dens[fit_bins]), 1)
    k = np.array([3, data.max()])
    a.plot(k, 10 ** np.polyval(c0, np.log10(k)), color=BLUE,
           label=f"least-squares line, γ = {f['gamma_octave']:.2f}")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("degree k")
    a.set_ylabel("P(k)")
    a.set_title("(a) the 2001 paper's method: octave bins + straight line")
    a.legend(loc="lower left")

    x, y = ccdf(data)
    b.scatter(x, y, color=INK, s=8, zorder=3, label=f"{name}, {len(data):,} nodes")
    kk, yy = tail_curve(data, int(f["xmin"]), f["alpha"])
    b.plot(kk, yy, color=ORANGE, label=f"CSN fit: x_min = {f['xmin']:.0f}, α = {f['alpha']:.2f}")
    f10 = powerlaw.Fit(data, discrete=True, estimate_discrete=False, xmin=10, verbose=False).power_law
    kk, yy = tail_curve(data, 10, f10.alpha)
    b.plot(kk, yy, color=BLUE, ls="--", label=f"x_min fixed at 10: α = {f10.alpha:.2f}")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlabel("degree k")
    b.set_ylabel("P(degree ≥ k)")
    b.set_title("(b) CSN maximum likelihood on the CCDF")
    b.legend(loc="lower left")
    save(fig, "fig3_degree_s38417")


# ---------------------------------------------------------------- 4. alpha against x_min
def fig_alpha_profile(profile):
    designs = ["s35932", "s38584", "s38417", "multiplier", "mem_ctrl"]
    cols = [BLUE, "#6250d6", AQUA, ORANGE, "#e34948"]
    fig, ax = plt.subplots(figsize=(ONE_COL, 2.5))
    for d, c in zip(designs, cols):
        rs = [r for r in profile if r["design"] == d and r["quantity"] == "degree"]
        if rs:
            ax.plot([r["xmin"] for r in rs], [r["alpha"] for r in rs], marker="o", ms=3, color=c, label=d)
    ax.axhline(3, color=MUTED, ls="--", lw=1)
    ax.text(21, 3.15, "γ ≈ 3 (2001 paper)", color=MUTED, fontsize=7 * F)
    ax.set_xscale("log")
    ax.set_xticks([2, 3, 5, 10, 20, 30])
    ax.set_xticklabels(["2", "3", "5", "10", "20", "30"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("x_min (where the tail is taken to start)")
    ax.set_ylabel("fitted α (wire-graph degree)")
    ax.legend(ncol=2, loc="upper right")
    save(fig, "fig4_alpha_vs_xmin")


# ---------------------------------------------------------------- 5. fanout CCDFs
def fig_fanout(fits):
    designs = ["serv", "s38584", "mem_ctrl", "sin"]
    fig, axes = plt.subplots(1, 4, figsize=(TWO_COL, 2.1), sharey=True)
    for ax, d in zip(axes, designs):
        data = np.load(f"results/cache/data_fanout_{d}.npy")
        f = next(r for r in fits if r["design"] == d and r["quantity"] == "fanout")
        x, y = ccdf(data)
        ax.scatter(x, y, color=INK, s=6, zorder=3)
        kk, yy = tail_curve(data, int(f["xmin"]), f["alpha"])
        ax.plot(kk, yy, color=BLUE)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(f"{d}: α = {f['alpha']:.2f}, p = {f['p_fit']:.2f}", fontsize=7.5 * F)
        ax.set_xlabel("fanout k")
        verdict = "not rejected" if f["p_fit"] >= 0.1 else "rejected"
        ax.text(0.04, 0.05, f"power law {verdict}", transform=ax.transAxes, fontsize=7 * F, color=MUTED)
    axes[0].set_ylabel("P(fanout ≥ k)")
    save(fig, "fig5_fanout_ccdf")


# ---------------------------------------------------------------- 6. RQ2 resolution sweep
def fig_rq2_sweep(sweep, stacked=False):
    """stacked=True: the two panels one above the other, to fit one column (report appendix)."""
    if stacked:
        fig, (a, b) = plt.subplots(2, 1, figsize=(ONE_COL, 4.4))
    else:
        fig, (a, b) = plt.subplots(1, 2, figsize=(TWO_COL, 2.4))
    for g, col in GRAPH.items():
        rs = sorted([r for r in sweep if r["graph"] == g], key=lambda r: r["resolution"])
        x = [r["resolution"] for r in rs]
        a.plot(x, [r["AMI"] for r in rs], marker="o", ms=3, color=col, label=g)
        b.plot(x, [r["communities"] for r in rs], marker="o", ms=3, color=col, label=g)
    for ax in (a, b):
        ax.set_xscale("log")
        ax.axvline(1, color=MUTED, lw=0.8, ls=":")
        ax.set_xlabel("resolution γ")
    a.set_ylabel("AMI with SERV's modules")
    a.set_ylim(0, 0.8)
    a.set_title("(a) agreement with the designer's modules")
    a.legend(loc="lower center", ncol=3, handlelength=1.2, columnspacing=0.8)
    b.axhline(10, color=MUTED, ls="--", lw=1)
    b.text(0.055, 11.5, "10 modules", color=MUTED, fontsize=7 * F)
    b.set_yscale("log")
    b.set_yticks([2, 3, 5, 10, 20, 50])
    b.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    b.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    b.set_ylabel("communities found")
    b.set_title("(b) number of communities")
    save(fig, "fig6_rq2_resolution_sweep_col" if stacked else "fig6_rq2_resolution_sweep")


# ---------------------------------------------------------------- 7. RQ2 per module
def fig_rq2_modules(mods):
    order = sorted({(r["module"], r["cells"]) for r in mods}, key=lambda x: -x[1])
    fig, ax = plt.subplots(figsize=(ONE_COL, 2.8))
    width = 0.27
    for i, (g, col) in enumerate(GRAPH.items()):
        vals = [next(r["F1"] for r in mods if r["module"] == m and r["graph"] == g) for m, _ in order]
        ax.barh(np.arange(len(order)) + (i - 1) * width, vals, height=width - 0.03, color=col, label=g)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{m} ({int(c)})" for m, c in order])
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("F1 of the best-matching community (1 = recovered exactly)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.4, 1.0), ncol=3, fontsize=6.5 * F)
    save(fig, "fig7_rq2_per_module")


# ---------------------------------------------------------------- 8. sensitivity
def fig_sensitivity(sens):
    fig, (a, b) = plt.subplots(1, 2, figsize=(TWO_COL, 2.3))
    cols = dict(zip(["s1423", "serv", "adder", "i2c", "sin", "voter"],
                    [BLUE, AQUA, ORANGE, "#6250d6", "#e34948", "#eda100"]))
    for d, col in cols.items():
        rs = [r for r in sens if r["design"] == d and r["setting"] == "clique cap"]
        a.plot(range(len(rs)), [r["ratio"] for r in rs], marker="o", ms=3, color=col, label=d)
        rs = [r for r in sens if r["design"] == d and r["setting"].startswith("swaps") and r["ratio"]]
        if rs:
            b.plot([r["value"] for r in rs], [r["ratio"] for r in rs], marker="o", ms=3, color=col, label=d)
    a.set_xticks(range(5))
    a.set_xticklabels(["10", "20", "50", "100", "none"])
    a.set_xlabel("largest net kept in the clique graph")
    a.set_ylabel("clique C / net-level null C")
    a.axhline(1, color=MUTED, lw=0.8, ls="--")
    a.set_title("(a) clique-graph cap (50 used)")
    a.legend(ncol=3, fontsize=6.5 * F)
    b.set_xscale("log")
    b.axvline(10, color=MUTED, lw=0.8, ls=":")
    b.set_xlabel("swaps per edge")
    b.set_ylabel("wire C / pin-level null C")
    b.set_title("(b) number of swaps (10 per edge used)")
    save(fig, "fig8_sensitivity")


# ---------------------------------------------------------------- 0. how one net becomes links
def fig_construction():
    """One net: driver D feeds sinks A, B, C. Wire graph: D-A, D-B, D-C. Clique graph: all six pairs."""
    pos = {"D": (0, 0.5), "A": (1, 1), "B": (1.45, 0.5), "C": (1, 0)}
    fig, axes = plt.subplots(1, 3, figsize=(ONE_COL, 1.45))
    titles = ["(a) one net (hyperedge)", "(b) wire graph", "(c) clique graph"]
    links = [[], [("D", s) for s in "ABC"], [(a, b) for i, a in enumerate("DABC") for b in "DABC"[i + 1:]]]
    for ax, title, ls in zip(axes, titles, links):
        if not ls:
            ax.add_patch(matplotlib.patches.FancyBboxPatch((-0.18, -0.2), 1.83, 1.4,
                         boxstyle="round,pad=0.02,rounding_size=0.3", fc="#dbe8f8", ec=BLUE, lw=1))
            for s in "ABC":
                ax.annotate("", xy=pos[s], xytext=pos["D"],
                            arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8, shrinkA=7, shrinkB=7))
        for a, b in ls:
            ax.plot(*zip(pos[a], pos[b]), color=BLUE if title.startswith("(b)") else AQUA, lw=1.4, zorder=1)
        for n, (x, y) in pos.items():
            ax.scatter([x], [y], s=150, color=ORANGE if n == "D" else "white", edgecolor=INK, lw=0.8, zorder=3)
            ax.text(x, y, n, ha="center", va="center", fontsize=7 * F, zorder=4)
        ax.set_title(title, fontsize=7 * F)
        ax.set_xlim(-0.35, 1.8)
        ax.set_ylim(-0.35, 1.35)
        ax.set_aspect("equal")
        ax.axis("off")
    save(fig, "fig0_construction")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    fig_construction()
    survey = read("results/survey.csv")
    fig_2001(survey)
    if os.path.exists("results/fits.csv"):
        fits = read("results/fits.csv")
        fig_clustering(survey, read("results/clique.csv"))
        fig_degree_s38417(fits)
        fig_alpha_profile(read("results/xmin_profile.csv"))
        fig_fanout(fits)
    if os.path.exists("results/rq2_sweep.csv"):
        fig_rq2_sweep(read("results/rq2_sweep.csv"))
        if not SLIDES:
            fig_rq2_sweep(read("results/rq2_sweep.csv"), stacked=True)
        fig_rq2_modules(read("results/rq2_modules.csv"))
    if os.path.exists("results/sensitivity.csv"):
        fig_sensitivity(read("results/sensitivity.csv"))
