#!/usr/bin/env python3
"""Reproduce publication-grade Figures 3–6 of the QAIK ASME JMR paper from data/*.csv.

Usage (from repository root):
    python scripts/plot_figures.py
    python scripts/plot_figures.py --data-dir data --out-dir figures

Requirements:
    Python >= 3.8, matplotlib
"""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, LogLocator, NullFormatter

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10.5,
    "axes.labelsize": 11.2,
    "axes.titlesize": 11.2,
    "xtick.labelsize": 10.2,
    "ytick.labelsize": 10.2,
    "legend.fontsize": 10.0,
    "axes.linewidth": 1.05,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 4.2,
    "ytick.major.size": 4.2,
    "xtick.minor.size": 2.2,
    "ytick.minor.size": 2.2,
    "xtick.major.width": 0.95,
    "ytick.major.width": 0.95,
    "savefig.dpi": 600,
})

# Solver styling: (csv_key, legend_label, hex_color, marker, zorder)
METHODS = [
    ("QAIK-AA", "QAIK-AA", "#E66101", "h", 8),
    ("QAIK",    "QAIK",    "#515151", "s", 6),
    ("QUIK",    "QuIK",    "#F14040", "o", 5),
    ("ASBC",    "ASBC",    "#1A6FDF", "^", 4),
    ("NR",      "NR",      "#37AD6B", "v", 3),
    ("LM",      "LM",      "#B177DE", "D", 7),
]

# Uniform rectangular single-column geometry (identical plot-box size across every panel)
COL_FIG_W = 4.40
PLOT_LEFT_IN = 0.92
PLOT_RIGHT_IN = 0.14
PLOT_BOX_W = COL_FIG_W - PLOT_LEFT_IN - PLOT_RIGHT_IN  # 3.34 in
PLOT_BOX_H_3 = 1.88    # uniform height for 3-panel groups (Fig. 4 & Fig. 5)
PLOT_BOX_H_2 = 2.15    # uniform height for 2-panel group (Fig. 6)
TOP_PAD_IN = 0.10
BOT_NO_XLBL_IN = 0.27
BOT_WITH_XLBL_IN = 0.54


def read_csv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save_fig(fig, out_dir: Path, filename: str, tight: bool = False):
    kw = {"dpi": 600}
    if tight:
        kw["bbox_inches"] = "tight"
        kw["pad_inches"] = 0.025
    out_path = out_dir / filename
    fig.savefig(out_path, **kw)
    plt.close(fig)
    print(f"Saved {out_path}")


def style_axes(ax, ylog: bool = False):
    ax.grid(True, which="major", linestyle="-", color="#CCCCCC", linewidth=0.55, alpha=0.85, zorder=0)
    if ylog:
        ax.set_yscale("log")
        ax.grid(True, which="minor", linestyle=":", color="#E0E0E0", linewidth=0.4, alpha=0.55, zorder=0)


def make_uniform_panel(box_h: float, show_xlabel: bool):
    """Create a figure with exact uniform plot box (PLOT_BOX_W x box_h)."""
    bot_in = BOT_WITH_XLBL_IN if show_xlabel else BOT_NO_XLBL_IN
    fig_h = box_h + TOP_PAD_IN + bot_in
    fig = plt.figure(figsize=(COL_FIG_W, fig_h))
    ax = fig.add_axes([
        PLOT_LEFT_IN / COL_FIG_W,
        bot_in / fig_h,
        PLOT_BOX_W / COL_FIG_W,
        box_h / fig_h,
    ])
    return fig, ax


def add_outside_panel_label(fig, ax, label: str):
    """Place upright (non-italic) '(a)'/'(b)'/'(c)' outside upper-left of plot box."""
    y_top = ax.get_position().y1
    fig.text(
        0.012, y_top, label,
        va="top", ha="left",
        fontsize=11.8, style="normal", fontweight="normal",
        color="#111111",
    )


def make_shared_legend(out_dir: Path):
    """Shared 2-row x 3-col horizontal legend strip for Figs. 4 and 5."""
    order = [0, 3, 1, 4, 2, 5]
    handles = [
        Line2D(
            [0], [0],
            color=METHODS[i][2], linestyle="--", linewidth=1.45, dashes=(4.2, 2.5),
            marker=METHODS[i][3], markersize=6.0, markerfacecolor="white",
            markeredgecolor=METHODS[i][2], markeredgewidth=1.3,
            label=METHODS[i][1],
        )
        for i in order
    ]
    fig = plt.figure(figsize=(4.1, 0.60))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    leg = ax.legend(
        handles=handles,
        loc="center",
        ncol=3,
        frameon=True,
        fancybox=False,
        edgecolor="#222222",
        framealpha=1.0,
        handlelength=2.0,
        handletextpad=0.5,
        columnspacing=1.5,
        borderpad=0.35,
        labelspacing=0.28,
        fontsize=11.5,
    )
    leg.get_frame().set_linewidth(0.85)
    save_fig(fig, out_dir, "fig_legend_6methods.png", tight=True)


def plot_fig3_pose_convergence(data_dir: Path, out_dir: Path):
    """Fig. 3: Iteration-by-iteration median pose residual of six solvers."""
    rows = read_csv(data_dir / "fig3_pose_convergence.csv")
    has_l2 = "median_pose_l2" in rows[0]
    by_m = defaultdict(dict)
    for r in rows:
        it = int(r["iteration"])
        m = r["method"]
        val = float(r["median_pose_l2"]) if (has_l2 and r["median_pose_l2"]) else math.hypot(
            float(r["median_position_m"]), float(r["median_rotation_rad"])
        )
        by_m[m][it] = max(val, 1e-16)
    xs = sorted(by_m["QAIK"].keys())

    fig, ax = plt.subplots(figsize=(7.6, 2.85))
    style_axes(ax, ylog=True)

    ax.axhline(1e-15, color="#444444", linestyle="--", linewidth=1.0, zorder=2)
    ax.text(
        0.35, 2.3e-15, "Machine precision",
        va="bottom", ha="left", fontsize=10.2, color="#333333", zorder=10,
    )

    for m_key, disp, color, marker, zo in METHODS:
        ys = [by_m[m_key][x] for x in xs]
        ax.plot(
            xs, ys,
            color=color, linestyle="--", linewidth=1.25, dashes=(5, 3),
            marker=marker, markersize=5.0, markerfacecolor="white",
            markeredgecolor=color, markeredgewidth=1.15,
            label=disp, zorder=zo, clip_on=False,
        )

    ax.set_xlim(0, 20)
    ax.set_xticks(range(0, 21, 1))
    ax.set_ylim(1e-17, 10.0)
    major_y = [1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e0]
    ax.yaxis.set_major_locator(FixedLocator(major_y))
    ax.set_yticklabels([rf"$10^{{{int(round(math.log10(v)))}}}$" for v in major_y])
    ax.yaxis.set_minor_locator(FixedLocator([1e-17, 1e-15, 1e-13, 1e-11, 1e-9, 1e-7, 1e-5, 1e-3, 1e-1, 1e1]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Number of algorithm iterations")
    ax.set_ylabel(r"Median pose error $\|\mathbf{e}_{\mathrm{pose}}\|_2$")

    leg = ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.03),
        ncol=6,
        frameon=True, fancybox=False, edgecolor="#222222", framealpha=1.0,
        handlelength=1.9, handletextpad=0.45, columnspacing=1.1,
        borderpad=0.32, fontsize=10.5,
    )
    leg.get_frame().set_linewidth(0.85)
    save_fig(fig, out_dir, "fig3_pose_convergence.png", tight=True)


def plot_fig4_perturbation_scan(data_dir: Path, out_dir: Path):
    """Fig. 4(a–c): Perturbation robustness sweep for sigma in [0.1, 1.0] rad."""
    rows = read_csv(data_dir / "fig4_perturbation_scan.csv")
    sigmas = sorted({float(r["sigma_rad"]) for r in rows})
    data = {(r["method"], float(r["sigma_rad"])): r for r in rows}

    specs = [
        ("fig4a_iterations.png",     "(a)", "mean_iter_all",      "Mean iterations",                 False, (0.0, 15.0),  [0, 5, 10, 15],            None, False),
        ("fig4b_runtime.png",        "(b)", "mean_us_all",        r"Mean computation time ($\mu$s)", True,  (0.7, 250.0), [1, 10, 100],              ["1", "10", "100"], False),
        ("fig4c_nonconvergence.png", "(c)", "nonconvergence_pct", "Non-convergence rate (%)",        True,  (5e-4, 60.0), [1e-3, 1e-2, 1e-1, 1, 10], [r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", r"$10^0$", r"$10^1$"], True),
    ]

    for fname, tag, col_key, ylabel, ylog, ylim, yticks, ylabels, show_xlabel in specs:
        fig, ax = make_uniform_panel(PLOT_BOX_H_3, show_xlabel)
        style_axes(ax, ylog=ylog)

        for m_key, disp, color, marker, zo in METHODS:
            ys = [float(data[(m_key, s)][col_key]) for s in sigmas]
            ax.plot(
                sigmas, ys,
                color=color, linestyle="--", linewidth=1.25, dashes=(5, 3),
                marker=marker, markersize=5.0, markerfacecolor="white",
                markeredgecolor=color, markeredgewidth=1.15,
                label=disp, zorder=zo, clip_on=False,
            )

        ax.set_xlim(0.1, 1.0)
        xticks = [round(0.1 * k, 1) for k in range(1, 11)]
        ax.set_xticks(xticks)
        ax.set_xticklabels([f"{x:.1f}" for x in xticks])
        ax.set_ylim(*ylim)
        ax.set_yticks(yticks)
        if ylabels is not None:
            ax.set_yticklabels(ylabels)
        if ylog:
            ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=[2, 3, 4, 5, 6, 7, 8, 9], numticks=24))
            ax.yaxis.set_minor_formatter(NullFormatter())
        if show_xlabel:
            ax.set_xlabel("Mean initial joint error (rad)")
        ax.set_ylabel(ylabel)
        add_outside_panel_label(fig, ax, tag)
        save_fig(fig, out_dir, fname, tight=False)


def plot_fig5_a5_sweep(data_dir: Path, out_dir: Path):
    """Fig. 5(a–c): Six-solver sweep over a5/d4 in [0.02, 0.50] at sigma = 1.0 rad, i_max = 100."""
    rows = read_csv(data_dir / "fig5_a5_sweep_sigma1.csv")
    ratios = sorted({round(float(r["a5_over_d4"]), 6) for r in rows})
    a5_map = {
        (int(r["max_iter"]), round(float(r["sigma_rad"]), 4), r["method"], round(float(r["a5_over_d4"]), 6)): r
        for r in rows
    }

    specs = [
        ("fig5a_a5_iterations.png",     "(a)", "mean_iter_all",      "Mean iterations",                 (3.0, 100.0),  [5, 10, 20, 50, 100], ["5", "10", "20", "50", "100"], False),
        ("fig5b_a5_runtime.png",        "(b)", "mean_us_all",        r"Mean computation time ($\mu$s)", (1.0, 1000.0), [1, 10, 100, 1000],   ["1", "10", "100", "1000"], False),
        ("fig5c_a5_nonconvergence.png", "(c)", "nonconvergence_pct", "Non-convergence rate (%)",        (0.1, 100.0),  [1e-1, 1, 10, 100],   [r"$10^{-1}$", r"$10^0$", r"$10^1$", r"$10^2$"], True),
    ]

    for fname, tag, col_key, ylabel, ylim, yticks, ylabels, show_xlabel in specs:
        fig, ax = make_uniform_panel(PLOT_BOX_H_3, show_xlabel)
        style_axes(ax, ylog=True)

        for m_key, disp, color, marker, zo in METHODS:
            ys = [float(a5_map[(100, 1.0, m_key, rv)][col_key]) for rv in ratios]
            ax.plot(
                ratios, ys,
                color=color, linestyle="--", linewidth=1.25, dashes=(5, 3),
                marker=marker, markersize=5.0, markerfacecolor="white",
                markeredgecolor=color, markeredgewidth=1.15,
                label=disp, zorder=zo, clip_on=False,
            )

        ax.set_xlim(0.02, 0.50)
        ax.set_xticks([0.02, 0.1, 0.2, 0.3, 0.4, 0.5])
        ax.set_xticklabels(["0.02", "0.1", "0.2", "0.3", "0.4", "0.5"])
        ax.set_ylim(*ylim)
        ax.yaxis.set_major_locator(FixedLocator(yticks))
        ax.set_yticklabels(ylabels)
        ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=[2, 3, 4, 5, 6, 7, 8, 9], numticks=24))
        ax.yaxis.set_minor_formatter(NullFormatter())
        if show_xlabel:
            ax.set_xlabel(r"Dimensionless offset ratio $a_5/d_4$")
        ax.set_ylabel(ylabel)
        add_outside_panel_label(fig, ax, tag)
        save_fig(fig, out_dir, fname, tight=False)


def plot_fig6_spectral(data_dir: Path, out_dir: Path):
    """Fig. 6(a–b): Local spectral-radius theory validation (sigma = 0.1 rad, i_max = 100)."""
    sp_rows = read_csv(data_dir / "fig6_spectral_theory.csv")
    aa_rows = read_csv(data_dir / "fig6_spectral_single_branch.csv")
    aa_map = {round(float(r["a5_over_d4"]), 6): float(r["truth_qaikaa_nonconv_pct"]) for r in aa_rows}

    ratios = [round(float(r["a5_over_d4"]), 6) for r in sp_rows]
    rho_med = [float(r["rho_median"]) for r in sp_rows]
    emp_med = [float(r["empirical_decay_median"]) for r in sp_rows]
    slope = sum(x * y for x, y in zip(ratios, rho_med)) / sum(x * x for x in ratios)
    lin_fit = [slope * x for x in ratios]

    frac_ge1 = [float(r["frac_rho_ge_1_pct"]) for r in sp_rows]
    truth_nc = [float(r["truth_branch_nonconv_iter100_pct"]) for r in sp_rows]
    aa_nc = [aa_map[rv] for rv in ratios]

    # (a) Median spectral radius vs. empirical decay
    fig, ax = make_uniform_panel(PLOT_BOX_H_2, show_xlabel=False)
    style_axes(ax, ylog=False)

    ax.plot(ratios, rho_med, color="#1A6FDF", linestyle="--", linewidth=1.3, dashes=(5, 3),
            marker="s", markersize=5.2, markerfacecolor="white", markeredgecolor="#1A6FDF",
            markeredgewidth=1.2, label=r"Theory: median $\rho(\mathbf{M})$", zorder=5, clip_on=False)
    ax.plot(ratios, emp_med, color="#F14040", linestyle="--", linewidth=1.3, dashes=(5, 3),
            marker="o", markersize=5.2, markerfacecolor="white", markeredgecolor="#F14040",
            markeredgewidth=1.2, label="Empirical decay", zorder=6, clip_on=False)
    ax.plot(ratios, lin_fit, color="#444444", linestyle="--", linewidth=1.4, dashes=(6, 4),
            label=rf"Linear fit: ${slope:.2f}(a_5/d_4)$", zorder=4)

    ax.set_xlim(0.02, 0.50)
    ax.set_xticks([0.02, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax.set_xticklabels(["0.02", "0.1", "0.2", "0.3", "0.4", "0.5"])
    ax.set_ylim(0.0, 1.0)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.set_ylabel("Contraction factor / spectral radius")
    leg = ax.legend(loc="upper left", frameon=True, fancybox=False, edgecolor="#222222",
                    framealpha=0.97, handlelength=2.0, handletextpad=0.45,
                    borderpad=0.35, labelspacing=0.25, fontsize=9.2)
    leg.get_frame().set_linewidth(0.85)
    add_outside_panel_label(fig, ax, "(a)")
    save_fig(fig, out_dir, "fig6a_spectral_decay.png", tight=False)

    # (b) Pr[rho(M) >= 1] vs. single-branch non-convergence rate
    fig, ax = make_uniform_panel(PLOT_BOX_H_2, show_xlabel=True)
    style_axes(ax, ylog=False)

    ax.plot(ratios, frac_ge1, color="#1A6FDF", linestyle="--", linewidth=1.3, dashes=(5, 3),
            marker="s", markersize=5.2, markerfacecolor="white", markeredgecolor="#1A6FDF",
            markeredgewidth=1.2, label=r"Theory: $\Pr[\rho(\mathbf{M}) \geq 1]$", zorder=5, clip_on=False)
    ax.plot(ratios, truth_nc, color="#F14040", linestyle="--", linewidth=1.3, dashes=(5, 3),
            marker="o", markersize=5.2, markerfacecolor="white", markeredgecolor="#F14040",
            markeredgewidth=1.2, label="QAIK: single branch", zorder=6, clip_on=False)
    ax.plot(ratios, aa_nc, color="#E66101", linestyle="--", linewidth=1.3, dashes=(5, 3),
            marker="h", markersize=5.6, markerfacecolor="white", markeredgecolor="#E66101",
            markeredgewidth=1.2, label="QAIK-AA: single branch", zorder=7, clip_on=False)

    ax.set_xlim(0.02, 0.50)
    ax.set_xticks([0.02, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax.set_xticklabels(["0.02", "0.1", "0.2", "0.3", "0.4", "0.5"])
    ax.set_ylim(0.0, 50.0)
    ax.set_yticks([0, 10, 20, 30, 40, 50])
    ax.set_xlabel(r"Dimensionless offset ratio $a_5/d_4$")
    ax.set_ylabel("Fraction / non-convergence rate (%)")
    leg = ax.legend(loc="upper left", frameon=True, fancybox=False, edgecolor="#222222",
                    framealpha=0.97, handlelength=2.0, handletextpad=0.45,
                    borderpad=0.35, labelspacing=0.25, fontsize=9.2)
    leg.get_frame().set_linewidth(0.85)
    add_outside_panel_label(fig, ax, "(b)")
    save_fig(fig, out_dir, "fig6b_spectral_nonconvergence.png", tight=False)


def main():
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description="Reproduce QAIK paper figures (Figs. 3–6) from data/*.csv.")
    parser.add_argument("--data-dir", type=Path, default=repo_root / "data", help="Directory containing CSV datasets.")
    parser.add_argument("--out-dir", type=Path, default=repo_root / "figures", help="Output directory for PNG figures.")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    make_shared_legend(args.out_dir)
    plot_fig3_pose_convergence(args.data_dir, args.out_dir)
    plot_fig4_perturbation_scan(args.data_dir, args.out_dir)
    plot_fig5_a5_sweep(args.data_dir, args.out_dir)
    plot_fig6_spectral(args.data_dir, args.out_dir)
    print("All figures generated successfully.")


if __name__ == "__main__":
    main()
