#!/usr/bin/env python3
"""Render Figures 1, 2 and 4 of the paper.

Figures 1 and 2 use bundled tables only. Figure 4 reads EMPA profiles from the original archive.
Figure 3 comes from peak_fits/fit_peaks.py.
"""

import argparse
import csv
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT.parents[1] / "external" / "opxrd-rebuilt"
os.environ["MPLCONFIGDIR"] = str(OUTPUT / ".cache/mpl")
os.environ["XDG_CACHE_HOME"] = str(OUTPUT / ".cache")
import matplotlib

matplotlib.use("Agg")
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, LogFormatterMathtext

from reproduce_all import A, BEAM, KA2, Archive, decode

ink = "#162e40"
slate = "#546775"
blue = "#006ca8"
rust = "#b84b00"
green = "#007963"
grey = "#d8e1e6"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": slate,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": slate,
        "ytick.color": slate,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "legend.frameon": False,
        "axes.axisbelow": True,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
    }
)


def rows(name, folder=ROOT / "overlay"):
    with (folder / name).open() as f:
        return list(csv.DictReader(f))


def title(ax, tag, text):
    ax.set_title(f"{tag}   {text}", loc="left", fontsize=9.5, fontweight="bold", pad=10)


def save(fig, stem):
    fig.canvas.draw()
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text():
            continue
        b = t.get_window_extent(fig.canvas.get_renderer())
        if (
            b.width > 0
            and b.height > 0
            and (
                not fig.bbox.contains(*b.get_points()[0])
                or b.xmax > fig.bbox.xmax + 1
                or b.ymax > fig.bbox.ymax + 1
            )
        ):
            raise RuntimeError("Outside page " + t.get_text())
    for ext in ("png", "pdf"):
        fig.savefig(
            OUTPUT / (stem + "." + ext),
            dpi=300,
            metadata={"Creator": "opXRD check", "CreationDate": None} if ext == "pdf" else {},
        )
    plt.close(fig)


def axes_figure():
    runs = rows("runs.csv")
    fig = plt.figure(figsize=(7.1, 5.6))
    top = fig.add_gridspec(1, 2, left=0.115, right=0.985, top=0.86, bottom=0.60, wspace=0.36, width_ratios=(2.05, 1))
    low = fig.add_gridspec(1, 2, left=0.115, right=0.985, top=0.43, bottom=0.095, wspace=0.10)
    ax = fig.add_subplot(top[0])
    title(ax, "a", "Endpoint peak in 85 runs")
    ax.axhspan(13.85, 15.1, fc=blue, alpha=0.075)
    ax.axhspan(11.1, 12.2, fc=rust, alpha=0.075)
    ax.axvline(30.5, color=slate, lw=0.75, ls=":")
    ax.axvline(50.5, color=slate, lw=0.75)
    ax.axhline(9.95, color=grey, lw=0.75)
    for row in runs:
        j = int(row["run"]) + (0 if row["subset"] == A else 53)
        if row["peak"] == "Cu":
            a, c, m = float(row["cu_angle"]), blue, "o"
        elif row["peak"] == "10keV":
            a, c, m = float(row["native_angle"]), rust, "^"
        elif row["grid"] == "Cu":
            a, c, m = 9.95, blue, "s"
        else:
            a, c, m = 9.95, slate, "x"
        ax.scatter(
            j,
            a,
            s=12 if m == "o" else 14,
            color=c,
            marker=m,
            lw=0.85 if m == "x" else 0.3,
            zorder=4,
        )
    ax.set(
        xlim=(-1.5, 89.5),
        ylim=(9.45, 16.65),
        yticks=[9.95, 11, 12, 13, 14, 15],
        yticklabels=["No call", "11", "12", "13", "14", "15"],
        ylabel="Peak 2θ (°)",
    )
    ax.set_xticks(
        [0, 10, 20, 30, 40, 48, 53, 63, 73, 83, 88],
        [0, 10, 20, 30, 40, 48, 0, 10, 20, 30, 35],
    )
    ax.set_xlabel("Run index within each subset")
    for j, t in [(14.5, "LBNL-A csv"), (40.5, "LBNL-A dat"), (70.5, "LBNL-B csv")]:
        ax.text(j, 16.05, t, ha="center", va="center", size=7.6, weight="bold")
    legend = [
        Line2D([], [], marker=m, color=c, linestyle="", label=text, markersize=4.7)
        for m, c, text in [
            ("o", blue, "Cu-scale peak"),
            ("^", rust, "10 keV peak"),
            ("s", blue, "Cu grid, no endpoint call"),
            ("x", slate, "Unresolved"),
        ]
    ]
    fig.legend(
        handles=legend,
        loc="upper left",
        bbox_to_anchor=(0.11, 0.985),
        ncol=4,
        fontsize=7.1,
        columnspacing=1.35,
        handletextpad=0.35,
        handlelength=0.85,
        borderaxespad=0,
    )
    ax = fig.add_subplot(top[1])
    title(ax, "b", "Six-decimal q test")
    grids = {r["grid_sha256"]: r for r in runs if r["grid"] == "Cu"}
    keys = ["q_error_beam", "q_error_ka1", "q_error_mean", "q_error_ka2"]
    for j, r in enumerate(grids.values()):
        ax.scatter(
            np.arange(4) + (j - 3.5) * 0.075,
            [float(r[k]) for k in keys],
            s=9,
            c=[slate, slate, slate, blue],
            lw=0,
        )
    ax.axhline(1e-12, color=slate, ls="--", lw=0.8)
    ax.text(-0.42, 2.4e-12, "Acceptance threshold", color=slate, fontsize=7)
    ax.set_yscale("log")
    ax.set(
        xlim=(-0.55, 3.55),
        ylim=(1e-16, 1e-5),
        ylabel="Largest rounding error (Å⁻¹)",
        xlabel="Trial wavelength (Å)",
    )
    ax.set_xticks(
        range(4),
        ["10 keV\n1.23984", "Kα₁\n1.54056", "2:1\nmean", "Kα₂\n1.54439"],
        fontsize=6.1,
    )
    ax.yaxis.set_major_locator(FixedLocator([1e-15, 1e-12, 1e-9, 1e-6]))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())
    ax.grid(axis="y", lw=0.45, color=grey)
    # Means of the final five frames of runs 0 and 39 (figure1_profiles.csv).
    left, right = fig.add_subplot(low[0]), fig.add_subplot(low[1])
    title(left, "c", "Two LBNL-A runs as stored")
    title(right, "d", "The same runs in q")
    profiles = rows("figure1_profiles.csv", ROOT)
    for run, wave, c, offset, label in [("0", KA2, blue, 1.3, "Run 0, read at 1.54439 Å"), ("39", BEAM, rust, 0, "Run 39, read at 1.23984 Å")]:
        x, y = np.array([[float(r["stored_two_theta_deg"]), float(r["mean_intensity"])] for r in profiles if r["run"] == run]).T
        for ax, v, lo, hi in [(left, x, 9.5, 39.9), (right, 4 * np.pi * np.sin(np.radians(x / 2)) / wave, 0.84, 3.45)]:
            m = (v >= lo) & (v <= hi)
            ax.plot(v[m], offset + (y[m] - y[m].min()) / np.ptp(y[m]), lw=1, color=c)
            ax.set(xlim=(lo, hi), ylim=(-0.05, 2.58), yticks=[])
        left.text(39.5, offset + 1.08, f"Run {run}", ha="right", fontsize=8, weight="bold", color=c)
        right.text(3.42, offset + 1.08, label, ha="right", fontsize=7.4, color=c)
    left.set(xlabel="Stored 2θ (°)", ylabel="Scaled intensity + offset")
    right.set(xlabel="q (Å⁻¹)", xticks=[1, 1.5, 2, 2.5, 3])
    left.set_xticks([10, 15, 20, 25, 30, 35])
    # Guides at the mean q of the nine reflections present in both runs.
    for q in (0.901, 1.001, 1.410, 1.726, 1.987, 2.223, 2.436, 2.811, 2.982):
        right.axvline(q, color=grey, lw=0.8, zorder=0)
    save(fig, "figure1_axes")


def column_figure():
    survey = ROOT.parent / "01_survey"
    files = [r for r in rows("columns.csv", survey) if r["peak_table"] == "0"]

    def verdict(r):
        votes = {r[k] for k in ("integers", "poisson") if r[k]}
        v = votes.pop() if len(votes) == 1 else "undecided"
        return "undecided" if v == "swapped" and (r["smooth_observed"], r["smooth_calculated"]) != ("1", "0") else v

    fig = plt.figure(figsize=(7.1, 3.0))
    gs = fig.add_gridspec(1, 3, left=0.09, right=0.985, top=0.79, bottom=0.17, wspace=0.43, width_ratios=(1.25, 1, 1))
    ax = fig.add_subplot(gs[0])
    title(ax, "a", "COD 1575052")
    x, m, k = np.array([[float(r[c]) for c in ("two_theta_deg", "stored_observed", "stored_calculated")]
                        for r in rows("cod_1575052_columns.csv", survey)]).T
    w = (x > 41.6) & (x < 43.6)
    ax.plot(x[w], k[w] + 350, ".-", ms=2.5, lw=0.6, color=ink)
    ax.plot(x[w], m[w], ".-", ms=2.5, lw=0.6, color=blue)
    ax.text(43.55, 2890, "calculated column, +350", ha="right", fontsize=7.2, color=ink)
    ax.text(43.55, 1930, "observed column", ha="right", fontsize=7.2, color=blue)
    ax.set(xlim=(41.55, 43.65), ylim=(1850, 3000), xlabel="2θ (°)", ylabel="Intensity")
    kinds = [("undecided", "#a9b5bd", "Undecided"), ("right", slate, "Ordered"), ("swapped", rust, "Swapped")]

    def scatter(ax, a, b, sel, limits):
        for kind, c, label in kinds:
            pts = np.array([[max(float(r[a]), limits[0]), max(float(r[b]), limits[0])] for r in sel if verdict(r) == kind])
            ax.scatter(*pts.T, s=11 if kind == "swapped" else 5, lw=0.4 if kind == "swapped" else 0, edgecolor="white",
                       color=c, alpha=1 if kind == "swapped" else 0.55, label=label, zorder=4 if kind == "swapped" else 2)
        ax.plot(limits, limits, color=ink, lw=0.7, ls=":", zorder=1)
        ax.set(xscale="log", yscale="log", xlim=limits, ylim=limits)

    ax = fig.add_subplot(gs[1])
    title(ax, "b", "Relative scatter")
    scatter(ax, "roughness_observed", "roughness_calculated", files, (1e-9, 1))
    ax.set(xlabel="In observed column", ylabel="In calculated column", xticks=[1e-8, 1e-5, 1e-2], yticks=[1e-8, 1e-5, 1e-2])
    fig.legend(*ax.get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(0.99, 0.985), ncol=3, fontsize=7.4, handletextpad=0.1, borderaxespad=0, markerscale=1.6)
    ax = fig.add_subplot(gs[2])
    title(ax, "c", "Weight misfit")
    fits = [r for r in files if r["weight_misfit_observed"] and min(float(r["weight_misfit_" + c]) for c in ("observed", "calculated")) < 0.02]
    scatter(ax, "weight_misfit_observed", "weight_misfit_calculated", fits, (1e-5, 1))
    ax.set(xlabel="From observed column", ylabel="From calculated column", xticks=[1e-4, 1e-2, 1], yticks=[1e-4, 1e-2, 1])
    save(fig, "figure2_columns")


def phase_figure(path):
    z = Archive(path)
    emp = rows("empa.csv")
    usc = rows("usc.csv")
    fig = plt.figure(figsize=(7.1, 5.3))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.107,
        right=0.973,
        bottom=0.11,
        top=0.915,
        hspace=0.60,
        wspace=0.29,
        width_ratios=(1.25, 1),
    )
    ax = fig.add_subplot(gs[0, 0])
    title(ax, "a", "EMPA profiles")
    for i, c, off in [(0, blue, 2.32), (123, blue, 1.16), (216, slate, 0)]:
        x, y, *_ = decode(z.read(f"EMPA/pattern_{i}.json"))
        q = y - np.percentile(y, 20)
        ax.plot(x, q / max(q) + off, color=c, lw=0.73)
        a = next(r for r in emp if int(r["index"]) == i)
        if a["hit"] == "True":
            loc = [float(a[k]) for k in ("low", "high")]
            ax.scatter(
                loc,
                np.interp(loc, x, q) / max(q) + off,
                s=20,
                marker="o",
                facecolor="white",
                edgecolor=c,
                zorder=5,
                lw=1,
            )
        ax.text(9.65, off + 0.81, f"{i}", color=c, weight="bold", fontsize=7.3)
    ax.set(
        xlim=(9.3, 38.4),
        ylim=(-0.11, 3.45),
        yticks=[],
        ylabel="Scaled intensity + offset",
        xlabel="Stored 2θ (°)",
    )
    ax = fig.add_subplot(gs[0, 1])
    title(ax, "b", "Peak pairs by EMPA block")
    blocks = ["0-40", "123-163", "241-281", "323-363", "216-240", "41-81"]
    for j, k in enumerate(blocks):
        a = [r for r in emp if r["block"] == k]
        n = sum(r["hit"] == "True" for r in a)
        c = blue if j < 4 else slate if j == 4 else green
        ax.barh(j, len(a), color="#e4ebee", height=0.56)
        ax.barh(j, n, color=c, height=0.56)
        ax.text(
            43,
            j,
            f"{n}/{len(a)}",
            ha="left",
            va="center",
            fontsize=7.3,
            color=c,
            weight="bold",
        )
    ax.set_yticks(range(6), [k.replace("-", "–") for k in blocks])
    ax.set(
        xlim=(0, 56),
        ylim=(5.6, -0.6),
        xticks=[0, 10, 20, 30, 40],
        xlabel="Distinct patterns",
    )
    ax.axhline(3.5, color=grey, lw=0.6)
    ax = fig.add_subplot(gs[1, :])
    title(ax, "c", "USC Cu–Al, inferred fcc cell")
    fraction = np.array([float(r["al_fraction"]) for r in usc])
    cell = np.array([float(r["fcc_a_from_43"]) for r in usc])
    slope, intercept = np.polyfit(fraction, cell, 1)
    corr = np.corrcoef(fraction, cell)[0, 1]
    ax.scatter(fraction, cell, s=13, color=blue, alpha=0.70, lw=0, zorder=3)
    for limits, style in [
        ([0, fraction.min()], "--"),
        ([fraction.min(), fraction.max()], "-"),
    ]:
        ax.plot(limits, intercept + slope * np.array(limits), color=ink, lw=1, ls=style)
    ax.scatter(0, 3.615, s=24, marker="D", facecolor="white", edgecolor=rust, zorder=4)
    ax.text(0.009, 3.612, "Cu reference, 3.615 Å", color=rust, fontsize=7.5, va="center")
    ax.text(0.003, 3.674, f"{len(usc)} scans, 42.5–43.5°", fontsize=8, weight="bold")
    ax.text(0.003, 3.665, f"Pearson r = {corr:.3f}", color=blue)
    ax.set(
        xlim=(-0.006, 0.30),
        xticks=np.linspace(0, 0.30, 7),
        yticks=[3.61, 3.63, 3.65, 3.67],
        ylim=(3.606, 3.685),
        xlabel="Aluminium fraction in the deposited label",
        ylabel="Cell edge if fcc 111 (Å)",
    )
    ax.grid(axis="y", lw=0.45, color=grey)
    z.close()
    save(fig, "figure4_phases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="original Zenodo opxrd.zip, needed for Figure 4")
    path = parser.parse_args().archive
    OUTPUT.mkdir(exist_ok=True, parents=True)
    axes_figure()
    column_figure()
    if path:
        phase_figure(path)
