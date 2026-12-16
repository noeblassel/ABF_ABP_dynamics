#!/usr/bin/env python3
# plot_rates.py (Noe Blassel, December 2026)
# Measured and predicted convergence rates of the runs of run_rates.sh: Figure 3, with a printed table
# Usage:  python3 plot_scripts/plot_rates.py [--resdir DIR] [--points FILE]

import argparse
import glob
import os
import re
import sys
import numpy as np
import plot_potentials as pc   # first: sets the matplotlib backend
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.patches import Patch, Rectangle
import seaborn as sns
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "run_scripts"))
from rates import RES, NX, NY, key, run_name, resdir, load_R_alpha, predicted_rates   # shared with run_list.py

NAME = re.compile(r"(abf|abp)_alpha([^_]+)_D([^_]+)_rho([^_]+)_C(.+)_trace\.txt$")
FIT_LO, FIT_HI = 1e-11, 1e-6   # fit window for H(psi | psi_inf_h)
SHEAR_MAX = 0.4                # under-resolution threshold on the channel shear per mesh cell C sqrt(rho)/nx
SHEAR_LABEL = rf"under-resolved ($(M/\rho)\sqrt{{\rho}}/n_x > {SHEAR_MAX:g}$)"

# times and H(psi | psi_inf_h) of a trace
def load_entropy(trace):
    return np.loadtxt(trace, usecols=(0, 5), unpack=True)

# end of the fit window: first H < FIT_LO
def fit_end(H):
    return np.argmax(H < FIT_LO) if (H < FIT_LO).any() else len(H)

# measured rate (see Section 3.2), and the relative spread of fits on two half-windows
def fit_rate(t, H):
    idx = np.where(H[:fit_end(H)] < FIT_HI)[0]
    if len(idx) < 10:
        return np.nan, np.nan
    slope = lambda k: -np.polyfit(t[k], np.log(H[k]), 1)[0]
    rate, half = slope(idx), len(idx) // 2
    return rate, max(abs(slope(idx[:half]) - rate), abs(slope(idx[half:]) - rate)) / rate

# ABP/ABF rate ratios
def predicted_ratio(D, rho, C, alpha, R_alpha):
    p = predicted_rates(D, rho, C, alpha, R_alpha)
    return p["abp"] / p["abf"]

def under_resolved(rho, C, nx):
    return C * np.sqrt(rho) / nx > SHEAR_MAX

# fits of the traces of resdir, optionally only at the points of a points file: {(D, rho, C, alpha): {"abf": (rate,
# spread), "abp": (rate, spread)}}; at alpha = 0 only ABF is used, as both methods are the unbiased dynamics
def collect(resdir, points=None):
    keep = {key(*row) for row in np.loadtxt(points, usecols=(1, 2, 3, 4), ndmin=2)} if points else None
    runs = {}
    for trace in sorted(glob.glob(os.path.join(resdir, "*_trace.txt"))):
        m = NAME.search(os.path.basename(trace))
        k = m and key(*map(float, m.group(3, 4, 5, 2)))   # (D, rho, C, alpha)
        if m and (keep is None or k in keep):
            runs.setdefault(k, {})[m[1]] = fit_rate(*load_entropy(trace))
    for k, run in runs.items():
        if k[3] == 0 and "abf" in run:
            run.setdefault("abp", run["abf"])
    return {k: run for k, run in runs.items() if len(run) == 2}

# measured vs predicted rates, and the limit 1 + alpha/(1 + C^2) of their ratio
def print_table(runs, R_alpha):
    print(" ".join(f"{n:>6}" for n in ("D", "rho", "C", "alpha")) + f" | {'meas ABF':>9} {'pred':>8} "
          f"{'meas ABP':>9} {'pred':>8} | {'ratio':>6} {'pred':>6} {'limit':>6} | spread")
    for k, run in sorted(runs.items()):
        p, (abf, spread_abf), (abp, spread_abp) = predicted_rates(*k, R_alpha), run["abf"], run["abp"]
        print(" ".join(f"{v:6g}" for v in k) + f" | {abf:9.4g} {p['abf']:8.4g} {abp:9.4g} {p['abp']:8.4g} | "
              f"{abp / abf:6.3f} {p['abp'] / p['abf']:6.3f} {1 + k[3] / (1 + k[2] ** 2):6.3f} | "
              f"{max(spread_abf, spread_abp):.1e}")

# rate-ratio heatmaps over (M/rho, alpha), one row per rho: measured, predicted, and their quotient (Figure 3)
def plot_channel_heatmaps(runs, R_alpha, nx, out):
    pc.set_theme(**{"hatch.linewidth": 0.5})
    ink = sns.axes_style()["text.color"]
    D = min(k[0] for k in runs)
    rhos, Cs, alphas = (sorted({k[i] for k in runs}) for i in (1, 2, 3))
    rhos = rhos[::-1]
    grid = lambda f: [np.array([[f(D, rho, C, al) if (D, rho, C, al) in runs else np.nan for C in Cs] for al in alphas])
                      for rho in rhos]   # [row][alpha, C], NaN where there is no run
    meas, pred = grid(lambda *k: runs[k]["abp"][0] / runs[k]["abf"][0]), grid(lambda *k: predicted_ratio(*k, R_alpha))
    data = [meas, pred, [m / p for m, p in zip(meas, pred)]]          # data[column][row]
    rmax, dev = np.nanmax(meas + pred), np.nanmax(np.abs(np.array(data[2]) - 1))
    norms = [LogNorm(1, rmax), LogNorm(1, rmax), Normalize(1 - dev, 1 + dev)]   # quotient centred at 1
    cmaps = [sns.color_palette("Blues", as_cmap=True)] * 2 + [sns.color_palette("vlag", as_cmap=True)]
    dense = max(len(Cs), len(alphas)) > 8     # fine grids: no cell values, every other tick label
    labels = lambda values: [f"${v:g}$" if not dense or i % 2 == 0 else "" for i, v in enumerate(values)]
    fig, axes = plt.subplots(len(rhos), 3, figsize=(10.5, 3.0 * len(rhos) + 1.6), squeeze=False,
                             constrained_layout=True)
    for c, title in enumerate(["measured", "predicted", "measured / predicted"]):
        for i, rho in enumerate(rhos):
            ax = axes[i, c]
            sns.heatmap(data[c][i], ax=ax, cmap=cmaps[c], norm=norms[c], annot=not dense, fmt=".2f",
                        annot_kws={"fontsize": 7.5}, cbar=False, xticklabels=labels(Cs), yticklabels=labels(alphas),
                        linewidths=0 if dense else 0.5, linecolor="white", square=True)
            ax.invert_yaxis()
            ax.tick_params(length=0)
            ax.tick_params(axis="y", rotation=0)
            bad = [j for j, C in enumerate(Cs) if under_resolved(rho, C, nx)]   # right-hand block of columns
            if c != 1 and bad:
                ax.add_patch(Rectangle((bad[0], 0), len(Cs) - bad[0], len(alphas), fill=False, hatch="////", lw=0,
                                       edgecolor=ink, alpha=0.35))
            if i == 0:
                ax.set_title(title)
            ax.set(xlabel=r"$M/\rho$" if i == len(rhos) - 1 else "",
                   ylabel=rf"$\rho = {rho:g}$" + "\n" + r"$\alpha$" if c == 0 else "")
        cb = pc.colorbar(fig, axes[0, c].collections[0], ax=axes[:, c], location="bottom", shrink=0.85, pad=0.01)
        ticks = [t for t in (1, 1.5, 2, 3, 5, 9) if t <= rmax] if c < 2 else \
                np.round(np.arange(np.ceil((1 - dev) * 10), np.floor((1 + dev) * 10) + 1) / 10, 1)
        cb.set_ticks(ticks, labels=pc.tex(ticks))
        cb.minorticks_off()
    if any(under_resolved(rho, C, nx) for rho in rhos for C in Cs):
        fig.legend(handles=[Patch(facecolor="none", edgecolor=ink, alpha=0.5, hatch="////", label=SHEAR_LABEL)],
                   loc="outside lower center", frameon=False)
    fig.suptitle("ABP/ABF speedup")
    pc.save(fig, out, pdf_dpi=200)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resdir", default=resdir(RES, NX, NY))
    ap.add_argument("--points", help="only the points of this points file")
    args = ap.parse_args()
    runs, R_alpha = collect(args.resdir, args.points), load_R_alpha()
    print_table(runs, R_alpha)
    tag = os.path.basename(os.path.normpath(args.resdir))
    nx = int(re.search(r"_nx(\d+)_", tag)[1])
    plot_channel_heatmaps(runs, R_alpha, nx, os.path.join("plots", "rate_ratio_maps_" + tag))

if __name__ == "__main__":
    main()
