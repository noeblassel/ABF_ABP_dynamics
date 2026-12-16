#!/usr/bin/env python3
# plot_regimes.py (Noe Blassel, December 2026)
# Relative entropy decay in the four regimes of Table 1 (Figure 2)
# Usage:  python3 plot_scripts/plot_regimes.py

from collections import namedtuple
import os
import numpy as np
import plot_potentials as pc   # first: sets the matplotlib backend
import plot_rates as pr
import matplotlib.pyplot as plt
import seaborn as sns

Regime = namedtuple("Regime", "name label nx ny theta")   # label: LaTeX, for regime_constants.txt; theta: (D, rho, C, alpha)
REGIMES = [Regime("rho", r"\rho \gg \alpha,\, R_\alpha,\, M", 512, 48, (3, 3600, 0.025, 1.8)),
           Regime("M", r"M \gg \alpha,\, R_\alpha,\, \rho", 1024, 96, (3, 25, 20, 1)),
           Regime("R", r"R_\alpha \gg \alpha,\, \rho,\, M", 512, 48, (0.5, 1, 0.5, 1)),
           Regime("rhoM", r"\rho,\, M \gg \alpha,\, R_\alpha \ (M = C\rho)", 512, 48, (3, 3600, 1, 1.8))]
REG = os.path.join(pr.RES, "regimes")   # RES of the Figure 2 runs (README.md)
H_HI = 1e-2                             # predicted slopes start where H = H_HI
VMAX_V = 12.0                           # potential colour range
COLORS = {"abf": sns.color_palette("deep")[1], "abp": sns.color_palette("deep")[0]}

# potential (left), H(psi | psi_inf_h) with the predicted slopes (right); returns the measured rates
def plot_regime(r, R_alpha):
    D, rho, C, alpha = r.theta
    p = pr.predicted_rates(*r.theta, R_alpha)
    fig, (axV, axH) = plt.subplots(1, 2, figsize=(10.0, 3.6), width_ratios=[1, 1.25], constrained_layout=True)
    ymax = 1.05 * (C / (2 * np.pi) + np.sqrt(2 * VMAX_V / rho))   # channel + region where V + D <= VMAX_V
    im = pc.draw_potential(axV, D, rho, C, ymax, VMAX_V)
    axV.set(xlabel=r"$x_1$", ylabel=r"$x_2$")
    pc.colorbar(fig, im, r"$V + D$", ax=axV, shrink=0.85, pad=0.02)
    measured, tmax = {}, 0
    for m in ("abf", "abp"):
        t, H = pr.load_entropy(os.path.join(pr.resdir(REG, r.nx, r.ny), pr.run_name(m, *r.theta) + "_trace.txt"))
        measured[m] = pr.fit_rate(t, H)[0]
        n = pr.fit_end(H) + 1
        t, H = t[:n], H[:n]
        tmax, i0, tt = max(tmax, t[-1]), np.argmax(H <= H_HI), np.linspace(0, t[-1], 200)
        axH.plot(t, H, color=COLORS[m], lw=1.6, zorder=1 if m == "abf" else 2,
                 label=rf"{m.upper()} (slope ${measured[m]:#.3g}$)")
        axH.plot(tt, H[i0] * np.exp(-p[m] * (tt - t[i0])), color=COLORS[m], lw=1.1, ls="--",
                 label=rf"$\lambda_\alpha^{{\rm {m.upper()}}} = {p[m]:#.3g}$")
    axH.set_yscale("log")
    axH.set_xlim(0, tmax)
    axH.set_ylim(pr.FIT_LO / 2, None)
    axH.set(xlabel=r"$t$", ylabel=r"$H(\psi_t \,|\, \psi_{h,\infty})$")
    axH.legend(frameon=False, fontsize="small", loc="upper right")
    sns.despine(fig=fig)
    pc.save(fig, f"plots/regime_D{D:g}_rho{rho:g}_C{C:g}_alpha{alpha:g}")
    return measured

# parameters, R_alpha, predicted and measured rates of each regime
def write_constants(R_alpha, measured, out="plots/regime_constants.txt"):
    cols = ("D", "rho", "M/rho", "alpha", "R_alpha", "M", "pred_ABF", "pred_ABP", "meas_ABF", "meas_ABP")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write("# regime figures (plot_regimes.py): R_alpha = spectral gap of exp(-A/(1+alpha)), A = D cos(4 pi x1)\n")
        f.write("# " + " ".join(f"{c:>10}" for c in cols) + "   regime\n")
        for r in REGIMES:
            p, meas = pr.predicted_rates(*r.theta, R_alpha), measured.get(r.name, {})
            vals = [*r.theta, p["R"], p["M"], p["abf"], p["abp"], meas.get("abf", np.nan), meas.get("abp", np.nan)]
            f.write("  " + " ".join(f"{v:10.5g}" for v in vals) + f"   {r.label}\n")
    print(f"wrote {out}")

def main():
    pc.set_theme()
    R_alpha, measured = pr.load_R_alpha(), {}
    for r in REGIMES:
        try:
            measured[r.name] = plot_regime(r, R_alpha)
        except (OSError, ValueError, IndexError) as e:   # runs missing or unfinished
            print(f"skip regime {r.name}: {e}")
    write_constants(R_alpha, measured)

if __name__ == "__main__":
    main()
