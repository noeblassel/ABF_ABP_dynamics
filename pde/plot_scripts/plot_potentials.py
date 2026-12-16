# plot_potentials.py (Noe Blassel, December 2026)
# potential definition, and plotting utilities shared by plot_rates.py and plot_regimes.py

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# common figure style
def set_theme(**rc):
    sns.set_theme(context="paper", style="ticks", font_scale=1.45,
                  rc={"text.usetex": True, "font.family": "serif", "font.serif": ["Computer Modern Roman"], **rc})

# tick labels
def tex(values):
    return [f"${v:g}$" for v in values]

# V + D on [0,1] x [-ymax, ymax], clipped at vmax, with contours every D/2
def draw_potential(ax, D, rho, C, ymax, vmax, n=801):
    X1, X2 = np.meshgrid(np.linspace(0, 1, n), np.linspace(-ymax, ymax, n))
    V = D * (np.cos(4 * np.pi * X1) + 1) + 0.5 * rho * (X2 - C / (2 * np.pi) * np.sin(2 * np.pi * X1)) ** 2
    im = ax.imshow(np.minimum(V, vmax), origin="lower", extent=(0, 1, -ymax, ymax), aspect="auto", vmin=0, vmax=vmax,
                   cmap=sns.color_palette("Blues_r", as_cmap=True), interpolation="bilinear", zorder=-2)
    ax.contour(X1, X2, V, levels=np.arange(D / 2, 4 * D, D / 2), colors=sns.axes_style()["text.color"],
               linewidths=0.4, alpha=0.45, zorder=-1)
    ax.set_rasterization_zorder(0)   # image + contours rasterized in vector outputs
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1], labels=tex([0, 0.25, 0.5, 0.75, 1]))
    return im

# colorbar without outline
def colorbar(fig, im, label=None, **kw):
    cb = fig.colorbar(im, **kw)
    cb.outline.set_visible(False)
    if label:
        cb.set_label(label)
    return cb

# png at 200 dpi, pdf with rasterized parts at pdf_dpi
def save(fig, out, pdf_dpi=150):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(f"{out}.png", dpi=200)
    fig.savefig(f"{out}.pdf", dpi=pdf_dpi)
    plt.close(fig)
    print(f"wrote {out}.png/.pdf")
