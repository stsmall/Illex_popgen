"""Supp Fig S12 -- validation at the full length of the inversion.

Marginal posteriors of the balancing model with gene flux from the 40-kb NPE (data/inversion_abc/npe_posterior_f1.csv,
msinv_pboot_wt results/illex/npe_karyofix/f1/posterior_samples.csv) and from rejection ABC on simulations of the
full 18.96-Mb inversion with short conversion tracts and long tracts (data/inversion_abc/fulllen_abc_posterior.csv,
msinv branch illex/fulllength, results/illex/npe_full/ext_final/abc/posterior_rejection_tol0.01.csv, written by
illex/abc/npe/abc_reject_full.py, column weight = region importance weight). The gene-flux panel compares the 40-kb
rate with the summed per-site rate of the two full-length processes. The long-tract panels add the quantile-regression
forest posterior at the observed statistics (data/inversion_abc/fulllen_qrf_posterior.csv, from
illex/abc/npe/llong_qrf.py) and the log-uniform prior.
Output: supp_figures/figS12_fulllength.png
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from figstyle import apply, C, despine, save  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

apply()
D = ROOT / "data" / "inversion_abc"
npe = pd.read_csv(D / "npe_posterior_f1.csv")
abc = pd.read_csv(D / "fulllen_abc_posterior.csv")
qrf = pd.read_csv(D / "fulllen_qrf_posterior.csv")
wa = abc["weight"].to_numpy() / abc["weight"].sum()

COL = {"npe": "#0072B2", "abc": "#D55E00", "qrf": "#009E73", "prior": C["muted"]}
LAB = {"npe": "40 kb, NPE", "abc": "18.96 Mb, rejection ABC", "qrf": "18.96 Mb, regression forest",
       "prior": "prior (18.96 Mb)"}

full = {
    "t_inv": abc["t_inv"] / 1e3,
    "t_sel": abc["u_sel"] * abc["t_inv"] / 1e3,
    "p0": abc["log10_p0"],
    "s": abc["log10_s"],
    "p_star": abc["p_star"],
    "flux": np.log10(10 ** abc["log10_gamma"] + 10 ** abc["log10_c_long"]),
}
kb = {
    "t_inv": npe["t_inv"] / 1e3, "t_sel": npe["t_sel"] / 1e3, "p0": np.log10(npe["p0"]),
    "s": np.log10(npe["s"]), "p_star": npe["p_star"], "flux": np.log10(npe["gamma"]),
}
PANELS = [
    ("t_inv", "barrier age, $t_\\mathrm{inv}$ (ka)", np.linspace(100, 1500, 57)),
    ("t_sel", "onset of selection, $t_\\mathrm{sel}$ (ka)", np.linspace(0, 1500, 61)),
    ("p0", "founding frequency, $\\log_{10} p_0$", np.linspace(-3, np.log10(0.3), 41)),
    ("s", "selection coefficient, $\\log_{10} s$", np.linspace(-6, -1, 41)),
    ("p_star", "equilibrium frequency, $p^{*}$", np.linspace(0.3, 0.95, 53)),
    ("flux", "gene flux, $\\log_{10}$ per site per generation", np.linspace(-11, -5, 49)),
]


def step(ax, v, w, bins, col, lab):
    h, e = np.histogram(v, bins=bins, weights=w, density=True)
    ax.stairs(h, e, color=col, lw=1.4, label=lab)


fig, axes = plt.subplots(2, 4, figsize=(12, 5.6))
axes = axes.ravel()
for i, (k, xl, bins) in enumerate(PANELS):
    ax = axes[i]
    step(ax, kb[k], None, bins, COL["npe"], LAB["npe"])
    step(ax, full[k], wa, bins, COL["abc"], LAB["abc"])
    ax.set_xlabel(xl)
    ax.set_yticks([])
    despine(ax, keep=("bottom",))
    ax.set_title("abcdef"[i], loc="left")
axes[2].axvline(-1, color=C["muted"], ls=":", lw=1)
axes[2].text(-0.97, axes[2].get_ylim()[1] * 0.98, "40-kb\nprior limit", ha="left", va="top", fontsize=8,
             color=C["muted"])
axes[5].text(0.02, 0.97, "18.96 Mb: short + long tracts", transform=axes[5].transAxes, ha="left", va="top",
             fontsize=8, color=COL["abc"])

# long tracts: rate and mean length
for ax, col, lo, hi, xl, t in ((axes[6], "log10_c_long", -11, -5.5, "long-tract rate, $\\log_{10} c_\\mathrm{long}$", "g"),
                               (axes[7], "log10_l_long", 3, np.log10(5e6), "mean long-tract length, $\\log_{10}$ bp", "h")):
    bins = np.linspace(lo, hi, 41)
    ax.stairs(np.full(len(bins) - 1, 1 / (hi - lo)), bins, color=COL["prior"], lw=1.1, ls="--", label=LAB["prior"])
    step(ax, abc[col], wa, bins, COL["abc"], LAB["abc"])
    wcol = "w_" + col.split("_", 1)[1]
    step(ax, qrf[col], qrf[wcol], bins, COL["qrf"], LAB["qrf"])
    ax.set_xlabel(xl)
    ax.set_yticks([])
    despine(ax, keep=("bottom",))
    ax.set_title(t, loc="left")

h1, l1 = axes[0].get_legend_handles_labels()
h2, l2 = axes[7].get_legend_handles_labels()
fig.legend(h1 + [h2[0], h2[2]], l1 + [l2[0], l2[2]], loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.05, 1, 1))
save(fig, ROOT / "supp_figures" / "figS12_fulllength.png")
