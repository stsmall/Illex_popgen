"""Supp Fig S29 -- decay of linkage disequilibrium on the Z and the autosomes in ZZ males.

sigma_D^2 = DD / pi2 per distance bin (pooled sums over regions), from the unphased two-locus statistics in
analysis/steps/09_momentsld/zA_males/ld_regions_{A,Z}.pkl (86 autosomal and nine Z windows of 2 Mb in the 329
ZZ males, pipeline/steps/09_momentsld/zA_males/compute_ld_zA.py). Bands: 2.5-97.5% of 1,000 bootstrap
resamples of windows. The annotated ratio is the model-free curve rescaling (the distance stretch that maps the Z
curve onto the autosomal one) from fit_zA.json, written by pipeline/steps/09_momentsld/zA_males/fit_zA.py.
With --fit, the Ohta-Kimura decay fits from the same json are overlaid (dashed).
Output: supp_figures/figS29_ld_decay_zA.png (supp_figures/figS29_ld_decay_zA_fit.png with --fit)
"""
import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from figstyle import apply, C, despine, save  # noqa: E402

import numpy as np  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

apply()
FIT = "--fit" in sys.argv
MD = Path("/sietch_colab/data_share/illex/popgen_data/analysis/steps/09_momentsld/zA_males")
fit = json.load(open(MD / "fit_zA.json"))
bp = np.array(fit["bp_bins"], float)
mid = (bp[:-1] + bp[1:]) / 2
nb = len(mid)


def sums(g):
    reg = pickle.load(open(MD / f"ld_regions_{g}.pkl", "rb"))["regions"]
    names = reg[next(iter(reg))]["stats"][0]
    iDD, iPi = names.index("DD_0_0"), names.index("pi2_0_0_0_0")
    s = np.array([[r["sums"][b] for b in range(nb)] for r in reg.values()])
    return s[:, :, iDD], s[:, :, iPi]


rng = np.random.default_rng(1)
COL = {"A": C["accent"], "Z": C["warm"]}
fig, ax = plt.subplots(figsize=(5.2, 3.6))
d = np.geomspace(mid[0], mid[-1], 200)
ld = fit["ld_decay"]
for g, lab in (("A", "autosomes (86 windows)"), ("Z", "Z (9 windows)")):
    DD, PI = sums(g)
    y = DD.sum(0) / PI.sum(0)
    assert np.allclose(y, ld[f"sigmaD2_{g}"])
    bs = np.array([(DD[i].sum(0) / PI[i].sum(0)) for i in (rng.integers(0, len(DD), len(DD)) for _ in range(1000))])
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    ax.fill_between(mid, lo, hi, color=COL[g], alpha=0.18, lw=0)
    ax.plot(mid, y, "o", color=COL[g], ms=4.5, label=lab)
    if FIT:
        rho, c = ld[f"rho_per_bp_{g}"], ld[f"floor_{g}"]
        x = rho * d
        ax.plot(d, (10 + x) / (22 + 13 * x + x ** 2) + c, color=COL[g], lw=1.2, ls="--")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("distance between SNPs (bp)")
ax.set_ylabel(r"$\sigma_D^2 = D^2/\pi_2$")
cm = fit["curve_match"]
r, (rl, rh) = cm["ratio"], cm["ratio_CI"]
ax.text(0.97, 0.95, rf"$\rho_Z/\rho_A = {r:.2f}$ ({rl:.2f}–{rh:.2f})", transform=ax.transAxes, ha="right",
        va="top", fontsize=8)
ax.legend(frameon=False, fontsize=8, loc="lower left")
despine(ax)
fig.tight_layout()
save(fig, ROOT / "supp_figures" / ("figS29_ld_decay_zA_fit.png" if FIT else "figS29_ld_decay_zA.png"))
