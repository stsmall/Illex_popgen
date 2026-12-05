"""Fig 3 -- demography + chr2 inversion frequency history, ONE combined figure.

Panel a: population size history (composite) -- Ne over time, overlaying (each with
    computed, not fabricated, uncertainty where available) Stairway Plot 2
    (median + 95% CI), the moments 2-epoch growth model + its Godambe (GIM)
    parameter-CI envelope. GONE2 is not shown (dropped 2026-12-05: it needs every chromosome to span >20 cM, so it
    cannot run at the ReLERNN rate of 0.24 cM/Mb, and an assumed rate is not informative). Same plotting logic
    and data as fig3a_demography_composite.py (same directory), the standalone
    version of this panel:
      - stairway: steps/08_demography/stairway_out/*.final.summary
      - moments: analytic 2-epoch exponential-growth curve (N_ANC=547928,
        N0=6808096, T=769519 generations) + N(t) envelope from
        steps/08_demography/moments_godambe_uncert.json (GIM_uncert on a
        chromosome-block bootstrap of the folded SFS)

Panel b: chr2 inversion frequency history of the derived 2a arrangement under the balancing model (B) with
    gene flux, the model favoured by the ABC-SMC model choice, with parameters from neural posterior estimation
    (NPE). Pointwise quantiles (50% and 95%) and median of 400 trajectories re-simulated from NPE posterior draws
    on the inversion's neutral baseline. Individual trajectories are not drawn (they are in Supplementary Fig. S14,
    scripts/figS10b_npe_trajectories.py). Data: data/inversion_abc/traj_quantiles_npe_f1.csv, written by
    illex/abc/npe/plot_npe.py in the msinv repository (branch illex/trajectory-abc).
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, "/sietch_colab/data_share/illex/popgen_data/analysis/manuscript")
from figstyle import apply, C, OKABE, despine, save
apply()
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

# =====================================================================
# Panel a data -- identical sources/logic to fig3a_demography_composite.py
# =====================================================================
STAIRWAY = ("/sietch_colab/data_share/illex/popgen_data/analysis/steps/08_demography/"
            "stairway_out/Illex_illecebrosus_baker633.final.summary")
GODAMBE = ("/sietch_colab/data_share/illex/popgen_data/analysis/steps/08_demography/"
           "moments_godambe_uncert.json")

COL_STAIRWAY = C["accent"]   # "#0072B2" blue
COL_MOMENTS = C["warm"]      # "#D55E00" vermillion

N_ANC = 547928
N0 = 6808096
T_GROW_MOMENTS = 769519  # generations of growth, generations ~= years
t_growth = np.geomspace(1, T_GROW_MOMENTS, 400)
n_growth = N0 * (N_ANC / N0) ** (t_growth / T_GROW_MOMENTS)
t_flat = np.geomspace(T_GROW_MOMENTS, 3_000_000, 50)
n_flat = np.full_like(t_flat, N_ANC)
t_moments = np.concatenate([t_growth, t_flat])
n_moments = np.concatenate([n_growth, n_flat])

sw = pd.read_csv(STAIRWAY, sep="\t")
sw = sw.drop_duplicates(subset=["year"]).sort_values("year")
sw = sw[sw["year"] > 0]

# =====================================================================
# Panel b data -- NPE posterior trajectories (model B, gene flux)
# =====================================================================
TRAJ = Path(__file__).resolve().parents[1] / "data" / "inversion_abc" / "traj_quantiles_npe_f1.csv"
tq = pd.read_csv(TRAJ)
P_NOW = 0.602  # 2a frequency over the 619 karyotyped individuals (karyotype_final 223/299/97)

# one consistent accent for the inversion-frequency data, distinct from the
# colours already spoken for in panel a (blue/vermillion)
COL_BB = OKABE[7]     # "#CC79A7" reddish purple

# =====================================================================
# Figure
# =====================================================================
fig = plt.figure(figsize=(7.8, 6.6))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 0.92],
              hspace=0.42, wspace=0.28)

LETTER_KW = dict(fontweight="bold", fontsize=13)

# ---- a: demography composite (fig3a_demography_composite.py, verbatim) ----
ax_a = fig.add_subplot(gs[0, :])

# moments Godambe (GIM) parameter-CI envelope on N(t)
gd = json.load(open(GODAMBE))
env = gd["nt_envelope"]
ax_a.fill_between(env["t"], env["lo"], env["hi"], color=COL_MOMENTS, alpha=0.16,
                  linewidth=0, zorder=2, label="_nolegend_")

ax_a.fill_between(sw["year"], sw["Ne_2.5%"], sw["Ne_97.5%"],
                  color=COL_STAIRWAY, alpha=0.15, linewidth=0, zorder=1,
                  label="_nolegend_")
ax_a.plot(sw["year"], sw["Ne_median"], color=COL_STAIRWAY, linewidth=1.4,
          zorder=4, label="Stairway Plot 2 (median, 95% CI)")
ax_a.plot(t_moments, n_moments, color=COL_MOMENTS, linewidth=1.8, linestyle="--",
          zorder=5, label="moments 2-epoch growth (model, 95% GIM CI)")

ax_a.set_xscale("log")
ax_a.set_yscale("log")
ax_a.set_xlim(1, 3_000_000)
ax_a.set_ylim(2e4, 2e7)
ax_a.set_xlabel("Generations before present")
ax_a.set_ylabel(r"Effective population size ($N_e$)")
ax_a.yaxis.set_major_formatter(mticker.FuncFormatter(
    lambda v, _: f"{v/1e6:g}M" if v >= 1e6 else f"{v/1e3:g}k"))
despine(ax_a)
_leg = ax_a.legend(loc="lower left", handlelength=1.8, fontsize=8.0,
                   borderaxespad=0.4, labelspacing=0.35)
_leg.set_zorder(20)
ax_a.text(-0.085, 1.04, "a", transform=ax_a.transAxes, **LETTER_KW)
ax_a.set_title("Population size history", loc="left", pad=8,
               fontsize=11, fontweight="normal", color=C["muted"])

# ---- b: posterior trajectory of the derived arrangement -------------------
ax_bi = fig.add_subplot(gs[1, :])
tk = tq["t_gen"] / 1e3
ax_bi.fill_between(tk, tq["q025"], tq["q975"], color=COL_BB, alpha=0.16, lw=0, zorder=1, label="95%")
ax_bi.fill_between(tk, tq["q25"], tq["q75"], color=COL_BB, alpha=0.32, lw=0, zorder=2, label="50%")
ax_bi.plot(tk, tq["q50"], lw=2.0, color=COL_BB, zorder=4, solid_capstyle="round", label="median")
ax_bi.axhline(P_NOW, lw=0.8, ls="--", color=C["ink"], zorder=2)
ax_bi.set_xlim(-14, 1000)   # present (0 ka) at LEFT, to match panel a
ax_bi.set_ylim(0, 0.8)
ax_bi.set_yticks([0, 0.2, 0.4, P_NOW])
ax_bi.set_yticklabels(["0", "0.2", "0.4", f"{P_NOW:.3f}"])
ax_bi.set_xlabel("Time before present (ka, 1 generation = 1 year)")
ax_bi.set_ylabel("Frequency of derived\n(2a) arrangement", linespacing=1.3)
despine(ax_bi)
ax_bi.legend(loc="center right", fontsize=8.0, title="posterior", title_fontsize=8.0)
ax_bi.text(8, P_NOW + 0.035, f"$p = {P_NOW:.3f}$ today", fontsize=9, color=C["ink"], ha="left", va="bottom")
ax_bi.text(-0.085, 1.06, "b", transform=ax_bi.transAxes, **LETTER_KW)
ax_bi.set_title("Inversion frequency history", loc="left", pad=8,
                fontsize=11, fontweight="normal", color=C["muted"])

OUT = "/sietch_colab/data_share/illex/popgen_data/illex_manuscript/figures/fig4_demography.png"
save(fig, OUT)
