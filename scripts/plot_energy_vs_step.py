"""Energy per force evaluation of two CELL_OPT runs (h-BN and MoS2, stacking axis compressed by 4 %), current CP2K master vs PR.

Energy per cell relative to the final energy of the PR run of the same crystal. One force evaluation per BFGS step.
Usage: python scripts/plot_energy_vs_step.py   (from the repository root) -> figures/fig_energy_vs_step.{pdf,png}
"""
import gzip
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HA_MEV = 27211.386
CASES = [("hBN_compressed", "h-BN", 2), ("MoS2_compressed", r"MoS$_2$", 20)]  # case, label, y tick spacing [meV]


def energies(path):
    text = gzip.open(path, "rt").read()
    return [float(x) for x in re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[\S+\]:?\s+(\S+)", text)]


plt.rcParams.update({"font.size": 10, "font.family": "Liberation Sans", "mathtext.fontset": "custom",
                     "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic"})
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
for k, (ax, (case, label, ystep)) in enumerate(zip(axes, CASES)):
    e_master = energies("calculations/cell_opt/%s/master/run.out.gz" % case)
    e_pr = energies("calculations/cell_opt/%s/pr/run.out.gz" % case)
    e_ref = e_pr[-1]
    for e, style, name in ((e_master, "o-", "current CP2K master: %d"), (e_pr, "s-", "this PR: %d")):
        ax.plot(range(1, len(e) + 1), [(x - e_ref) * HA_MEV for x in e], style, ms=3.5, lw=1.2,
                color="0.45" if e is e_master else "tab:blue", label=name % len(e))
    ax.set_xlabel("force evaluation (one per BFGS step)")
    ax.set_ylabel(r"$E - E_\mathrm{final}$ (meV per cell)")
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_major_locator(MultipleLocator(ystep))
    ax.set_xlim(0, len(e_master) + 1)
    ax.set_ylim(-0.05 * (e_master[0] - e_ref) * HA_MEV, 1.55 * (e_master[0] - e_ref) * HA_MEV)
    ax.grid(alpha=0.3)
    ax.text(0.03, 0.96, "(%s) %s" % ("ab"[k], label), transform=ax.transAxes, va="top", ha="left")
    ax.legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1,
              fontsize=8.5, title="force evaluations", title_fontsize=8.5)
fig.tight_layout()
fig.savefig("figures/fig_energy_vs_step.pdf")
fig.savefig("figures/fig_energy_vs_step.png", dpi=200)
