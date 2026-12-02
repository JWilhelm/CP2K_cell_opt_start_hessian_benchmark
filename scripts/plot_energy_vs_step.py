"""Energy per force evaluation of two CELL_OPT runs (h-BN and MoS2, stacking axis compressed by 4 %), current CP2K master vs PR.

Energy per cell relative to the lowest energy of the two runs of the same crystal, on a logarithmic axis. Energies
below 1e-3 meV (the convergence criteria do not resolve the energy below that, and the lowest point is 0) are drawn on
one row labelled "<10^-3". One force evaluation per BFGS step; the last force evaluation of every run (CP2K's
re-evaluation of the energy at the converged cell) is counted but not drawn.
Usage: python scripts/plot_energy_vs_step.py   (from the repository root) -> figures/fig_energy_vs_step.{pdf,png}
"""
import gzip
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, MultipleLocator

HA_MEV = 27211.386
E_FLOOR = 1e-4  # meV, row for all energies below 1e-3 meV
CASES = [("hBN_compressed", "h-BN"), ("MoS2_compressed", r"MoS$_2$")]


def energies(path):
    text = gzip.open(path, "rt").read()
    return [float(x) for x in re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[\S+\]:?\s+(\S+)", text)]


plt.rcParams.update({"font.size": 10, "font.family": "Liberation Sans", "mathtext.fontset": "custom",
                     "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic"})
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
for k, (ax, (case, label)) in enumerate(zip(axes, CASES)):
    e_master = energies("calculations/cell_opt/%s/master/run.out.gz" % case)[:-1]  # without the re-evaluation
    e_pr = energies("calculations/cell_opt/%s/pr/run.out.gz" % case)[:-1]
    e_ref = min(e_master + e_pr)
    for e, style, name in ((e_master, "o-", "current CP2K master: %d"), (e_pr, "s-", "this PR: %d")):
        ax.plot(range(1, len(e) + 1), [d if d >= 1e-3 else E_FLOOR for d in ((x - e_ref) * HA_MEV for x in e)], style, ms=3.5, lw=1.2,
                color="0.45" if e is e_master else "tab:blue", label=name % (len(e) + 1))
    ax.set_xlabel("force evaluation (one per BFGS step)")
    ax.set_ylabel(r"$E - E_\mathrm{min}$ (meV per cell)")
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.set_yscale("log")
    ax.set_yticks([E_FLOOR] + [10.0**k for k in range(-3, 5)])
    ax.set_yticklabels(["<10$^{-3}$"] + ["10$^{%d}$" % k for k in range(-3, 5)])
    ax.yaxis.set_minor_locator(FixedLocator([m * 10.0**k for k in range(-3, 4) for m in range(2, 10)]))
    ax.axhline(3e-4, color="black", lw=0.6, ls=":")
    ax.set_xlim(0, len(e_master) + 2)
    ax.set_ylim(5e-5, 1e4)
    ax.grid(alpha=0.3)
    ax.text(0.03, 0.96, "(%s) %s" % ("ab"[k], label), transform=ax.transAxes, va="top", ha="left")
    ax.legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1,
              fontsize=8.5, title="force evaluations", title_fontsize=8.5)
fig.tight_layout()
fig.savefig("figures/fig_energy_vs_step.pdf")
fig.savefig("figures/fig_energy_vs_step.png", dpi=200)
