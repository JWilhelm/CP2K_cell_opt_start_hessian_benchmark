"""Figure for the CELL_OPT start-Hessian benchmark on 239 crystals (cp2k/cp2k#6748).

(a) force evaluations with the PR (USE_MODEL_HESSIAN T, lowest start-Hessian eigenvalue 0.1 Ha/bohr^2) against the
    unit start Hessian of the current CP2K master, one point per start cell where both converge;
(b) total force evaluations and (c) number of optimizations whose energy rises more than 10 meV above the start
    energy, for the unit start Hessian and the model Hessian with lowest eigenvalue 1e-3, 1e-2 and 0.1 Ha/bohr^2,
    over the start cells where all four converge;
(d)-(f) the same for the layered crystals only (2H-MoS2, CdI2, graphite and h-BN structure types).
Usage: python plot_239_crystals.py summary_cell_opt_239_crystals.csv figures/fig_239_crystals.png
"""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, MultipleLocator, NullFormatter

from real_crystals import real_crystals

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 10, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
SETTINGS = ["unit", "e3", "e2", "e1"]
LABELS = ["unit\n(current\nmaster)", "model,\n$10^{-3}$", "model,\n$10^{-2}$", "model,\n0.1 (PR)"]
GREY, BLUE = "#7f7f7f", "#1f5fa8"

by_start = {}
for row in csv.DictReader(open(sys.argv[1])):
    by_start.setdefault((row["crystal"], row["start"]), {})[row["setting"]] = row


def converged(start, settings):
    return all(s in start and start[s]["conv"] == "True" for s in settings)


LAYERED_TYPES = {"2H-MoS2", "CdI2", "graphite", "h-BN"}
structure_type = {name: proto for name, (proto, _, _) in real_crystals().items()}
layered = {k: v for k, v in by_start.items() if structure_type[k[0]] in LAYERED_TYPES}
n_layered_crystals = len({k[0] for k in layered})


def draw_row(ax, starts, labels, title, scale, total_tick, rising_tick):
    pairs = [v for v in starts.values() if converged(v, ["unit", "e1"])]
    n_unit = [int(v["unit"]["n"]) for v in pairs]
    n_pr = [int(v["e1"]["n"]) for v in pairs]
    all_four = [v for v in starts.values() if converged(v, SETTINGS)]
    total = [sum(int(v[s]["n"]) for v in all_four) / scale for s in SETTINGS]
    rising = [sum(float(v[s]["dE_max"]) > 10.0 for v in all_four) for s in SETTINGS]

    ax[0].plot([5, 300], [5, 300], color="black", lw=0.8, ls="--")
    ax[0].scatter(n_unit, n_pr, s=9 if len(pairs) > 50 else 16, color=BLUE, alpha=0.6, lw=0)
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    for axis in (ax[0].xaxis, ax[0].yaxis):
        axis.set_major_locator(FixedLocator([10, 20, 50, 100, 200]))
        axis.set_minor_locator(FixedLocator([30, 40, 60, 70, 80, 90, 300]))
        axis.set_minor_formatter(NullFormatter())
        axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%d"))
    ax[0].set_xlim(8, 250)
    ax[0].set_ylim(8, 250)
    ax[0].set_xlabel("force evaluations, current master")
    ax[0].set_ylabel("force evaluations, PR")
    colors = [GREY, BLUE, BLUE, BLUE]
    alphas = [1, 0.35, 0.6, 1]
    for i in range(4):
        ax[1].bar(i, total[i], color=colors[i], alpha=alphas[i])
        ax[2].bar(i, rising[i], color=colors[i], alpha=alphas[i])
    ax[1].set_ylabel("force evaluations" + (" (thousands)" if scale == 1000 else ""))
    ax[1].yaxis.set_major_locator(MultipleLocator(total_tick))
    ax[1].yaxis.set_minor_locator(MultipleLocator(total_tick / 5))
    ax[2].set_ylabel("runs rising > 10 meV")
    ax[2].yaxis.set_major_locator(MultipleLocator(rising_tick))
    ax[2].yaxis.set_minor_locator(MultipleLocator(rising_tick / 5))
    for a in ax[1:]:
        a.set_xlabel("start Hessian", fontsize=8)
        a.set_xticks(range(4))
        a.set_xticklabels(LABELS, fontsize=7.5)
    for a, label in zip(ax, labels):
        a.text(0.03, 0.97, f"({label})", transform=a.transAxes, ha="left", va="top", fontweight="bold")
    ax[1].set_ylim(0, 1.15 * max(total))
    ax[2].set_ylim(0, 1.15 * max(rising))
    ax[1].set_title(title.format(n_pairs=len(pairs)), fontsize=10)
    print(title.format(n_pairs=len(pairs)), "| evaluations", sum(n_unit), sum(n_pr),
          "fewer", sum(p < u for u, p in zip(n_unit, n_pr)), "more", sum(p > u for u, p in zip(n_unit, n_pr)),
          "| all four", len(all_four), "total", dict(zip(SETTINGS, total)), "rising", dict(zip(SETTINGS, rising)))


fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.6), gridspec_kw={"width_ratios": [1.15, 1, 1]})
draw_row(ax[0], by_start, "abc", f"all {len({k[0] for k in by_start})} crystals, {{n_pairs}} start cells", 1000, 5, 50)
draw_row(ax[1], layered, "def", f"{n_layered_crystals} layered crystals, {{n_pairs}} start cells", 1, 200, 5)
fig.tight_layout(w_pad=0.6, h_pad=1.2)
fig.savefig(sys.argv[2], dpi=200)
fig.savefig(sys.argv[2].replace(".png", ".pdf"))
