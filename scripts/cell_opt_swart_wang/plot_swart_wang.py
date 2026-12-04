"""CELL_OPT start Hessian on 239 crystals x 2 start cells (cp2k/cp2k#6748), panels (a)-(c) of the 0087 figure
with the model Hessians of Swart & Bickelhaupt (S) and Wang et al. (W) instead of the bounds 1e-3 and 1e-2.
All model Hessians with lowest eigenvalue 0.1 Ha/bohr^2. unit and e1 (Lindh, PR) from summary_cell_opt_239_crystals.csv.
(a) force evaluations with the Swart-Bickelhaupt and the Wang et al. model Hessian against the unit start Hessian of
    the current CP2K master, one point per start cell where both converge; (b) total force evaluations and (c) runs whose energy rises more than 10 meV above the start
    energy, over the start cells where all four settings converge.
Usage (top folder of the repository): python3 scripts/cell_opt_swart_wang/plot_swart_wang.py
"""
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter, MultipleLocator, NullFormatter

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 10, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
SETTINGS = ["unit", "swart", "wang", "e1"]
LABELS = ["unit\n(current\nmaster)", "Swart,\nBickel-\nhaupt", "Wang\net al.", "Lindh\n(PR)"]
COLORS = ["#7f7f7f", "#2a9d5c", "#c8781e", "#1f5fa8"]
HA_MEV = 27211.386

by_start = {}
for path in ("summary_cell_opt_239_crystals.csv", "summary_cell_opt_swart_wang.csv"):
    for row in csv.DictReader(open(path)):
        if row["setting"] in SETTINGS:
            by_start.setdefault((row["crystal"], row["start"]), {})[row["setting"]] = row


def conv(v, settings):
    return all(s in v and v[s]["conv"] == "True" for s in settings)


print(f"start cells in the set: {len(by_start)}")
for s in SETTINGS:
    bad = sorted(f"{c} {st}" for (c, st), v in by_start.items() if not conv(v, [s]))
    print(f"{s:4s} converged {len(by_start) - len(bad)} of {len(by_start)}; not converged: {', '.join(bad)}")

all_four = [v for v in by_start.values() if conv(v, SETTINGS)]
total = [sum(int(v[s]["n"]) for v in all_four) for s in SETTINGS]
rising = [sum(float(v[s]["dE_max"]) > 10.0 for v in all_four) for s in SETTINGS]
print(f"all four converged: {len(all_four)}")
for i, s in enumerate(SETTINGS):
    fewer = sum(int(v[s]["n"]) < int(v["unit"]["n"]) for v in all_four)
    more = sum(int(v[s]["n"]) > int(v["unit"]["n"]) for v in all_four)
    same_min = sum(abs(float(v[s]["E_final"]) - float(v["unit"]["E_final"])) * HA_MEV < 1.0 for v in all_four)
    print(f"{s:4s} evaluations {total[i]:6d}  fewer than unit {fewer:4d}  more {more:4d}  rising>10meV {rising[i]:4d}"
          f"  same minimum as unit (1 meV) {same_min:4d}")

fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.9), gridspec_kw={"width_ratios": [1.15, 1, 1]})
ax[0].plot([5, 300], [5, 300], color="black", lw=0.8, ls="--")
for s, label, color in (("swart", "Swart", COLORS[1]), ("wang", "Wang", COLORS[2])):
    pairs = [v for v in by_start.values() if conv(v, ["unit", s])]
    ax[0].scatter([int(v["unit"]["n"]) for v in pairs], [int(v[s]["n"]) for v in pairs], s=9, color=color,
                  alpha=0.6, lw=0, label=label)
ax[0].legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8, frameon=True, fancybox=False, edgecolor="black", facecolor="white",
             framealpha=1, handletextpad=0.2, borderpad=0.4, markerscale=1.8)
ax[0].set_xscale("log")
ax[0].set_yscale("log")
for axis in (ax[0].xaxis, ax[0].yaxis):
    axis.set_major_locator(FixedLocator([10, 20, 50, 100, 200]))
    axis.set_minor_locator(FixedLocator([30, 40, 60, 70, 80, 90, 300]))
    axis.set_minor_formatter(NullFormatter())
    axis.set_major_formatter(FormatStrFormatter("%d"))
ax[0].set_xlim(8, 250)
ax[0].set_ylim(8, 250)
ax[0].set_xlabel("force evaluations, current master")
ax[0].set_ylabel("force evaluations, model Hessian")
for i in range(4):
    ax[1].bar(i, total[i] / 1000, color=COLORS[i])
    ax[2].bar(i, rising[i], color=COLORS[i])
ax[1].set_ylabel("force evaluations (thousands)")
ax[1].yaxis.set_major_locator(MultipleLocator(5))
ax[1].yaxis.set_minor_locator(MultipleLocator(1))
ax[2].set_ylabel("runs rising > 10 meV")
step = 10 if max(rising) <= 60 else 20 if max(rising) <= 120 else 50
ax[2].yaxis.set_major_locator(MultipleLocator(step))
ax[2].yaxis.set_minor_locator(MultipleLocator(step / 5))
for a in ax[1:]:
    a.set_xlabel("start Hessian", fontsize=8)
    a.set_xticks(range(4))
    a.set_xticklabels(LABELS, fontsize=7.5)
ax[1].set_ylim(0, 1.15 * max(total) / 1000)
ax[2].set_ylim(0, 1.15 * max(rising))
for a, label in zip(ax, "abc"):
    a.text(0.03, 0.97, f"({label})", transform=a.transAxes, ha="left", va="top", fontweight="bold")
fig.tight_layout(w_pad=0.6)
fig.savefig("figures/fig_swart_wang.png", dpi=200)
fig.savefig("figures/fig_swart_wang.pdf")
