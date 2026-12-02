"""Figure of the benchmark (summary_*.csv from collect_benchmark.py).

(a) CELL_OPT of 31 start cells of 16 crystals (compressed and expanded): force evaluations per run.
(b) CELL_OPT of 12 sheared start cells of 6 crystals and of 5 start cells from RPA cell optimisations: the same.
(c) GEO_OPT of 51 molecules, two starts each: force evaluations with the atoms listed in the reverse order against
    the listed order; points off the diagonal are runs whose result depends on the atom order.
Usage: python3 plot_benchmark.py <folder with summary_*.csv> <figure.pdf>
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FixedFormatter, FixedLocator, MultipleLocator, NullLocator  # noqa: E402

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
GREY, BLUE = "#999999", "#1f4e9c"
LABELS = {"hBN": "h-BN", "GaSe": "GaSe", "MoS2": r"MoS$_2$", "WSe2": r"WSe$_2$", "Bi2Se3": r"Bi$_2$Se$_3$",
          "Bi2Te3": r"Bi$_2$Te$_3$", "PbO": "PbO", "brucite": r"Mg(OH)$_2$", "blackP": "black P",
          "MoO3": r"MoO$_3$", "MoO3exp": r"MoO$_3$ exp.", "Si": "Si", "diamond": "C", "NaCl": "NaCl",
          "KTaO3": r"KTaO$_3$", "Ne": "Ne", "quartz": r"SiO$_2$", "rutile": r"TiO$_2$", "ZnO": "ZnO",
          "urea": "urea", "SnSe2": r"SnSe$_2$", "SnS2": r"SnS$_2$", "PtS2": r"PtS$_2$", "ZrSe2": r"ZrSe$_2$",
          "PbO_litharge": "PbO"}
SIGN = {"compressed": r" $-$", "expanded": " +", "minus": r" $-$", "plus": " +"}


def read(folder, name):
    path = os.path.join(folder, f"summary_{name}.csv")
    return list(csv.DictReader(open(path))) if os.path.exists(path) else []


def label(case):
    if case in LABELS:
        return LABELS[case]
    crystal, start = case.rsplit("_", 1)
    crystal = crystal.replace("_sheared", "")
    return LABELS[crystal] + ("" if crystal == "MoO3exp" else SIGN[start])


def bars(ax, rows, tag):
    x = np.arange(len(rows))
    n_m = [int(r["evaluations_master"]) for r in rows]
    n_p = [int(r["evaluations_pr"]) for r in rows]
    ax.bar(x - 0.2, n_m, 0.4, color=GREY, label=f"current CP2K master ({sum(n_m)} in total)")
    ax.bar(x + 0.2, n_p, 0.4, color=BLUE, label=f"with the PR ({sum(n_p)} in total)")
    ax.set_ylabel("force evaluations")
    ax.yaxis.set_major_locator(MultipleLocator(20))
    ax.yaxis.set_minor_locator(MultipleLocator(5))
    ax.grid(axis="y", lw=0.3, alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels([label(r["case"]) for r in rows], rotation=60, ha="right")
    ax.set_xlim(-0.7, len(rows) - 0.3)
    ax.legend(loc="upper right", fontsize=8, frameon=True, fancybox=False, edgecolor="black", facecolor="white",
              framealpha=1)
    ax.text(0.01, 0.97, tag, transform=ax.transAxes, va="top", fontweight="bold")


folder = sys.argv[1]
cell = read(folder, "cell_opt")
sheared = read(folder, "cell_opt_sheared") + read(folder, "skala_start_cells")
mol = {r["case"]: r for r in read(folder, "geo_opt_molecules")}

fig = plt.figure(figsize=(6.7, 9.6))
ax_a = fig.add_axes([0.09, 0.74, 0.89, 0.25])
ax_b = fig.add_axes([0.09, 0.45, 0.89, 0.2])
ax_c = fig.add_axes([0.09, 0.04, 0.4, 0.4 * 6.7 / 9.6])
bars(ax_a, cell, "(a)")
bars(ax_b, sheared, "(b)")
ax_b.legend_.remove()
n_sheared = len(read(folder, "cell_opt_sheared"))
ax_b.set_ylim(0, 110)
ax_b.axvline(n_sheared - 0.5, color="black", lw=0.6, ls="--")
ax_b.text(n_sheared / 2 - 0.5, 0.97, "sheared start cells", transform=ax_b.get_xaxis_transform(), ha="center", va="top")
ax_b.text(n_sheared + 2, 0.97, "start cells of\nRPA cell optimizations", transform=ax_b.get_xaxis_transform(),
          ha="center", va="top")
pairs = sorted({c.rsplit("_", 1)[0] for c in mol})
for v, color, marker, name in (("master", GREY, "o", "current CP2K master"), ("pr", BLUE, "x", "with the PR")):
    fwd = np.array([int(mol[p + "_fwd"][f"evaluations_{v}"]) for p in pairs])
    rev = np.array([int(mol[p + "_rev"][f"evaluations_{v}"]) for p in pairs])
    ax_c.scatter(fwd, rev, s=14, color=color, marker=marker, lw=1,
                 label=f"{name}: {int(np.sum(fwd != rev))} of {len(pairs)} off the diagonal")
ax_c.plot([2, 200], [2, 200], color="black", lw=0.5)
ax_c.set_xscale("log")
ax_c.set_yscale("log")
for axis in (ax_c.xaxis, ax_c.yaxis):
    axis.set_major_locator(FixedLocator([2, 5, 10, 20, 50, 100, 200]))
    axis.set_major_formatter(FixedFormatter(["2", "5", "10", "20", "50", "100", "200"]))
    axis.set_minor_locator(NullLocator())
ax_c.set_xlim(3, 200)
ax_c.set_ylim(3, 200)
ax_c.set_aspect("equal")
ax_c.grid(lw=0.3, alpha=0.5)
ax_c.set_xlabel("force evaluations, atoms as listed")
ax_c.set_ylabel("force evaluations, atoms reversed")
ax_c.legend(loc="upper left", bbox_to_anchor=(1.08, 1.0), fontsize=8, frameon=True, fancybox=False, edgecolor="black", facecolor="white",
            framealpha=1)
ax_c.text(0.03, 0.97, "(c)", transform=ax_c.transAxes, va="top", fontweight="bold")
fig.savefig(sys.argv[2], bbox_inches="tight")
