"""The two example tables of the PR text, from the outputs in calculations/.

(1) CELL_OPT of h-BN started from a cell compressed along c: per force evaluation the lattice constant c [A] and the
    energy relative to the final energy of the same run [meV], current CP2K master and PR.
(2) GEO_OPT of H2O started from the randomly displaced geometry, atoms listed as O H H and as H H O: force
    evaluations and final energy relative to the lowest final energy [meV], current CP2K master and PR.
Usage: python3 evidence_tables.py <calculations folder>
"""
import gzip
import os
import re
import sys

HA_MEV = 27211.386


def energies_and_c(path):
    """Energy [Ha] of every force evaluation and the lattice constant |c| [A] of the cell it was evaluated in."""
    rows, c = [], None
    for line in gzip.open(path, "rt"):
        m = re.search(r"CELL\| Vector c .*\|c\| =\s+(\S+)", line)
        if m:
            c = float(m.group(1))
        m = re.search(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*$", line)
        if m:
            rows.append((c, float(m.group(1))))
    return rows


calc = sys.argv[1]
runs = {v: energies_and_c(os.path.join(calc, "cell_opt/hBN_compressed", v, "run.out.gz")) for v in ("master", "pr")}
print("h-BN, CELL_OPT from a cell compressed along c (c in A, E - E_final in meV)")
print("| evaluation | c master | E master | c PR | E PR |")
print("|---|---|---|---|---|")
for i in range(max(len(r) for r in runs.values())):
    cells = []
    for v in ("master", "pr"):
        r = runs[v]
        cells += [f"{r[i][0]:.3f}", f"{(r[i][1] - r[-1][1]) * HA_MEV:.3f}"] if i < len(r) else ["", ""]
    print(f"| {i + 1} | " + " | ".join(cells) + " |")

print("\nH2O, GEO_OPT from randomly displaced atoms, two atom orders (E - lowest E in meV)")
res = {}
for v in ("master", "pr"):
    for order in ("fwd", "rev"):
        r = energies_and_c(os.path.join(calc, "geo_opt_molecules/H2O", f"rattled_{order}", v, "run.out.gz"))
        res[v, order] = (len(r), r[-1][1])
e_min = min(e for _, e in res.values())
print("| | O H H: evaluations | O H H: E | H H O: evaluations | H H O: E |")
print("|---|---|---|---|---|")
for v in ("master", "pr"):
    print(f"| {v} | " + " | ".join(f"{res[v, o][0]} | {(res[v, o][1] - e_min) * HA_MEV:.3f}" for o in ("fwd", "rev")) + " |")
