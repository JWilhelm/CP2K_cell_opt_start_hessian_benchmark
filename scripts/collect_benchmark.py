"""Collect the benchmark of the PR: force evaluations of the current CP2K master and of the PR for every run.

Reads calculations/<set>/<case>/{master,pr}/run.out.gz for the sets cell_opt, cell_opt_sheared, skala_start_cells,
cell_opt_pbe_without_d3 (CELL_OPT) and geo_opt_molecules (GEO_OPT, case = <molecule>/<start>_<order>) and writes summary_<set>.csv with one
row per case: force evaluations, converged flag, final energy [Ha], final energy PR - master [meV] and the longest
run of optimisation steps without a new lowest energy ("Decrease in energy NO" in the output); for
cell_opt_pbe_without_d3 also the largest rise of the energy in one step above the lowest energy reached before
[meV per formula unit].
Prints the totals per set and, for the molecules, the number of molecule/start pairs whose number of force
evaluations differs between the two atom orders.
Usage: python3 collect_benchmark.py <calculations folder> <output folder>
"""
import csv
import gzip
import os
import re
import sys

HA_MEV = 27211.386
SETS = ["cell_opt", "cell_opt_sheared", "skala_start_cells", "cell_opt_pbe_without_d3", "geo_opt_molecules"]
# atoms per formula unit of the crystals of cell_opt_pbe_without_d3
ATOMS_PER_FORMULA_UNIT = {"SnSe2": 3, "SnS2": 3, "PtS2": 3, "ZrSe2": 3, "PbO_litharge": 2, "GaSe": 2, "WS2": 3}


def run_summary(path):
    """Force evaluations, converged flag, last energy [Ha], longest run of steps without a new lowest energy,
    number of atoms and largest rise of the energy above the lowest energy reached before [Ha]."""
    text = gzip.open(path, "rt").read()
    energies = [float(x) for x in re.findall(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*\n", text)]
    longest = current = 0
    for flag in re.findall(r"OPT\| Decrease in energy\s+(\S+)", text):
        current = current + 1 if flag == "NO" else 0
        longest = max(longest, current)
    rise = max([energies[i] - min(energies[:i]) for i in range(1, len(energies))] + [0.0])
    return {"n": len(energies), "conv": "GEOMETRY OPTIMIZATION COMPLETED" in text, "E": energies[-1],
            "no_decrease": longest, "natoms": int(re.search(r"- Atoms:\s+(\d+)", text).group(1)), "rise": rise}


def cases_of(folder):
    """Case folders (relative paths) that contain a master/ and a pr/ subfolder."""
    out = []
    for root, dirs, _ in os.walk(folder):
        if "master" in dirs and "pr" in dirs:
            out.append(os.path.relpath(root, folder))
            dirs.clear()
    return sorted(out)


calc, outdir = sys.argv[1], sys.argv[2]
for s in SETS:
    folder = os.path.join(calc, s)
    if not os.path.isdir(folder):
        continue
    rows = []
    for case in cases_of(folder):
        m, p = (run_summary(os.path.join(folder, case, v, "run.out.gz")) for v in ("master", "pr"))
        rows.append({"case": case, "evaluations_master": m["n"], "evaluations_pr": p["n"],
                     "converged_master": int(m["conv"]), "converged_pr": int(p["conv"]),
                     "E_master_Ha": f"{m['E']:.10f}", "E_pr_Ha": f"{p['E']:.10f}",
                     "E_pr_minus_master_meV": f"{(p['E'] - m['E']) * HA_MEV:.4f}",
                     "max_steps_without_new_lowest_E_master": m["no_decrease"],
                     "max_steps_without_new_lowest_E_pr": p["no_decrease"]})
        if s == "cell_opt_pbe_without_d3":
            nfu = m["natoms"] / ATOMS_PER_FORMULA_UNIT[case]
            for v, r in (("master", m), ("pr", p)):
                rows[-1][f"largest_rise_meV_per_formula_unit_{v}"] = f"{r['rise'] * HA_MEV / nfu:.1f}"
    with open(os.path.join(outdir, f"summary_{s}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    nm, npr = (sum(r[f"evaluations_{v}"] for r in rows) for v in ("master", "pr"))
    walks = [sum(r[f"max_steps_without_new_lowest_E_{v}"] > 2 for r in rows) for v in ("master", "pr")]
    print(f"{s}: {len(rows)} runs, force evaluations master {nm}, PR {npr}; converged master "
          f"{sum(r['converged_master'] for r in rows)}, PR {sum(r['converged_pr'] for r in rows)}; runs with more than "
          f"2 steps in a row without a new lowest energy: master {walks[0]}, PR {walks[1]}; largest |E_PR - E_master| "
          f"{max(abs(float(r['E_pr_minus_master_meV'])) for r in rows):.3f} meV")
    if s == "geo_opt_molecules":
        by_case = {r["case"]: r for r in rows}
        pairs = sorted({c.rsplit("_", 1)[0] for c in by_case})
        for v in ("master", "pr"):
            dep = [p for p in pairs if by_case[p + "_fwd"][f"evaluations_{v}"] != by_case[p + "_rev"][f"evaluations_{v}"]]
            print(f"  {v}: force evaluations depend on the atom order in {len(dep)} of {len(pairs)} molecule/start "
                  f"pairs: {' '.join(dep)}")
