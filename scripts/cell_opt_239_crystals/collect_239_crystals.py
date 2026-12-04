"""collect the CELL_OPT start-Hessian benchmark on the 239 experimental crystals.

Per run (calculations/cell_opt_239_crystals/<name>/<start>/<setting>/run_filtered.out, the lines of run.out the analysis reads): force evaluations, converged, final energy, energy after the first
step and highest energy of the optimization, both relative to the start energy. Writes summary_cell_opt_239_crystals.csv and prints
totals per setting over the runs that converged with all four settings. Settings: unit (unit start Hessian, as the
current CP2K master), e1/e2/e3 (Lindh model Hessian, eigenvalues raised to at least 0.1 / 1e-2 / 1e-3 Ha/bohr^2).
"""
import csv
import glob
import os
import re

HA_MEV = 27211.386
SETTINGS = ["unit", "e1", "e2", "e3"]


def run_summary(path):
    if not os.path.exists(path):
        return None
    text = open(path, errors="replace").read()
    e = [float(x) for x in re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[hartree\]\s+(-?\d+\.\d+)", text)]
    if not e:
        return {"n": 0, "conv": False, "abort": "ABORT" in text, "finished": "PROGRAM ENDED AT" in text}
    return {"n": len(e), "conv": "OPTIMIZATION COMPLETED" in text, "abort": "ABORT" in text,
            "finished": "PROGRAM ENDED AT" in text, "E_final": e[-1],
            "dE_first": (e[1] - e[0]) * HA_MEV if len(e) > 1 else 0.0,
            "dE_max": (max(e) - e[0]) * HA_MEV, "dE_final": (e[-1] - e[0]) * HA_MEV}


rows = []
for start_dir in sorted(glob.glob("calculations/cell_opt_239_crystals/*/*")):
    name, start = start_dir.split("/")[2:4]
    runs = {s: run_summary(os.path.join(start_dir, s, "run_filtered.out")) for s in SETTINGS}
    for s, r in runs.items():
        if r is None:
            continue
        rows.append({"crystal": name, "start": start, "setting": s, **r})

with open("summary_cell_opt_239_crystals.csv", "w", newline="") as f:
    keys = ["crystal", "start", "setting", "n", "conv", "abort", "finished", "E_final", "dE_first", "dE_max", "dE_final"]
    w = csv.DictWriter(f, fieldnames=keys)
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in keys})

by_case = {}
for r in rows:
    by_case.setdefault((r["crystal"], r["start"]), {})[r["setting"]] = r
complete = {c: v for c, v in by_case.items() if all(s in v and v[s]["finished"] for s in SETTINGS)}
all_conv = {c: v for c, v in complete.items() if all(v[s]["conv"] for s in SETTINGS)}
print(f"starts with all 4 settings finished: {len(complete)}, all 4 converged: {len(all_conv)}")
for s in SETTINGS:
    nconv = sum(v[s]["conv"] for v in complete.values())
    tot = sum(v[s]["n"] for v in all_conv.values())
    fewer = sum(v[s]["n"] < v["unit"]["n"] for v in all_conv.values())
    more = sum(v[s]["n"] > v["unit"]["n"] for v in all_conv.values())
    dfin = max((abs(v[s]["E_final"] - v["unit"]["E_final"]) * HA_MEV for v in all_conv.values()), default=0)
    rise = sum(v[s]["dE_max"] > 10.0 for v in all_conv.values())
    print(f"{s:5s} converged {nconv:4d}/{len(complete)}  evaluations {tot:6d}  fewer than unit {fewer:4d}  more {more:4d}"
          f"  max |E_final - E_final(unit)| {dfin:8.3f} meV  runs rising > 10 meV above start {rise:4d}")

# starts where all four settings reach the same minimum (final energies within 1 meV), per structure type
from real_crystals import real_crystals  # noqa: E402

stype = {n: t for n, (t, _, _) in real_crystals().items()}
same = {c: v for c, v in all_conv.items()
        if (max(v[s]["E_final"] for s in SETTINGS) - min(v[s]["E_final"] for s in SETTINGS)) * HA_MEV < 1.0}
print(f"\nstarts with all 4 converged to the same minimum (within 1 meV): {len(same)}")
for s in SETTINGS:
    print(f"{s:5s} evaluations {sum(v[s]['n'] for v in same.values()):6d}")
groups = {}
for (name, start), v in same.items():
    groups.setdefault(stype[name], []).append(v)
print(f"\n{'structure type':16s} {'starts':>6s} " + " ".join(f"{s:>6s}" for s in SETTINGS))
for g, vs in sorted(groups.items(), key=lambda x: -len(x[1])):
    print(f"{g:16s} {len(vs):6d} " + " ".join(f"{sum(v[s]['n'] for v in vs):6d}" for s in SETTINGS))

# which setting ends in a higher or lower minimum than the unit start Hessian
print("\nfinal energy compared with the unit start Hessian (starts with all 4 converged)")
for s in SETTINGS[1:]:
    d = [(v[s]["E_final"] - v["unit"]["E_final"]) * HA_MEV for v in all_conv.values()]
    print(f"{s:5s} higher by > 1 meV: {sum(x > 1 for x in d):4d} (> 10 meV: {sum(x > 10 for x in d):3d})"
          f"   lower by > 1 meV: {sum(x < -1 for x in d):4d} (> 10 meV: {sum(x < -10 for x in d):3d})")
worst = sorted(((max(abs(v[s]["E_final"] - v["unit"]["E_final"]) for s in SETTINGS) * HA_MEV, c) for c, v in all_conv.items()),
               reverse=True)[:12]
for d, c in worst:
    v = all_conv[c]
    print(f"  {c[0]:12s} {c[1]:10s} " + " ".join(f"{s}:{v[s]['n']:3d}/{(v[s]['E_final'] - v['unit']['E_final']) * HA_MEV:+8.1f}"
                                            for s in SETTINGS))
not_conv = [(c, s) for c, v in complete.items() for s in SETTINGS if not v[s]["conv"]]
print("\nnot converged:", not_conv)
