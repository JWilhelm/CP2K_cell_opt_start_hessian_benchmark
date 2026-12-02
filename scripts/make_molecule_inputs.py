"""GEO_OPT molecule benchmark of the Lindh model Hessian table (CP2K table vs Lindh 1995 Table 1).

Closed-shell G2 molecules (ASE collection, MP2 geometries) with H, B-F and Al-Cl, plus HSSH, PCl3, SiH3Cl and P4
built here. Per molecule two starts (G2 geometry; G2 geometry with every atom displaced randomly, sigma 0.1 A, seed
fixed) and two atom orders (as listed; reversed). The CP2K table depends on the atom order for pairs of different
periods because alpha is not symmetric; the published table is symmetric.
Writes <molecule>/<start>_<order>/run.inp and list_<table> for farm_env4.sbatch.
Usage: python3 make_molecule_inputs.py   (in the folder that is to hold the inputs)
"""
import os

import numpy as np
from ase import Atoms
from ase.collections import g2

G2 = ["H2O", "NH3", "CH4", "C2H4", "HCN", "H2CO", "CH3OH", "N2H4", "H2O2", "HCOOH", "CH3CHO", "CH3CONH2",
      "BF3", "COF2", "C6H6",
      "PH3", "SH2", "HCl", "SiH4", "CH3SH", "CH3Cl", "CH3SiH3", "CH3SCH3", "CH3CH2SH", "H2CCl2", "HCCl3",
      "C4H4S", "CH2SCH2", "C2H6SO", "CH3COCl", "HOCl", "OCS", "CS2", "SO2", "ClNO",
      "Si2H6", "P2", "Cl2", "SiCl4", "AlCl3", "BCl3", "CCl4", "C2Cl4", "SiF4", "PF3", "AlF3", "ClF3"]


def hssh():
    d_ss, d_sh, ang, dih = 2.06, 1.34, np.radians(98.0), np.radians(90.0)
    s1, s2 = np.array([0, 0, 0.0]), np.array([d_ss, 0, 0.0])
    h1 = s1 + d_sh * np.array([np.cos(np.pi - ang), np.sin(np.pi - ang), 0])
    h2 = s2 + d_sh * np.array([-np.cos(np.pi - ang), np.sin(np.pi - ang) * np.cos(dih), np.sin(np.pi - ang) * np.sin(dih)])
    return Atoms("HSSH", positions=[h1, s1, s2, h2])


def pyramid(center, ligand, d, ang_deg):
    """XY3 pyramid with bond length d and Y-X-Y angle ang_deg (PCl3)."""
    ang = np.radians(ang_deg)
    # angle theta between bond and the C3 axis: cos(ang) = 1 - 1.5 sin^2(theta)
    theta = np.arcsin(np.sqrt((1 - np.cos(ang)) / 1.5))
    pos = [[0, 0, 0]] + [[d * np.sin(theta) * np.cos(phi), d * np.sin(theta) * np.sin(phi), -d * np.cos(theta)]
                         for phi in (0, 2 * np.pi / 3, 4 * np.pi / 3)]
    return Atoms(center + ligand * 3, positions=pos)


def sih3cl():
    m = pyramid("Si", "H", 1.48, 110.6)
    m += Atoms("Cl", positions=[[0, 0, 2.05]])
    return m


def p4():
    a = 2.21 / np.sqrt(2)
    return Atoms("P4", positions=[[a / 2, a / 2, a / 2], [-a / 2, -a / 2, a / 2], [-a / 2, a / 2, -a / 2],
                                   [a / 2, -a / 2, -a / 2]])


MOLECULES = {name: g2[name] for name in G2}
MOLECULES.update({"HSSH": hssh(), "PCl3": pyramid("P", "Cl", 2.04, 100.3), "SiH3Cl": sih3cl(), "P4": p4()})

TEMPLATE = """&GLOBAL
  PROJECT run
  RUN_TYPE GEO_OPT
  PRINT_LEVEL LOW
&END GLOBAL
&MOTION
  &GEO_OPT
    OPTIMIZER BFGS
    MAX_ITER 300
  &END GEO_OPT
&END MOTION
&FORCE_EVAL
  METHOD QS
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &MGRID
      CUTOFF 500
      REL_CUTOFF 60
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-12
    &END QS
    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1.0E-7
      MAX_SCF 40
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_SINGLE_INVERSE
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-7
        MAX_SCF 20
      &END OUTER_SCF
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC {box:.3f} {box:.3f} {box:.3f}
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}
  &END SUBSYS
&END FORCE_EVAL
"""
Q = {"H": 1, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "Al": 3, "Si": 4, "P": 5, "S": 6, "Cl": 7}

lists = {"master2bb": [], "lindhpub": []}
for name, mol in MOLECULES.items():
    rng = np.random.default_rng(1995)
    rattled = mol.positions + rng.normal(0.0, 0.1, mol.positions.shape)
    for start, pos in (("g2", mol.positions), ("rattled", rattled)):
        for order in ("fwd", "rev"):
            idx = list(range(len(mol))) if order == "fwd" else list(range(len(mol)))[::-1]
            sym = [mol.get_chemical_symbols()[i] for i in idx]
            p = pos[idx] - pos.mean(axis=0)
            box = max(14.0, np.ptp(p, axis=0).max() + 10.0)
            p = p + box / 2
            coord = "\n".join(f"      {s:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, p))
            kinds = "\n".join(f"    &KIND {s}\n      BASIS_SET DZVP-MOLOPT-SR-GTH-q{Q[s]}\n      POTENTIAL GTH-PBE-q{Q[s]}\n"
                              f"    &END KIND" for s in sorted(set(sym)))
            d = f"{name}/{start}_{order}"
            for table in lists:
                os.makedirs(f"{table}/{d}", exist_ok=True)
                with open(f"{table}/{d}/run.inp", "w") as f:
                    f.write(TEMPLATE.format(box=box, coord=coord, kinds=kinds))
                lists[table].append(f"{table}/{d} {table} 0")
for table, lines in lists.items():
    with open(f"list_{table}", "w") as f:
        f.write("\n".join(lines) + "\n")
print(len(MOLECULES), "molecules,", sum(len(v) for v in lists.values()), "runs")
