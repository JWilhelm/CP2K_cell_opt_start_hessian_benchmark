"""CELL_OPT inputs for the 239 experimental crystals of real_crystals.py to compare start Hessians.

Every crystal gets two start geometries without symmetry: the experimental cell with a random symmetric strain
(diagonal mean -3 % "compressed" or +3 % "expanded", each diagonal element +-1 %, off-diagonal +-2 %) and every atom
displaced by a random vector of length 0.05 A. Each start is run with four builds/settings (folder names):
  unit  USE_MODEL_HESSIAN F (unit start Hessian, same as the current CP2K master)
  e1    USE_MODEL_HESSIAN T, start-Hessian eigenvalues raised to at least 0.1 Ha/bohr^2 (PR 6748)
  e2    same with 1e-2,  e3  same with 1e-3
PBE-D3(BJ), DZVP-MOLOPT-PBE-GTH (UZH), 800 Ry, Fermi-Dirac 1000 K (metals and insulators alike, no spin polarisation),
k mesh N_i = ceil(20 A / |a_i|). Usage: python make_crystal_cellopt_inputs.py  (writes calculations/cell_opt_239_crystals/<name>/<start>/<variant>/run.inp)
"""
import math
import os

import numpy as np

from real_crystals import real_crystals

VARIANTS = {"unit": "F", "e1": "T", "e2": "T", "e3": "T"}
STARTS = {"compressed": -0.03, "expanded": 0.03}
# GTH valence: the largest q with a DZVP-MOLOPT-PBE-GTH basis in BASIS_MOLOPT_UZH, except Au and Sn (smaller q)
VALENCE = {"H": 1, "He": 2, "Li": 3, "Be": 4, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "Ne": 8, "Na": 9, "Mg": 10, "Al": 3,
           "Si": 4, "P": 5, "S": 6, "Cl": 7, "Ar": 8, "K": 9, "Ca": 10, "Sc": 11, "Ti": 12, "V": 13, "Cr": 14, "Mn": 15,
           "Fe": 16, "Co": 17, "Ni": 18, "Cu": 11, "Zn": 12, "Ga": 13, "Ge": 4, "As": 5, "Se": 6, "Br": 7, "Kr": 8,
           "Rb": 9, "Sr": 10, "Y": 11, "Zr": 12, "Nb": 13, "Mo": 14, "Tc": 15, "Ru": 16, "Rh": 17, "Pd": 18, "Ag": 11,
           "Cd": 12, "In": 13, "Sn": 4, "Sb": 5, "Te": 6, "I": 7, "Xe": 8, "Cs": 9, "Ba": 10, "Hf": 12, "Ta": 13,
           "W": 14, "Re": 15, "Os": 16, "Ir": 17, "Pt": 18, "Au": 11, "Hg": 12, "Tl": 13, "Pb": 4, "Bi": 5, "Po": 6}

TEMPLATE = """&GLOBAL
  PROJECT run
  PRINT_LEVEL MEDIUM
  RUN_TYPE CELL_OPT
&END GLOBAL
&MOTION
  &CELL_OPT
    MAX_ITER 200
    MAX_FORCE 1.0E-4
    RMS_FORCE 5.0E-5
    PRESSURE_TOLERANCE 10.0
    EXTERNAL_PRESSURE 0.0
    &BFGS
      USE_MODEL_HESSIAN {model}
    &END BFGS
  &END CELL_OPT
&END MOTION
&FORCE_EVAL
  STRESS_TENSOR ANALYTICAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT_UZH
    POTENTIAL_FILE_NAME POTENTIAL_UZH
    &KPOINTS
      SCHEME MONKHORST-PACK {kmesh}
      PARALLEL_GROUP_SIZE -1
    &END KPOINTS
    &MGRID
      CUTOFF 800
      REL_CUTOFF 60
    &END MGRID
    &QS
      METHOD GPW
      EPS_DEFAULT 1.0E-12
    &END QS
    &SCF
      EPS_SCF 1.0E-07
      MAX_SCF 300
      ADDED_MOS {added_mos}
      &SMEAR ON
        METHOD FERMI_DIRAC
        ELECTRONIC_TEMPERATURE [K] 1000
      &END SMEAR
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
        NBUFFER 8
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
      &VDW_POTENTIAL
        DISPERSION_FUNCTIONAL PAIR_POTENTIAL
        &PAIR_POTENTIAL
          TYPE DFTD3(BJ)
          REFERENCE_FUNCTIONAL PBE
          PARAMETER_FILE_NAME dftd3.dat
        &END PAIR_POTENTIAL
      &END VDW_POTENTIAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
{cell}
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}
  &END SUBSYS
&END FORCE_EVAL
"""


def start_geometry(h, atoms, mean_strain, seed):
    """Strained cell (rows = lattice vectors, A) and displaced Cartesian positions of one start."""
    rng = np.random.default_rng(seed)
    eps = np.diag(mean_strain + rng.uniform(-0.01, 0.01, 3))
    off = rng.uniform(-0.02, 0.02, 3)
    eps[0, 1] = eps[1, 0] = off[0]
    eps[0, 2] = eps[2, 0] = off[1]
    eps[1, 2] = eps[2, 1] = off[2]
    deform = np.eye(3) + eps
    h_new = h @ deform.T
    positions = []
    for _, r in atoms:
        d = rng.normal(size=3)
        positions.append(deform @ np.asarray(r, float) + 0.05 * d / np.linalg.norm(d))
    return h_new, positions


def main():
    crystals = real_crystals()
    for icrys, (name, (_, h, atoms)) in enumerate(sorted(crystals.items())):
        h = np.asarray(h, float)
        elements = sorted({e for e, _ in atoms})
        kmesh = " ".join(str(max(1, math.ceil(20.0 / np.linalg.norm(a)))) for a in h)
        nval = sum(VALENCE[e] for e, _ in atoms)
        for istart, (start, strain) in enumerate(STARTS.items()):
            h_new, positions = start_geometry(h, atoms, strain, seed=1000 * icrys + istart)
            cell = "\n".join(f"      {v}  " + "  ".join(f"{x:14.8f}" for x in a) for v, a in zip("ABC", h_new))
            coord = "\n".join(f"      {e:2s}  " + "  ".join(f"{x:14.8f}" for x in r)
                              for (e, _), r in zip(atoms, positions))
            kinds = "\n".join(f"    &KIND {e}\n      BASIS_SET DZVP-MOLOPT-PBE-GTH-q{VALENCE[e]}\n"
                              f"      POTENTIAL GTH-PBE-q{VALENCE[e]}\n    &END KIND" for e in elements)
            for variant, model in VARIANTS.items():
                folder = os.path.join("calculations", "cell_opt_239_crystals", name, start, variant)
                os.makedirs(folder, exist_ok=True)
                with open(os.path.join(folder, "run.inp"), "w") as f:
                    f.write(TEMPLATE.format(model=model, kmesh=kmesh, added_mos=max(8, nval // 2), cell=cell,
                                            coord=coord, kinds=kinds))
    print(len(crystals), "crystals,", len(crystals) * len(STARTS) * len(VARIANTS), "inputs")


main()
