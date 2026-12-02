"""PBE-D3 CELL_OPT test bed for layered crystals.

For every crystal two start cells (stacking axis compressed / expanded by STRAIN, cubic
controls scaled isotropically) and every optimiser setting one input in
testbed/<setting>/<crystal>_<start>/run.inp.  Usage: python make_testbed.py <outdir> <setting>...
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STRAIN = 0.04  # stacking axis of layered crystals
STRAIN_CUBIC = 0.02  # lattice constant of the non-layered controls

# crystal: (template input, stacking direction or None for isotropic, k mesh or None = keep)
CRYSTALS = {
    "MoS2": ("dft/pbed3_MoS2.inp", (0, 0, 1)),
    "WSe2": ("dft/pbed3_WSe2.inp", (0, 0, 1)),
    "Bi2Se3": ("dft/pbed3_Bi2Se3.inp", (0, 0, 1)),
    "Bi2Te3": ("dft/pbed3_Bi2Te3.inp", (0, 0, 1)),
    "GaSe": ("dft/pbed3_GaSe.inp", (0, 0, 1)),
    "brucite": ("dft/pbed3_MgOH2_brucite.inp", (0, 0, 1)),
    "blackP": ("rpa/co_pbed3_black_p.inp", (0, 1, 0)),
    "hBN": ("rpa/co_pbed3_h_bn.inp", (0, 0, 1)),
    "NaCl": ("dft/pbed3_NaCl.inp", None),
    "Si": (None, None),
    "Ne": ("dft/pbed3_Ne.inp", None),
    "diamond": ("diamond", None),
    "PbO": ("dft/pbed3_PbO_litharge.inp", (0, 0, 1)),
    "KTaO3": ("dft/pbed3_KTaO3.inp", None),
    "MoO3": ("dft/pbed3_MoO3_pbed3min.inp", (0, 1, 0)),
    # experimental cell, started as it is
    "MoO3exp": ("dft/pbed3_MoO3.inp", "as_is"),
}
KPOINTS = {"blackP": "6 6 8", "hBN": "12 12 4", "Si": "8 8 8", "diamond": "10 10 10"}
KINDS = {
    "P": ("TZV2P-MOLOPT-PBE-GTH-q5", "GTH-PBE-q5"),
    "B": ("TZV2P-MOLOPT-PBE-GTH-q3", "GTH-PBE-q3"),
    "N": ("TZV2P-MOLOPT-PBE-GTH-q5", "GTH-PBE-q5"),
    "Si": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"),
    "C": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"),
}
SI_SUBSYS = """    &CELL
      A     0.00000000     2.71550000     2.71550000
      B     2.71550000     0.00000000     2.71550000
      C     2.71550000     2.71550000     0.00000000
    &END CELL
    &COORD
      Si      0.00000000     0.00000000     0.00000000
      Si      1.35775000     1.35775000     1.35775000
    &END COORD
"""

DIAMOND_SUBSYS = SI_SUBSYS.replace("2.71550000", "1.78350000").replace("1.35775000", "0.89175000").replace("Si  ", "C   ")

# optimiser settings with existing keywords; every one with the benchmark criteria
CRITERIA = """    MAX_ITER 100
    EXTERNAL_PRESSURE 0.0
    PRESSURE_TOLERANCE 10.0
    MAX_FORCE 1.0E-4
    RMS_FORCE 5.0E-5
"""
SETTINGS = {
    "bfgs": "",
    "bfgs_direct": "    &BFGS\n      METHOD DIRECT\n    &END BFGS\n",
    "bfgs_rfo": "    &BFGS\n      USE_RAT_FUN_OPT T\n    &END BFGS\n",
    "lbfgs": "    OPTIMIZER LBFGS\n",
    "cg": "    OPTIMIZER CG\n",
    "geo_opt": "    TYPE GEO_OPT\n",
}


def read_cell_coord(text):
    cell = []
    for lab in ("A", "B", "C"):
        m = re.search(r"^\s*%s\s+(\S+)\s+(\S+)\s+(\S+)\s*$" % lab, text, re.M)
        cell.append([float(x) for x in m.groups()])
    block = re.search(r"&COORD\n(.*?)\s*&END COORD", text, re.S).group(1)
    atoms = []
    for line in block.splitlines():
        el, x, y, z = line.split()[:4]
        atoms.append((el, np.array([float(x), float(y), float(z)])))
    return np.array(cell), atoms


def strained_subsys(cell, atoms, deform):
    """Apply x -> deform x to cell vectors and Cartesian positions (fractional coordinates fixed)."""
    out = "    &CELL\n"
    for lab, v in zip(("A", "B", "C"), cell @ deform.T):
        out += "      %s  %14.8f %14.8f %14.8f\n" % (lab, *v)
    out += "    &END CELL\n    &COORD\n"
    for el, r in atoms:
        out += "      %-3s %14.8f %14.8f %14.8f\n" % (el, *(deform @ r))
    return out + "    &END COORD\n"


def dft_input(name, project, subsys, kinds, kmesh, setting, template):
    text = template
    text = re.sub(r"PROJECT \S+", "PROJECT " + project, text)
    text = re.sub(r"&CELL_OPT.*?&END CELL_OPT",
                  "&CELL_OPT\n    KEEP_SPACE_GROUP T\n" + CRITERIA + SETTINGS[setting] + "  &END CELL_OPT",
                  text, flags=re.S)
    if kmesh:
        text = re.sub(r"SCHEME MONKHORST-PACK .*", "SCHEME MONKHORST-PACK " + kmesh, text)
    kind_text = ""
    for el in kinds:
        if el in KINDS:
            kind_text += "    &KIND %s\n      BASIS_SET %s\n      POTENTIAL %s\n    &END KIND\n" % (el, *KINDS[el])
    if kind_text:
        text = re.sub(r"    &KIND.*&END KIND\n", kind_text, text, flags=re.S)
    text = re.sub(r"    &CELL\n.*?&END COORD\n", subsys, text, flags=re.S)
    return text


def main():
    outdir = sys.argv[1]
    mos2 = open(os.path.join(HERE, "input_templates/dft/pbed3_MoS2.inp")).read()
    only = os.environ.get("CRYSTALS")
    for name, (src, axis) in CRYSTALS.items():
        if only and name not in only.split(","):
            continue
        if src in (None, "diamond"):
            subsys0 = SI_SUBSYS if src is None else DIAMOND_SUBSYS
            ref_text = mos2.replace(re.search(r"    &CELL\n.*?&END COORD\n", mos2, re.S).group(0), subsys0)
        else:
            ref_text = open(os.path.join(HERE, "input_templates", src)).read()
        template = mos2 if src in (None, "diamond") or src.startswith("rpa/") else ref_text
        cell, atoms = read_cell_coord(ref_text)
        kinds = sorted({el for el, _ in atoms})
        starts = (("start", 0),) if axis == "as_is" else (("compressed", -1), ("expanded", +1))
        for start, sign in starts:
            if axis == "as_is":
                deform = np.eye(3)
            elif axis is None:
                deform = (1 + sign * STRAIN_CUBIC) * np.eye(3)
            else:
                n = np.array(axis, float)
                deform = np.eye(3) + sign * STRAIN * np.outer(n, n)
            subsys = strained_subsys(cell, atoms, deform)
            for setting in sys.argv[2:]:
                d = os.path.join(outdir, setting, "%s_%s" % (name, start))
                os.makedirs(d, exist_ok=True)
                with open(os.path.join(d, "run.inp"), "w") as f:
                    f.write(dft_input(name, "run", subsys, kinds, KPOINTS.get(name), setting, template))


if __name__ == "__main__":
    main()
