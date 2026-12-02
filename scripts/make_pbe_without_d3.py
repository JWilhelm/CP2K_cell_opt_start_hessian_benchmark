"""Inputs of the set cell_opt_pbe_without_d3: PBE CELL_OPT without dispersion correction from the experimental cells
of SnSe2, SnS2, PtS2, ZrSe2, PbO (litharge), GaSe and WS2, where the layers start far too close for PBE.
Same template as make_testbed.py with VDW_POTENTIAL removed. Usage: python make_pbe_without_d3.py <outdir> <variant>..."""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
TEMPLATE = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "template.inp")).read()
TEMPLATE = re.sub(r"\n *&VDW_POTENTIAL.*?&END VDW_POTENTIAL", "", TEMPLATE, flags=re.S)
assert "VDW" not in TEMPLATE and "D3" not in TEMPLATE
KINDS = {"Sn": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"), "Se": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6"),
         "S": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6"), "Pt": ("TZV2P-MOLOPT-PBE-GTH-q18", "GTH-PBE-q18"),
         "Zr": ("TZV2P-MOLOPT-PBE-GTH-q12", "GTH-PBE-q12"), "Pb": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"),
         "O": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6"), "Ga": ("TZV2P-MOLOPT-PBE-GTH-q13", "GTH-PBE-q13"),
         "W": ("TZV2P-MOLOPT-PBE-GTH-q14", "GTH-PBE-q14")}
# name: (cell rows [A], atoms (element, Cartesian [A]), k mesh), experimental cells
CRYSTALS = {
    "SnSe2": ([(3.8108, 0, 0), (-1.9054, 3.30024961, 0), (0, 0, 6.141)],
              [("Sn", (0, 0, 0)), ("Se", (0, 2.20016641, 1.5303372)), ("Se", (1.9054, 1.1000832, -1.5303372))], "9 9 5"),
    "SnS2": ([(3.638, 0, 0), (-1.819, 3.15060042, 0), (0, 0, 5.88)],
             [("Sn", (0, 0, 0)), ("S", (0, 2.10040028, 1.47)), ("S", (1.819, 1.05020014, -1.47))], "9 9 7"),
    "PtS2": ([(3.5432, 0, 0), (-1.7716, 3.06850121, 0), (0, 0, 5.0388)],
             [("Pt", (0, 0, 0)), ("S", (0, 2.04566747, 1.1438076)), ("S", (1.7716, 1.02283374, -1.1438076))], "9 9 7"),
    "ZrSe2": ([(3.798, 0, 0), (-1.899, 3.28916448, 0), (0, 0, 6.192)],
              [("Zr", (0, 0, 0)), ("Se", (0, 2.19277632, 1.548)), ("Se", (1.899, 1.09638816, -1.548))], "9 9 5"),
    "PbO_litharge": ([(3.9744, 0, 0), (0, 3.9744, 0), (0, 0, 5.022)],
                     [("Pb", (0, 1.9872, 1.1806722)), ("Pb", (1.9872, 0, -1.1806722)), ("O", (0, 0, 0)),
                      ("O", (1.9872, 1.9872, 0))], "9 9 7"),
    "GaSe": ([(3.742, 0, 0), (-1.871, 3.24066706, 0), (0, 0, 15.919)],
             [("Ga", (0, 2.16044471, 2.817663)), ("Ga", (1.871, 1.08022235, 10.777163)),
              ("Ga", (1.871, 1.08022235, -2.817663)), ("Ga", (0, 2.16044471, 5.141837)),
              ("Se", (0, 2.16044471, 9.5514)), ("Se", (1.871, 1.08022235, 17.5109)),
              ("Se", (1.871, 1.08022235, -9.5514)), ("Se", (0, 2.16044471, -1.5919))], "9 9 3"),
    "WS2": ([(3.153, 0, 0), (-1.5765, 2.7305781, 0), (0, 0, 12.323)],
            [("W", (0, 1.8203854, 3.08075)), ("W", (1.5765, 0.9101927, 9.24225)),
             ("S", (0, 1.8203854, 7.6710675)), ("S", (1.5765, 0.9101927, 13.8325675)),
             ("S", (0, 1.8203854, -1.5095675)), ("S", (1.5765, 0.9101927, 4.6519325))], "11 11 3"),
}

for variant in sys.argv[2:]:
    for name, (cell, atoms, kmesh) in CRYSTALS.items():
        subsys = "    &CELL\n" + "".join("      %s %14.8f %14.8f %14.8f\n" % (ax, *v) for ax, v in zip("ABC", cell))
        subsys += "    &END CELL\n    &COORD\n" + "".join("      %-3s %14.8f %14.8f %14.8f\n" % (el, *r) for el, r in atoms)
        subsys += "    &END COORD\n" + "".join("    &KIND %s\n      BASIS_SET %s\n      POTENTIAL %s\n    &END KIND\n"
                                               % (el, *KINDS[el]) for el in sorted({el for el, _ in atoms}))
        d = os.path.join(sys.argv[1], variant, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "run.inp"), "w") as f:
            f.write(TEMPLATE.replace("KMESH", kmesh).replace("@SUBSYS@\n", subsys))
