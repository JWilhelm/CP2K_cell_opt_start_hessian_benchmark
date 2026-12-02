"""PBE-D3(BJ) CELL_OPT from the experimental start cells of five layered crystals whose RPA cell optimizations walked uphill
(SnSe2, SnS2, PtS2, ZrSe2, PbO litharge); same template as the layered test bed. Usage: python make_skala_pbed3.py <outdir> <variant>..."""
import os
import sys

TEMPLATE = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "template.inp")).read()
KINDS = {"Sn": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"), "Se": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6"),
         "S": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6"), "Pt": ("TZV2P-MOLOPT-PBE-GTH-q18", "GTH-PBE-q18"),
         "Zr": ("TZV2P-MOLOPT-PBE-GTH-q12", "GTH-PBE-q12"), "Pb": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"),
         "O": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6")}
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
