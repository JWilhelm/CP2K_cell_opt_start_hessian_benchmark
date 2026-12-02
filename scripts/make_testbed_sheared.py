"""PBE-D3 CELL_OPT test bed of 3D-bonded crystals whose cell shape must relax.

Experimental structures (Si, diamond, alpha-quartz, rutile TiO2, wurtzite ZnO, urea), started with the strain
x -> (1 + sign*EPS) x, EPS with 1-2 % normal and 1-1.5 % shear components (fractional coordinates fixed), sign = -1
and +1. Same method and criteria as make_testbed.py.  Usage: python make_testbed_sheared.py <outdir> <setting>...
"""
import os
import sys

import numpy as np

from make_testbed import HERE, dft_input, strained_subsys

EPS = np.array([[0.020, 0.015, 0.000],
                [0.015, -0.010, 0.010],
                [0.000, 0.010, 0.015]])

KINDS = {
    "H": ("TZV2P-MOLOPT-PBE-GTH-q1", "GTH-PBE-q1"),
    "C": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"),
    "N": ("TZV2P-MOLOPT-PBE-GTH-q5", "GTH-PBE-q5"),
    "O": ("TZV2P-MOLOPT-PBE-GTH-q6", "GTH-PBE-q6"),
    "Si": ("TZV2P-MOLOPT-PBE-GTH-q4", "GTH-PBE-q4"),
    "Ti": ("TZV2P-MOLOPT-PBE-GTH-q12", "GTH-PBE-q12"),
    "Zn": ("TZV2P-MOLOPT-PBE-GTH-q12", "GTH-PBE-q12"),
}


def hexagonal(a, c):
    return np.array([[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, c]])


def expand(ops, sites):
    """All distinct images of the Wyckoff sites under the symmetry operations, as (element, fractional)."""
    out = []
    for el, s in sites:
        for op in ops:
            f = np.mod(np.array(op(*s), float), 1.0)
            if not any(e == el and np.allclose(np.mod(f - g + 0.5, 1.0) - 0.5, 0, atol=1e-6) for e, g in out):
                out.append((el, f))
    return out


P4b21m = [lambda x, y, z: (x, y, z), lambda x, y, z: (-x, -y, z), lambda x, y, z: (y, -x, -z),
          lambda x, y, z: (-y, x, -z), lambda x, y, z: (-x + .5, y + .5, -z), lambda x, y, z: (x + .5, -y + .5, -z),
          lambda x, y, z: (-y + .5, -x + .5, z), lambda x, y, z: (y + .5, x + .5, z)]
U, W = 0.3048, 0.3819
CRYSTALS = {
    # name: (cell [A], [(element, fractional)], k mesh)
    "Si": (np.array([[0, 2.7155, 2.7155], [2.7155, 0, 2.7155], [2.7155, 2.7155, 0]]),
           [("Si", (0, 0, 0)), ("Si", (.25, .25, .25))], "8 8 8"),
    "diamond": (np.array([[0, 1.7835, 1.7835], [1.7835, 0, 1.7835], [1.7835, 1.7835, 0]]),
                [("C", (0, 0, 0)), ("C", (.25, .25, .25))], "10 10 10"),
    # alpha-quartz P3_221, Levien et al., Am. Mineral. 65, 920 (1980)
    "quartz": (hexagonal(4.9134, 5.4052),
               [("Si", (.4697, 0, 0)), ("Si", (0, .4697, 2 / 3)), ("Si", (.5303, .5303, 1 / 3)),
                ("O", (.4135, .2669, .1191)), ("O", (.7331, .1466, .7858)), ("O", (.1466, .7331, .8809)),
                ("O", (.8534, .5865, .4524)), ("O", (.5865, .8534, .2142)), ("O", (.2669, .4135, .5476))], "4 4 4"),
    # rutile P4_2/mnm
    "rutile": (np.diag([4.5937, 4.5937, 2.9587]),
               [("Ti", (0, 0, 0)), ("Ti", (.5, .5, .5)), ("O", (U, U, 0)), ("O", (1 - U, 1 - U, 0)),
                ("O", (.5 + U, .5 - U, .5)), ("O", (.5 - U, .5 + U, .5))], "4 4 6"),
    # wurtzite ZnO P6_3mc
    "ZnO": (hexagonal(3.2496, 5.2042),
            [("Zn", (1 / 3, 2 / 3, 0)), ("Zn", (2 / 3, 1 / 3, .5)), ("O", (1 / 3, 2 / 3, W)),
             ("O", (2 / 3, 1 / 3, .5 + W))], "6 6 4"),
    # urea P-42_1m, neutron structure of Swaminathan et al., Acta Cryst. B 40, 300 (1984)
    "urea": (np.diag([5.565, 5.565, 4.684]),
             expand(P4b21m, [("C", (0, .5, .3260)), ("O", (0, .5, .5953)), ("N", (.1459, .6459, .1766)),
                             ("H", (.2575, .7575, .2827)), ("H", (.1441, .6441, -.0380))]), "3 3 3"),
}


def main():
    outdir = sys.argv[1]
    template = open(os.path.join(HERE, "input_templates/dft/pbed3_MoS2.inp")).read()
    for name, (cell, frac, kmesh) in CRYSTALS.items():
        atoms = [(el, cell.T @ np.array(f, float)) for el, f in frac]
        kinds = sorted({el for el, _ in atoms})
        kind_text = "".join("    &KIND %s\n      BASIS_SET %s\n      POTENTIAL %s\n    &END KIND\n" % (el, *KINDS[el])
                            for el in kinds)
        for start, sign in (("sheared_minus", -1), ("sheared_plus", +1)):
            subsys = strained_subsys(cell, atoms, np.eye(3) + sign * EPS)
            for setting in sys.argv[2:]:
                d = os.path.join(outdir, setting, "%s_%s" % (name, start))
                os.makedirs(d, exist_ok=True)
                text = dft_input(name, "run", subsys, [], kmesh, setting, template)
                head, rest = text.split("    &KIND", 1)
                text = head + kind_text + rest[rest.rindex("&END KIND\n") + len("&END KIND\n"):]
                with open(os.path.join(d, "run.inp"), "w") as f:
                    f.write(text)


if __name__ == "__main__":
    main()
