# Real crystals (experimental structures, lattice constants in A from standard tables: Kittel, Wyckoff, Landolt-Boernstein;
# mostly room temperature). real_crystals() returns {name: (structure type, lattice vectors [A], [(element, cartesian position)])}.
import numpy as np

S3 = np.sqrt(3.0)


def cubic(a):
    return a * np.eye(3)


def fcc(a):
    return 0.5 * a * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)


def bcc(a):
    return 0.5 * a * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float)


def hexagonal(a, c):
    return np.array([[a, 0, 0], [-0.5 * a, 0.5 * S3 * a, 0], [0, 0, c]])


def tetragonal(a, c):
    return np.diag([a, a, c]).astype(float)


def rhombohedral(a, alpha_deg):
    ca = np.cos(np.radians(alpha_deg))
    return a * np.array([[1, 0, 0], [ca, np.sqrt(1 - ca**2), 0],
                         [ca, ca * (1 - ca) / np.sqrt(1 - ca**2), np.sqrt(1 - ca**2 - (ca * (1 - ca))**2 / (1 - ca**2))]])


def rhombohedral_from_hexagonal(a, c):  # primitive vectors of a rhombohedral lattice given by its hexagonal axes a, c
    return np.array([[0.5 * a, 0.5 * a / S3, c / 3], [-0.5 * a, 0.5 * a / S3, c / 3], [0, -a / S3, c / 3]])


T, TT = 1.0 / 3.0, 2.0 / 3.0
# hexagonal fractional coordinates -> fractional coordinates of rhombohedral_from_hexagonal
HEXAGONAL_TO_RHOMBOHEDRAL = np.linalg.inv(np.array([[TT, T, T], [-T, T, T], [-T, -TT, T]]))
prototypes = {  # name: (lattice builder, [(species index, fractional position as function of the internal parameter u)])
    "fcc": (fcc, lambda u: [(0, (0, 0, 0))]),
    "bcc": (bcc, lambda u: [(0, (0, 0, 0))]),
    "sc": (cubic, lambda u: [(0, (0, 0, 0))]),
    "hcp": (hexagonal, lambda u: [(0, (T, TT, .25)), (0, (TT, T, .75))]),
    "bct": (tetragonal, lambda u: [(0, (0, 0, 0)), (0, (.5, .5, .5))]),
    "A7": (rhombohedral, lambda u: [(0, (u, u, u)), (0, (-u, -u, -u))]),
    "A8": (hexagonal, lambda u: [(0, (u, 0, T)), (0, (0, u, TT)), (0, (-u, -u, 0))]),
    "diamond": (fcc, lambda u: [(0, (0, 0, 0)), (0, (.25, .25, .25))]),
    "zincblende": (fcc, lambda u: [(0, (0, 0, 0)), (1, (.25, .25, .25))]),
    "rocksalt": (fcc, lambda u: [(0, (0, 0, 0)), (1, (.5, .5, .5))]),
    "CsCl": (cubic, lambda u: [(0, (0, 0, 0)), (1, (.5, .5, .5))]),
    "fluorite": (fcc, lambda u: [(0, (0, 0, 0)), (1, (.25, .25, .25)), (1, (.75, .75, .75))]),
    "BiF3": (fcc, lambda u: [(0, (0, 0, 0)), (1, (.25, .25, .25)), (1, (.75, .75, .75)), (1, (.5, .5, .5))]),
    "perovskite": (cubic, lambda u: [(0, (0, 0, 0)), (1, (.5, .5, .5)), (2, (.5, .5, 0)), (2, (.5, 0, .5)), (2, (0, .5, .5))]),
    "ReO3": (cubic, lambda u: [(0, (0, 0, 0)), (1, (.5, 0, 0)), (1, (0, .5, 0)), (1, (0, 0, .5))]),
    "cuprite": (cubic, lambda u: [(1, (0, 0, 0)), (1, (.5, .5, .5)), (0, (.25, .25, .25)), (0, (.75, .75, .25)),
                                  (0, (.75, .25, .75)), (0, (.25, .75, .75))]),
    "Cu3Au": (cubic, lambda u: [(1, (0, 0, 0)), (0, (.5, .5, 0)), (0, (.5, 0, .5)), (0, (0, .5, .5))]),
    "A15": (cubic, lambda u: [(1, (0, 0, 0)), (1, (.5, .5, .5)), (0, (.25, 0, .5)), (0, (.75, 0, .5)), (0, (.5, .25, 0)),
                              (0, (.5, .75, 0)), (0, (0, .5, .25)), (0, (0, .5, .75))]),
    "pyrite": (cubic, lambda u: [(0, (0, 0, 0)), (0, (0, .5, .5)), (0, (.5, 0, .5)), (0, (.5, .5, 0))]
               + [(1, tuple(s * np.array(p))) for s in (1, -1) for p in ((u, u, u), (.5 + u, .5 - u, -u), (-u, .5 + u, .5 - u),
                                                                           (.5 - u, -u, .5 + u))]),
    "wurtzite": (hexagonal, lambda u: [(0, (T, TT, 0)), (0, (TT, T, .5)), (1, (T, TT, u)), (1, (TT, T, .5 + u))]),
    "h-BN": (hexagonal, lambda u: [(0, (T, TT, .25)), (0, (TT, T, .75)), (1, (TT, T, .25)), (1, (T, TT, .75))]),
    "graphite": (hexagonal, lambda u: [(0, (0, 0, .25)), (0, (0, 0, .75)), (0, (T, TT, .25)), (0, (TT, T, .75))]),
    "2H-MoS2": (hexagonal, lambda u: [(0, (T, TT, .25)), (0, (TT, T, .75)), (1, (T, TT, u)), (1, (TT, T, u + .5)),
                                      (1, (T, TT, .5 - u)), (1, (TT, T, 1 - u))]),
    "CdI2": (hexagonal, lambda u: [(0, (0, 0, 0)), (1, (T, TT, u)), (1, (TT, T, -u))]),
    "WC": (hexagonal, lambda u: [(0, (0, 0, 0)), (1, (T, TT, .5))]),
    "rutile": (tetragonal, lambda u: [(0, (0, 0, 0)), (0, (.5, .5, .5)), (1, (u, u, 0)), (1, (-u, -u, 0)),
                                      (1, (.5 + u, .5 - u, .5)), (1, (.5 - u, .5 + u, .5))]),
    "anatase": (tetragonal, lambda u: [(0, (0, 0, 0)), (0, (0, .5, .25)), (0, (.5, .5, .5)), (0, (.5, 0, .75))]
                + [(1, ((x + s) % 1, (y + s) % 1, (z + s) % 1)) for s in (0, .5)
                   for x, y, z in ((0, 0, u), (0, 0, -u), (0, .5, .25 + u), (0, .5, .25 - u))]),
    "corundum": (rhombohedral_from_hexagonal, lambda u: [(i, tuple(np.array(h) @ HEXAGONAL_TO_RHOMBOHEDRAL)) for i, h in (  # u = (z_A, x_B)
        (0, (0, 0, u[0])), (0, (0, 0, .5 - u[0])), (0, (0, 0, -u[0])), (0, (0, 0, .5 + u[0])),
        (1, (u[1], 0, .25)), (1, (0, u[1], .25)), (1, (-u[1], -u[1], .25)), (1, (-u[1], 0, .75)), (1, (0, -u[1], .75)),
        (1, (u[1], u[1], .75)))]),
    "PdO": (tetragonal, lambda u: [(0, (0, .5, 0)), (0, (.5, 0, .5)), (1, (0, 0, .25)), (1, (0, 0, .75))]),
    "XeF2": (tetragonal, lambda u: [(0, (0, 0, 0)), (0, (.5, .5, .5)), (1, (0, 0, u)), (1, (0, 0, -u)), (1, (.5, .5, .5 + u)),
                                    (1, (.5, .5, .5 - u))]),
}

# (name, prototype, species, lattice parameters, internal parameter)
table = [
    # elemental crystals
    ("He", "hcp", ["He"], (3.57, 5.83), None), ("Ne", "fcc", ["Ne"], (4.46,), None), ("Ar", "fcc", ["Ar"], (5.31,), None),
    ("Kr", "fcc", ["Kr"], (5.64,), None), ("Xe", "fcc", ["Xe"], (6.13,), None),
    ("Li", "bcc", ["Li"], (3.51,), None), ("Na", "bcc", ["Na"], (4.29,), None), ("K", "bcc", ["K"], (5.33,), None),
    ("Rb", "bcc", ["Rb"], (5.59,), None), ("Cs", "bcc", ["Cs"], (6.05,), None),
    ("Be", "hcp", ["Be"], (2.29, 3.58), None), ("Mg", "hcp", ["Mg"], (3.21, 5.21), None), ("Ca", "fcc", ["Ca"], (5.58,), None),
    ("Sr", "fcc", ["Sr"], (6.08,), None), ("Ba", "bcc", ["Ba"], (5.02,), None),
    ("Sc", "hcp", ["Sc"], (3.31, 5.27), None), ("Ti", "hcp", ["Ti"], (2.95, 4.68), None), ("V", "bcc", ["V"], (3.03,), None),
    ("Cr", "bcc", ["Cr"], (2.88,), None), ("Fe", "bcc", ["Fe"], (2.87,), None), ("Co", "hcp", ["Co"], (2.51, 4.07), None),
    ("Ni", "fcc", ["Ni"], (3.52,), None), ("Cu", "fcc", ["Cu"], (3.61,), None), ("Zn", "hcp", ["Zn"], (2.66, 4.95), None),
    ("Y", "hcp", ["Y"], (3.65, 5.73), None), ("Zr", "hcp", ["Zr"], (3.23, 5.15), None), ("Nb", "bcc", ["Nb"], (3.30,), None),
    ("Mo", "bcc", ["Mo"], (3.15,), None), ("Tc", "hcp", ["Tc"], (2.74, 4.40), None), ("Ru", "hcp", ["Ru"], (2.71, 4.28), None),
    ("Rh", "fcc", ["Rh"], (3.80,), None), ("Pd", "fcc", ["Pd"], (3.89,), None), ("Ag", "fcc", ["Ag"], (4.09,), None),
    ("Cd", "hcp", ["Cd"], (2.98, 5.62), None), ("Hf", "hcp", ["Hf"], (3.19, 5.05), None), ("Ta", "bcc", ["Ta"], (3.30,), None),
    ("W", "bcc", ["W"], (3.16,), None), ("Re", "hcp", ["Re"], (2.76, 4.46), None), ("Os", "hcp", ["Os"], (2.74, 4.32), None),
    ("Ir", "fcc", ["Ir"], (3.84,), None), ("Pt", "fcc", ["Pt"], (3.92,), None), ("Au", "fcc", ["Au"], (4.08,), None),
    ("Al", "fcc", ["Al"], (4.05,), None), ("In", "bct", ["In"], (3.25, 4.95), None), ("Tl", "hcp", ["Tl"], (3.46, 5.52), None),
    ("C", "diamond", ["C"], (3.567,), None), ("graphite", "graphite", ["C"], (2.461, 6.708), None),
    ("Si", "diamond", ["Si"], (5.431,), None), ("Ge", "diamond", ["Ge"], (5.658,), None), ("Sn", "diamond", ["Sn"], (6.489,), None),
    ("Pb", "fcc", ["Pb"], (4.95,), None), ("As", "A7", ["As"], (4.131, 54.13), 0.227), ("Sb", "A7", ["Sb"], (4.507, 57.11), 0.2335),
    ("Bi", "A7", ["Bi"], (4.746, 57.23), 0.237), ("Po", "sc", ["Po"], (3.359,), None),
    ("Se", "A8", ["Se"], (4.366, 4.954), 0.2254), ("Te", "A8", ["Te"], (4.457, 5.927), 0.2633),
    # rocksalt
    ("LiH", "rocksalt", ["Li", "H"], (4.084,), None), ("NaH", "rocksalt", ["Na", "H"], (4.890,), None),
    ("LiF", "rocksalt", ["Li", "F"], (4.026,), None), ("LiCl", "rocksalt", ["Li", "Cl"], (5.130,), None),
    ("LiBr", "rocksalt", ["Li", "Br"], (5.501,), None), ("LiI", "rocksalt", ["Li", "I"], (6.000,), None),
    ("NaF", "rocksalt", ["Na", "F"], (4.634,), None), ("NaCl", "rocksalt", ["Na", "Cl"], (5.640,), None),
    ("NaBr", "rocksalt", ["Na", "Br"], (5.973,), None), ("NaI", "rocksalt", ["Na", "I"], (6.473,), None),
    ("KF", "rocksalt", ["K", "F"], (5.347,), None), ("KCl", "rocksalt", ["K", "Cl"], (6.293,), None),
    ("KBr", "rocksalt", ["K", "Br"], (6.600,), None), ("KI", "rocksalt", ["K", "I"], (7.066,), None),
    ("RbF", "rocksalt", ["Rb", "F"], (5.652,), None), ("RbCl", "rocksalt", ["Rb", "Cl"], (6.581,), None),
    ("RbBr", "rocksalt", ["Rb", "Br"], (6.889,), None), ("RbI", "rocksalt", ["Rb", "I"], (7.342,), None),
    ("CsF", "rocksalt", ["Cs", "F"], (6.014,), None),
    ("MgO", "rocksalt", ["Mg", "O"], (4.212,), None), ("CaO", "rocksalt", ["Ca", "O"], (4.811,), None),
    ("SrO", "rocksalt", ["Sr", "O"], (5.160,), None), ("BaO", "rocksalt", ["Ba", "O"], (5.539,), None),
    ("MgS", "rocksalt", ["Mg", "S"], (5.200,), None), ("CaS", "rocksalt", ["Ca", "S"], (5.690,), None),
    ("SrS", "rocksalt", ["Sr", "S"], (6.020,), None), ("BaS", "rocksalt", ["Ba", "S"], (6.387,), None),
    ("CaSe", "rocksalt", ["Ca", "Se"], (5.916,), None), ("SrSe", "rocksalt", ["Sr", "Se"], (6.236,), None),
    ("BaSe", "rocksalt", ["Ba", "Se"], (6.593,), None), ("CaTe", "rocksalt", ["Ca", "Te"], (6.348,), None),
    ("SrTe", "rocksalt", ["Sr", "Te"], (6.660,), None), ("BaTe", "rocksalt", ["Ba", "Te"], (7.000,), None),
    ("MnO", "rocksalt", ["Mn", "O"], (4.445,), None), ("FeO", "rocksalt", ["Fe", "O"], (4.326,), None),
    ("CoO", "rocksalt", ["Co", "O"], (4.260,), None), ("NiO", "rocksalt", ["Ni", "O"], (4.177,), None),
    ("CdO", "rocksalt", ["Cd", "O"], (4.695,), None), ("MnS", "rocksalt", ["Mn", "S"], (5.224,), None),
    ("TiC", "rocksalt", ["Ti", "C"], (4.328,), None), ("TiN", "rocksalt", ["Ti", "N"], (4.240,), None),
    ("VC", "rocksalt", ["V", "C"], (4.165,), None), ("VN", "rocksalt", ["V", "N"], (4.136,), None),
    ("CrN", "rocksalt", ["Cr", "N"], (4.148,), None), ("ZrC", "rocksalt", ["Zr", "C"], (4.698,), None),
    ("ZrN", "rocksalt", ["Zr", "N"], (4.578,), None), ("NbC", "rocksalt", ["Nb", "C"], (4.470,), None),
    ("NbN", "rocksalt", ["Nb", "N"], (4.392,), None), ("HfC", "rocksalt", ["Hf", "C"], (4.638,), None),
    ("HfN", "rocksalt", ["Hf", "N"], (4.525,), None), ("TaC", "rocksalt", ["Ta", "C"], (4.455,), None),
    ("ScN", "rocksalt", ["Sc", "N"], (4.500,), None), ("YN", "rocksalt", ["Y", "N"], (4.877,), None),
    ("PbS", "rocksalt", ["Pb", "S"], (5.936,), None), ("PbSe", "rocksalt", ["Pb", "Se"], (6.124,), None),
    ("PbTe", "rocksalt", ["Pb", "Te"], (6.462,), None), ("SnTe", "rocksalt", ["Sn", "Te"], (6.313,), None),
    ("AgF", "rocksalt", ["Ag", "F"], (4.936,), None), ("AgCl", "rocksalt", ["Ag", "Cl"], (5.550,), None),
    ("AgBr", "rocksalt", ["Ag", "Br"], (5.775,), None), ("PdH", "rocksalt", ["Pd", "H"], (4.090,), None),
    # CsCl type
    ("CsCl", "CsCl", ["Cs", "Cl"], (4.123,), None), ("CsBr", "CsCl", ["Cs", "Br"], (4.295,), None),
    ("CsI", "CsCl", ["Cs", "I"], (4.567,), None), ("TlCl", "CsCl", ["Tl", "Cl"], (3.834,), None),
    ("TlBr", "CsCl", ["Tl", "Br"], (3.986,), None), ("NiAl", "CsCl", ["Ni", "Al"], (2.887,), None),
    ("FeAl", "CsCl", ["Fe", "Al"], (2.909,), None), ("CoAl", "CsCl", ["Co", "Al"], (2.862,), None),
    ("CuZn", "CsCl", ["Cu", "Zn"], (2.950,), None),
    # zincblende
    ("BN", "zincblende", ["B", "N"], (3.616,), None), ("BP", "zincblende", ["B", "P"], (4.538,), None),
    ("BAs", "zincblende", ["B", "As"], (4.777,), None), ("SiC", "zincblende", ["Si", "C"], (4.360,), None),
    ("AlP", "zincblende", ["Al", "P"], (5.463,), None), ("AlAs", "zincblende", ["Al", "As"], (5.661,), None),
    ("AlSb", "zincblende", ["Al", "Sb"], (6.136,), None), ("GaP", "zincblende", ["Ga", "P"], (5.451,), None),
    ("GaAs", "zincblende", ["Ga", "As"], (5.653,), None), ("GaSb", "zincblende", ["Ga", "Sb"], (6.096,), None),
    ("InP", "zincblende", ["In", "P"], (5.869,), None), ("InAs", "zincblende", ["In", "As"], (6.058,), None),
    ("InSb", "zincblende", ["In", "Sb"], (6.479,), None), ("ZnS", "zincblende", ["Zn", "S"], (5.409,), None),
    ("ZnSe", "zincblende", ["Zn", "Se"], (5.668,), None), ("ZnTe", "zincblende", ["Zn", "Te"], (6.104,), None),
    ("CdTe", "zincblende", ["Cd", "Te"], (6.482,), None), ("HgS", "zincblende", ["Hg", "S"], (5.851,), None),
    ("HgSe", "zincblende", ["Hg", "Se"], (6.085,), None), ("HgTe", "zincblende", ["Hg", "Te"], (6.461,), None),
    ("CuCl", "zincblende", ["Cu", "Cl"], (5.420,), None), ("CuBr", "zincblende", ["Cu", "Br"], (5.695,), None),
    ("CuI", "zincblende", ["Cu", "I"], (6.054,), None), ("AgI", "zincblende", ["Ag", "I"], (6.499,), None),
    ("BeS", "zincblende", ["Be", "S"], (4.863,), None), ("BeSe", "zincblende", ["Be", "Se"], (5.137,), None),
    ("BeTe", "zincblende", ["Be", "Te"], (5.617,), None),
    # fluorite and antifluorite (first species on the fcc site)
    ("CaF2", "fluorite", ["Ca", "F"], (5.463,), None), ("SrF2", "fluorite", ["Sr", "F"], (5.800,), None),
    ("BaF2", "fluorite", ["Ba", "F"], (6.200,), None), ("CdF2", "fluorite", ["Cd", "F"], (5.388,), None),
    ("PbF2", "fluorite", ["Pb", "F"], (5.940,), None), ("Li2O", "fluorite", ["O", "Li"], (4.619,), None),
    ("Na2O", "fluorite", ["O", "Na"], (5.550,), None), ("K2O", "fluorite", ["O", "K"], (6.436,), None),
    ("Rb2O", "fluorite", ["O", "Rb"], (6.740,), None), ("Li2S", "fluorite", ["S", "Li"], (5.710,), None),
    ("Na2S", "fluorite", ["S", "Na"], (6.526,), None), ("K2S", "fluorite", ["S", "K"], (7.391,), None),
    ("Mg2Si", "fluorite", ["Si", "Mg"], (6.351,), None), ("Mg2Ge", "fluorite", ["Ge", "Mg"], (6.390,), None),
    ("Mg2Sn", "fluorite", ["Sn", "Mg"], (6.760,), None), ("Be2C", "fluorite", ["C", "Be"], (4.342,), None),
    ("AuAl2", "fluorite", ["Au", "Al"], (6.000,), None), ("AuGa2", "fluorite", ["Au", "Ga"], (6.075,), None),
    ("AuIn2", "fluorite", ["Au", "In"], (6.502,), None), ("CoSi2", "fluorite", ["Co", "Si"], (5.365,), None),
    ("NiSi2", "fluorite", ["Ni", "Si"], (5.406,), None), ("TiH2", "fluorite", ["Ti", "H"], (4.450,), None),
    ("BiF3", "BiF3", ["Bi", "F"], (5.853,), None),
    # perovskites, ReO3, cuprite, Cu3Au, A15, pyrite
    ("SrTiO3", "perovskite", ["Sr", "Ti", "O"], (3.905,), None), ("BaTiO3", "perovskite", ["Ba", "Ti", "O"], (4.000,), None),
    ("KTaO3", "perovskite", ["K", "Ta", "O"], (3.989,), None), ("BaZrO3", "perovskite", ["Ba", "Zr", "O"], (4.193,), None),
    ("KMgF3", "perovskite", ["K", "Mg", "F"], (3.989,), None), ("KZnF3", "perovskite", ["K", "Zn", "F"], (4.055,), None),
    ("KNiF3", "perovskite", ["K", "Ni", "F"], (4.012,), None), ("KMnF3", "perovskite", ["K", "Mn", "F"], (4.189,), None),
    ("KCoF3", "perovskite", ["K", "Co", "F"], (4.071,), None), ("RbCaF3", "perovskite", ["Rb", "Ca", "F"], (4.455,), None),
    ("ReO3", "ReO3", ["Re", "O"], (3.748,), None),
    ("Cu2O", "cuprite", ["Cu", "O"], (4.270,), None), ("Ag2O", "cuprite", ["Ag", "O"], (4.720,), None),
    ("Cu3Au", "Cu3Au", ["Cu", "Au"], (3.749,), None), ("Ni3Al", "Cu3Au", ["Ni", "Al"], (3.572,), None),
    ("Nb3Sn", "A15", ["Nb", "Sn"], (5.290,), None), ("V3Si", "A15", ["V", "Si"], (4.720,), None),
    ("Cr3Si", "A15", ["Cr", "Si"], (4.560,), None), ("Mo3Si", "A15", ["Mo", "Si"], (4.890,), None),
    ("Nb3Al", "A15", ["Nb", "Al"], (5.190,), None),
    ("FeS2", "pyrite", ["Fe", "S"], (5.418,), 0.385), ("RuS2", "pyrite", ["Ru", "S"], (5.611,), 0.388),
    # hexagonal
    ("ZnO", "wurtzite", ["Zn", "O"], (3.250, 5.207), 0.382), ("BeO", "wurtzite", ["Be", "O"], (2.698, 4.377), 0.378),
    ("AlN", "wurtzite", ["Al", "N"], (3.112, 4.982), 0.382), ("GaN", "wurtzite", ["Ga", "N"], (3.189, 5.185), 0.377),
    ("InN", "wurtzite", ["In", "N"], (3.545, 5.703), 0.377), ("CdS", "wurtzite", ["Cd", "S"], (4.136, 6.714), 0.377),
    ("CdSe", "wurtzite", ["Cd", "Se"], (4.300, 7.011), 0.376),
    ("h-BN", "h-BN", ["B", "N"], (2.504, 6.661), None),
    ("BN-wurtzite", "wurtzite", ["B", "N"], (2.5505, 4.2194), 0.375),
    ("MoS2", "2H-MoS2", ["Mo", "S"], (3.160, 12.294), 0.621), ("WS2", "2H-MoS2", ["W", "S"], (3.153, 12.323), 0.6225),
    ("MoSe2", "2H-MoS2", ["Mo", "Se"], (3.289, 12.927), 0.621), ("WSe2", "2H-MoS2", ["W", "Se"], (3.282, 12.960), 0.621),
    ("TiS2", "CdI2", ["Ti", "S"], (3.407, 5.695), 0.25), ("CdI2", "CdI2", ["Cd", "I"], (4.240, 6.840), 0.25),
    ("WC", "WC", ["W", "C"], (2.906, 2.837), None),
    # tetragonal
    ("TiO2-rutile", "rutile", ["Ti", "O"], (4.594, 2.959), 0.305), ("TiO2-anatase", "anatase", ["Ti", "O"], (3.785, 9.514), 0.208),
    ("SnO2", "rutile", ["Sn", "O"], (4.737, 3.186), 0.307), ("GeO2", "rutile", ["Ge", "O"], (4.397, 2.863), 0.306),
    ("PbO2", "rutile", ["Pb", "O"], (4.955, 3.383), 0.307), ("RuO2", "rutile", ["Ru", "O"], (4.492, 3.107), 0.306),
    ("IrO2", "rutile", ["Ir", "O"], (4.498, 3.154), 0.308), ("OsO2", "rutile", ["Os", "O"], (4.500, 3.184), 0.308),
    ("RhO2", "rutile", ["Rh", "O"], (4.486, 3.088), 0.306), ("CrO2", "rutile", ["Cr", "O"], (4.421, 2.917), 0.301),
    ("VO2", "rutile", ["V", "O"], (4.554, 2.857), 0.300), ("MnO2", "rutile", ["Mn", "O"], (4.398, 2.873), 0.302),
    ("MgF2", "rutile", ["Mg", "F"], (4.621, 3.052), 0.303), ("MnF2", "rutile", ["Mn", "F"], (4.874, 3.310), 0.305),
    ("FeF2", "rutile", ["Fe", "F"], (4.697, 3.309), 0.300), ("CoF2", "rutile", ["Co", "F"], (4.695, 3.180), 0.306),
    ("NiF2", "rutile", ["Ni", "F"], (4.651, 3.084), 0.302), ("ZnF2", "rutile", ["Zn", "F"], (4.703, 3.134), 0.303),
    ("MgH2", "rutile", ["Mg", "H"], (4.517, 3.021), 0.304),
    ("SiO2-stishovite", "rutile", ["Si", "O"], (4.1811, 2.6665), 0.3062),
    ("Al2O3-corundum", "corundum", ["Al", "O"], (4.7582, 12.9897), (0.35216, 0.30624)),
    ("PdO", "PdO", ["Pd", "O"], (3.043, 5.336), None), ("PtO", "PdO", ["Pt", "O"], (3.080, 5.340), None),
    ("XeF2", "XeF2", ["Xe", "F"], (4.315, 6.990), 0.2837),
]


def real_crystals():
    out = {}
    for name, proto, species, lattice_parameters, u in table:
        build_lattice, sites = prototypes[proto]
        lat = build_lattice(*lattice_parameters)
        out[name] = (proto, lat, [(species[i], np.array(f, float) @ lat) for i, f in sites(u)])
    return out


if __name__ == "__main__":  # shortest interatomic distance of every crystal, as a check of the typed structures
    from itertools import product
    count = {}
    for name, (proto, lat, atoms) in real_crystals().items():
        dmin = min(np.linalg.norm(ra - rb + np.array(n) @ lat) for (ea, ra), (eb, rb) in product(atoms, atoms)
                   for n in product((-1, 0, 1), repeat=3) if not (ra is rb and n == (0, 0, 0)))
        for e in set(e for e, _ in atoms):
            count[e] = count.get(e, 0) + 1
        print("%-14s %-11s atoms %2d  shortest distance %.3f A" % (name, proto, len(atoms), dmin))
    print(len(count), "elements;", " ".join("%s:%d" % kv for kv in sorted(count.items(), key=lambda t: t[1])))
