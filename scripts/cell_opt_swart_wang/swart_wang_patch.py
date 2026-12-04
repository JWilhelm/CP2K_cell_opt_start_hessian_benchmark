#!/usr/bin/env python3
"""Test-only patch of the PR 6748 CELL_OPT model Hessian (construct_initial_hess_atoms_and_cell).

usage: swart_wang_patch.py <bfgs_optimizer.F> S|W

S: Swart & Bickelhaupt, Int. J. Quantum Chem. 106, 2536 (2006), as quoted in Wang et al. (arXiv:2508.07544, App. B):
   rho = exp(1 - d/(rcov_A + rcov_B)), bonds with rho >= 0.3, k_bond = 0.35 rho^3,
   k_angle = 0.15 (rho_a rho_b (0.12 + 0.88 sin theta))^2 (twice the constant of Wang et al.).
W: Wang, Luo, Wang, Liu, JCTC 21, 10893 (2025) (arXiv:2508.07544, App. B):
   all atom pairs are bonds, k_bond = 0.35 rho^3, angles with rho_a rho_b >= 0.09,
   k_angle = 0.075 (rho_a rho_b (0.12 + 0.88 sin theta))^2, angle near zero (cos > 0.8) scaled by (1 - sigma)^2,
   near-linear angle (cos < -0.8) gets a second bending coordinate with sigma^2 k,
   sigma = (1 - ((1 - |cos|)/0.2)^2)^2.
Covalent radii: Pyykko & Atsumi 2009 with metals -10 % (setrcov of qs_dispersion_cnum, same table as the xtb Swart
model Hessian). Lower eigenvalue bound 0.1 Ha/bohr^2 as in the PR. No torsions (the PR has none for CELL_OPT).
"""
import sys

path, variant = sys.argv[1], sys.argv[2]
assert variant in ("S", "W")
src = open(path).read()


def sub(old, new, count=1):
    global src
    assert src.count(old) == count, (old, src.count(old))
    src = src.replace(old, new)


sub("   USE force_env_types,                 ONLY: force_env_get,&",
    "   USE qs_dispersion_cnum,              ONLY: setrcov\n"
    "   USE physcon,                         ONLY: bohr\n"
    "   USE force_env_types,                 ONLY: force_env_get,&")

rho_min = "0.3_dp" if variant == "S" else "(min_spring/0.35_dp)**(1.0_dp/3.0_dp)"
k_angle = "0.15_dp" if variant == "S" else "0.075_dp"

# declarations
sub("      REAL(KIND=dp)                                      :: alpha, cos_ab, d2, kspring, r0, rc2, &\n"
    "                                                            sin_ab\n",
    "      REAL(KIND=dp)                                      :: alpha, cos_ab, d2, kspring, r0, rc2, &\n"
    "                                                            sin_ab, rho_min, sigma\n"
    "      REAL(KIND=dp), DIMENSION(2)                        :: kbend\n"
    "      REAL(KIND=dp), DIMENSION(103)                      :: rcov\n"
    "      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: rcov_atom\n")

# covalent radius of every atom
sub("      ! period of every atom in the Lindh table (1: H-He, 2: Li-Ne, 3: all heavier elements)\n"
    "      ALLOCATE (at_row(natom))\n",
    "      CALL setrcov(rcov)\n"
    "      ALLOCATE (rcov_atom(natom))\n"
    "      DO iatom = 1, natom\n"
    "         CALL get_atomic_kind(atomic_kind=particles%els(iatom)%atomic_kind, z=z)\n"
    "         rcov_atom(iatom) = rcov(z)*bohr\n"
    "      END DO\n"
    f"      rho_min = {rho_min}\n"
    "      ! period of every atom in the Lindh table (1: H-He, 2: Li-Ne, 3: all heavier elements)\n"
    "      ALLOCATE (at_row(natom))\n")

# image range: rho = rho_min at d = R (1 - ln rho_min)
sub("      rc2 = MAXVAL(lindh_r0**2 + LOG(lindh_stretch_factor/min_spring)/lindh_alpha)\n",
    "      rc2 = (2.0_dp*MAXVAL(rcov_atom)*(1.0_dp - LOG(rho_min)))**2\n")

# pair cutoff and rho
sub("            rc2 = r0**2 + LOG(lindh_stretch_factor/min_spring)/alpha\n",
    "            r0 = rcov_atom(iatom) + rcov_atom(jatom)\n"
    "            rc2 = (r0*(1.0_dp - LOG(rho_min)))**2\n")
sub("                     rho(n_bond) = EXP(alpha*(r0**2 - d2))\n",
    "                     rho(n_bond) = EXP(1.0_dp - SQRT(d2)/r0)\n")

# stretch
sub("            kspring = 0.5_dp*lindh_stretch_factor*rho(ia)\n",
    "            kspring = 0.5_dp*0.35_dp*rho(ia)**3\n")

# bend: force constant after the angle is known
sub("               kspring = lindh_angle_factor*rho(ia)*rho(ib)\n"
    "               IF (kspring < min_spring) CYCLE\n"
    "               cos_ab = DOT_PRODUCT(bdir(:, ia), bdir(:, ib))\n",
    "               IF (rho(ia)*rho(ib) < 0.09_dp) CYCLE\n"
    "               cos_ab = DOT_PRODUCT(bdir(:, ia), bdir(:, ib))\n"
    "               sin_ab = SQRT(MAX(0.0_dp, 1.0_dp - cos_ab**2))\n"
    f"               kbend(:) = {k_angle}*(rho(ia)*rho(ib)*(0.12_dp + 0.88_dp*sin_ab))**2\n"
    + ("               sigma = (1.0_dp - ((1.0_dp - ABS(cos_ab))/0.2_dp)**2)**2\n"
       "               IF (cos_ab > 0.8_dp) kbend(:) = kbend(:)*(1.0_dp - sigma)**2\n" if variant == "W" else "")
    + "               IF (kbend(1) < min_spring) CYCLE\n")

if variant == "W":
    sub("                  dangle_dbond_b(:, 1) = (cos_ab*bdir(:, ib) - bdir(:, ia))/(blen(ib)*sin_ab)\n",
        "                  dangle_dbond_b(:, 1) = (cos_ab*bdir(:, ib) - bdir(:, ia))/(blen(ib)*sin_ab)\n"
        "                  IF (cos_ab < -0.8_dp) THEN\n"
        "                     ! second bending coordinate perpendicular to the plane of the two bonds\n"
        "                     n_bend = 2\n"
        "                     kbend(2) = sigma**2*kbend(1)\n"
        "                     perp(:, 1) = vector_product(bdir(:, ia), bdir(:, ib))\n"
        "                     perp(:, 1) = perp(:, 1)/NORM2(perp(:, 1))\n"
        "                     dangle_dbond_a(:, 2) = perp(:, 1)/blen(ia)\n"
        "                     dangle_dbond_b(:, 2) = perp(:, 1)/blen(ib)\n"
        "                  END IF\n")

sub("                  CALL add_spring_to_hessian(local_hess, row_local, col_local, kspring, dq_dx, &\n"
    "                                             [iatom, partner(ia), partner(ib)], n_coord)\n",
    "                  CALL add_spring_to_hessian(local_hess, row_local, col_local, kbend(ibend), dq_dx, &\n"
    "                                             [iatom, partner(ia), partner(ib)], n_coord)\n")

sub("                  sin_ab = SQRT(1.0_dp - cos_ab**2)\n", "")

open(path, "w").write(src)
print("patched", variant)
