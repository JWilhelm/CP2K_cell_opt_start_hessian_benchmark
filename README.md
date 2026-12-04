# Benchmark for CP2K PR #6748 (start Hessian of CELL_OPT with BFGS) and PR #6751 (symmetric Lindh α)

This repository holds the calculations behind [cp2k/cp2k#6748](https://github.com/cp2k/cp2k/pull/6748) and [cp2k/cp2k#6751](https://github.com/cp2k/cp2k/pull/6751), which change two things in the optimizer `BFGS`. (1) In the current CP2K master (c3cad9147c), `CELL_OPT` starts from an isotropic Hessian, in which every atomic coordinate and every cell variable has the same curvature; a layered crystal is 100 to 1000 times softer along the stacking axis than in the layer plane, so the cell creeps along the stacking axis in many small steps. With `USE_MODEL_HESSIAN T`, cp2k/cp2k#6748 builds the start Hessian from the model Hessian of Lindh et al., Chem. Phys. Lett. 241, 423 (1995), summed over the periodic crystal: stretch springs between each atom and the periodic images of the other atoms and bending springs, differentiated with respect to the atom positions and the cell matrix. Eigenvalues of this model Hessian below 0.1 Ha/bohr² are raised to 0.1, as `GEO_OPT` already does. The default for `CELL_OPT` stays `USE_MODEL_HESSIAN F`, the isotropic start Hessian of the current master. (2) This point was part of cp2k/cp2k#6748 at first and was moved to cp2k/cp2k#6751; the molecule set below belongs to it. The parameter α of this model Hessian, which `GEO_OPT` already uses in the current master, must be symmetric in the two atoms of a pair, but the table holds 0.3494 for a heavier atom followed by H and 0.3949 for H followed by the heavier atom, so the optimization path depends on the order of the atoms in the input. cp2k/cp2k#6751 sets both entries to 0.3949, the value of Lindh et al., Table 1.

## Result

`figures/fig_evaluations.pdf` shows the number of force evaluations of every run (grey: current master, blue: with the PR; in panel (c) blue is the α fix of cp2k/cp2k#6751).

- Panel (a): bars for the 31 cell optimizations of 16 crystals; "−" is the compressed start cell, "+" the expanded one, "exp." the experimental cell. The PR needs fewer force evaluations in 24 runs, the same number in 6 (NaCl − and +, Ne − and +, Si −, diamond −) and more in 1 (MoO₃ +, 44 → 57). The layered crystals go from 531 to 346 evaluations, the cubic crystals from 66 to 63.
- Panel (b): bars for the 12 sheared start cells of 6 crystals (left of the dashed line) and for the 5 start cells of RPA cell optimizations (right of it). The PR needs fewer force evaluations in all 17 runs, for example ZnO − 55 → 38 and urea − 84 → 42.
- Panel (c): `GEO_OPT` of 51 molecules from two start geometries each; the number of force evaluations with the atoms listed in the reverse order is drawn against the number with the atoms as listed, on logarithmic axes. A point off the diagonal is a molecule/start pair whose optimization depends on the atom order: 17 of 102 with the current master, 5 of 102 with the α fix (cp2k/cp2k#6751). This set was not rerun; see the CP2K versions below.

| Set | Runs per version | Force evaluations, current master | Force evaluations, PR | Runs with more than 2 steps in a row without a new lowest energy, current master → PR | Largest difference of the final energies [meV] |
|---|---|---|---|---|---|
| `cell_opt` | 31 | 597 | 409 | 2 → 3 | 0.123 |
| `cell_opt_sheared` | 12 | 546 | 286 | 0 → 1 | 0.128 |
| `skala_start_cells` | 5 | 98 | 49 | 0 → 0 | 0.040 |
| `cell_opt_pbe_without_d3` | 7 | 162 | 82 | 0 → 0 | 0.099 |
| `geo_opt_molecules` | 204 | 2467 | 2520 | | 2.5 |

In the row `geo_opt_molecules` the column "PR" is the α fix of cp2k/cp2k#6751. The rows `cell_opt` and `cell_opt_sheared` are runs of the updated PR (lowest Hessian eigenvalue 0.1, `USE_MODEL_HESSIAN T` in the inputs); the rows `skala_start_cells` and `cell_opt_pbe_without_d3` are runs of the earlier version of the PR (lowest Hessian eigenvalue 10⁻³); see the CP2K versions below.

All runs converge in both versions. Single steps go up in energy more often with the PR, while the cell optimizations need 695 instead of 1143 force evaluations in the sets `cell_opt` and `cell_opt_sheared` and half as many in the other two cell sets. The longest series of steps without a new lowest energy is 20, in the one run that needs more force evaluations with the PR (MoO₃ +). In the set `skala_start_cells` the energy falls in every step with the current master, and with the PR single steps rise by 51 to 399 meV per cell in 4 of 5 runs. `BFGS` without line search has no step rejection in either version. In the set `cell_opt_pbe_without_d3` (PBE without dispersion correction, layers starting far too close) the largest rise of the energy in one step above the lowest energy reached before is 20.0 meV per formula unit with the PR (SnSe₂); with the current master no step rises above the lowest energy reached before; all 14 runs converge.

Example for the start Hessian of `CELL_OPT`: h-BN, PBE-D3(BJ), started with the stacking axis compressed by 4 % (c = 6.335 Å; converged c = 6.599 Å). Lattice constant c and energy relative to the final energy of the same run for every force evaluation; the last row of each run is the energy CP2K evaluates once more at the converged point.

| evaluation | c [Å], current master | E [meV], current master | c [Å], PR | E [meV], PR |
|---|---|---|---|---|
| 1 | 6.335 | 6.360 | 6.335 | 6.360 |
| 2 | 6.336 | 6.330 | 6.341 | 6.077 |
| 3 | 6.339 | 6.187 | 6.367 | 4.801 |
| 4 | 6.352 | 5.513 | 6.484 | 1.085 |
| 5 | 6.418 | 3.033 | 6.578 | 0.023 |
| 6 | 6.534 | 0.819 | 6.597 | −0.008 |
| 7 | 6.579 | 0.283 | 6.599 | −0.002 |
| 8 | 6.606 | 0.030 | 6.599 | −0.002 |
| 9 | 6.605 | 0.001 | 6.599 | −0.002 |
| 10 | 6.600 | −0.003 | 6.599 | 0.000 |
| 11 | 6.599 | −0.003 | | |
| 12 | 6.599 | −0.003 | | |
| 13 | 6.599 | 0.000 | | |

Example for the α table: `GEO_OPT` of H₂O (PBE, DZVP-MOLOPT-SR-GTH) from the randomly displaced geometry, with the atoms listed as O H H and as H H O at the same coordinates. E − E_min is the final energy relative to the lowest final energy of the four runs.

| | O H H: force evaluations | O H H: E − E_min [meV] | H H O: force evaluations | H H O: E − E_min [meV] |
|---|---|---|---|---|
| current master | 12 | 2.523 | 20 | 0.000 |
| α fix (cp2k/cp2k#6751) | 20 | 0.000 | 20 | 0.000 |

With the current master the order O H H stops, converged by the criteria, 2.5 meV above the minimum that the order H H O reaches; with the α fix both orders take the identical path. The 5 pairs that depend on the atom order in both versions are BF₃ (displaced), ClF₃ (G2), H₂CO (G2), H₂O (G2) and SO₂ (displaced). In these 5 pairs the energies of the two atom orders differ already at the first or second force evaluation by 3·10⁻¹³ to 10⁻⁹ Ha, identically with the current master and with the α fix: round-off from the different summation order, which grows over the optimization, not the start Hessian.

## 239 crystals (set `cell_opt_239_crystals`)

This set answers the question whether the result of the 16 crystals above holds for many different crystals. `figures/fig_239_crystals.png` (and `.pdf`) shows the result.

![Force evaluations and runs with rising energy for 239 crystals](figures/fig_239_crystals.png)

- Panel (a): force evaluations with the PR against force evaluations with the current CP2K master, on logarithmic axes, one point for each of the 471 start cells where both converge. Points below the dashed diagonal need fewer force evaluations with the PR.
- Panel (b): total force evaluations of the four start Hessians over the 469 start cells where all four converge.
- Panel (c): number of runs whose energy rises at some step more than 10 meV per cell above the energy of the start cell, same four start Hessians and same 469 start cells.
- Panels (d)-(f): the same for the 8 layered crystals of the set (MoS₂, WS₂, MoSe₂, WSe₂, TiS₂, CdI₂, graphite, h-BN), 16 start cells, all converged with all four start Hessians. With the PR the force evaluations go from 841 to 488 (−42 %, fewer in 14 of 16 start cells), about the same reduction as for all crystals; the energy rises more than 10 meV per cell above the start energy in 8 of 16 runs with the PR and in none with the current CP2K master.

**Crystals and start cells.** 239 crystals in their experimental structures (lattice constants from standard tables, see `scripts/cell_opt_239_crystals/real_crystals.py`) of 30 structure types; the full list is at the end of this section. Every crystal has two start cells (478 in total): the experimental cell with a random symmetric strain, whose diagonal elements are −3 % ± 1 % (`compressed`) or +3 % ± 1 % (`expanded`) and whose off-diagonal elements are within ± 2 %, and every atom displaced by 0.05 Å in a random direction (fixed seeds). No symmetry is used.

**The four start Hessians** (folder names):

- `unit`: `USE_MODEL_HESSIAN F`, the unit start Hessian. This takes the same code path as the current CP2K master.
- `e1`: `USE_MODEL_HESSIAN T`, eigenvalues of the model Hessian below 0.1 Ha/bohr² raised to 0.1. This is cp2k/cp2k#6748.
- `e2`: as `e1` with 10⁻² Ha/bohr².
- `e3`: as `e1` with 10⁻³ Ha/bohr².

**Method.** PBE-D3(BJ), DZVP-MOLOPT-PBE-GTH basis sets (`BASIS_MOLOPT_UZH`) with GTH-PBE pseudopotentials, plane-wave cutoff 800 Ry with `REL_CUTOFF` 60, Monkhorst-Pack k mesh with N_i = ceil(20 Å / |a_i|) points along lattice vector a_i (for example 5x5x7 for rutile SnO₂), Fermi-Dirac smearing at 1000 K for all crystals, Broyden mixing, no spin polarisation (so FeO, MnO, MnS, MnF₂ and the other magnetic crystals are computed non-magnetic), `STRESS_TENSOR ANALYTICAL`, `CELL_OPT` with `BFGS`, `MAX_FORCE` 10⁻⁴ Ha/bohr, `RMS_FORCE` 5·10⁻⁵ Ha/bohr, `PRESSURE_TOLERANCE` 10 bar, `MAX_ITER` 200.

**CP2K version.** All four settings use cp2k/cp2k#6748 at commit 8d69208cbc (the later commit 942c6ad56e of the PR only updates reference values of regtests). `e2` and `e3` are test builds of this commit in which the one number 0.1 is replaced by 10⁻² and 10⁻³.

**Example.** Rutile SnO₂, compressed start cell, k mesh 5x5x7:

| | Force evaluations | Final energy relative to the start cell [meV per cell] |
|---|---|---|
| current CP2K master (`unit`) | 52 | −1051.43 |
| PR (`e1`) | 31 | −1051.39 |

**PR compared with the current CP2K master** (471 of 478 start cells where both converge):

- Force evaluations: 20394 with the current master, 12143 with the PR (−40 %). The PR needs fewer in 447 start cells, the same number in 4 and more in 20; the largest increases are MnF₂ compressed (69 → 187) and Ba compressed (26 → 47).
- Final energies: within 1 meV per cell in 446 start cells; with the PR higher by more than 1 meV in 11 and lower in 14. The largest differences are MnS compressed (+234 meV), FeO compressed (+66 meV), Mg compressed (−41 meV) and BiF₃ expanded (+35 meV). MnS and FeO are transition-metal compounds computed without spin polarisation, which have several minima.

**All four start Hessians** (469 start cells where all four converge):

| Start Hessian | Force evaluations | Runs rising more than 10 meV per cell above the start energy |
|---|---|---|
| unit (current CP2K master) | 20175 | 15 |
| model, lowest eigenvalue 10⁻³ Ha/bohr² | 11361 | 238 |
| model, lowest eigenvalue 10⁻² Ha/bohr² | 10372 | 160 |
| model, lowest eigenvalue 0.1 Ha/bohr² (PR) | 11957 | 35 |

The bound 10⁻² needs 13 % fewer force evaluations than 0.1, but 4.6 times more runs rise in energy (160 compared with 35), and the final energy differs from the unit start Hessian by more than 10 meV per cell in 15 start cells (8 with 0.1). This is why the PR keeps 0.1. With the PR, 35 runs rise more than 10 meV above the start energy, compared with 15 runs of the current master; `BFGS` without line search rejects no step in either version.

**Convergence.** 477 of the 478 start cells finished with all four settings; of these, 472 converge within 200 steps with `unit`, 473 with `e1`, 474 with `e2` and 474 with `e3`. Not converged: Mg₂Si (both start cells: `unit`; compressed also `e2`, `e3`; expanded also `e1`, `e2`), Mg₂Sn (compressed: `unit`, `e3`; expanded: `e1`, `e2`), CoF₂ expanded (`unit`, `e1`), PbF₂ compressed (`unit`), MgH₂ compressed (`e1`), NaBr expanded (`e3`). The one start cell that did not finish is Ne compressed with `e3`: CP2K aborted at force evaluation 61 after the cell had become strongly distorted (`unit` and `e1` converge for this start cell, `e2` does not within 200 steps).

**Files.**

- `calculations/cell_opt_239_crystals/<crystal>/{compressed,expanded}/{unit,e1,e2,e3}/`: `run.inp` (CP2K input) and `run_filtered.out` (the lines of the CP2K output that the analysis reads: total energies, cell vectors, convergence lines). The folders of five crystals carry the structure in the name: `TiO2-rutile`, `TiO2-anatase`, `SiO2-stishovite`, `BN-wurtzite`, `Al2O3-corundum`.
- `summary_cell_opt_239_crystals.csv`: one row for each run with the number of force evaluations (`n`), whether it converged (`conv`), the final energy in Ha (`E_final`), and the energy after the first step (`dE_first`), the highest energy (`dE_max`) and the final energy (`dE_final`) in meV per cell relative to the energy of the start cell.
- `summary_cell_opt_239_crystals.txt`: the totals printed by the collect script, also for each structure type.
- `scripts/cell_opt_239_crystals/`: `real_crystals.py` (table of the crystals), `make_crystal_cellopt_inputs.py` (writes the inputs), `farm.sbatch` (runs 16 calculations with 8 MPI ranks each on one node), `collect_239_crystals.py` (writes the summary), `plot_239_crystals.py` (draws the figure).

**How to rerun** (from the top folder of the repository):

- Inputs: `python3 scripts/cell_opt_239_crystals/make_crystal_cellopt_inputs.py`
- One calculation: `cp2k.psmp -i run.inp -o run.out` in the folder of the run, with a build of cp2k/cp2k#6748; the inputs need `BASIS_MOLOPT_UZH`, `POTENTIAL_UZH` and `dftd3.dat`, all distributed with CP2K. Many calculations: `farm.sbatch` with `LIST` set to a file with one line "<run folder> <folder of the CP2K build>" for each run.
- Summary: `python3 scripts/cell_opt_239_crystals/collect_239_crystals.py > summary_cell_opt_239_crystals.txt` (reads `run_filtered.out`).
- Figure: `python3 scripts/cell_opt_239_crystals/plot_239_crystals.py summary_cell_opt_239_crystals.csv figures/fig_239_crystals.png`

**The 239 crystals by structure type.**

- **rocksalt** (61): LiH, NaH, LiF, LiCl, LiBr, LiI, NaF, NaCl, NaBr, NaI, KF, KCl, KBr, KI, RbF, RbCl, RbBr, RbI, CsF, MgO, CaO, SrO, BaO, MgS, CaS, SrS, BaS, CaSe, SrSe, BaSe, CaTe, SrTe, BaTe, MnO, FeO, CoO, NiO, CdO, MnS, TiC, TiN, VC, VN, CrN, ZrC, ZrN, NbC, NbN, HfC, HfN, TaC, ScN, YN, PbS, PbSe, PbTe, SnTe, AgF, AgCl, AgBr, PdH
- **zincblende** (27): BN, BP, BAs, SiC, AlP, AlAs, AlSb, GaP, GaAs, GaSb, InP, InAs, InSb, ZnS, ZnSe, ZnTe, CdTe, HgS, HgSe, HgTe, CuCl, CuBr, CuI, AgI, BeS, BeSe, BeTe
- **fluorite** (22): CaF₂, SrF₂, BaF₂, CdF₂, PbF₂, Li₂O, Na₂O, K₂O, Rb₂O, Li₂S, Na₂S, K₂S, Mg₂Si, Mg₂Ge, Mg₂Sn, Be₂C, AuAl₂, AuGa₂, AuIn₂, CoSi₂, NiSi₂, TiH₂
- **rutile** (19): TiO₂, SnO₂, GeO₂, PbO₂, RuO₂, IrO₂, OsO₂, RhO₂, CrO₂, VO₂, MnO₂, MgF₂, MnF₂, FeF₂, CoF₂, NiF₂, ZnF₂, MgH₂, SiO₂ (stishovite)
- **hcp** (16): He, Be, Mg, Sc, Ti, Co, Zn, Y, Zr, Tc, Ru, Cd, Hf, Re, Os, Tl
- **fcc** (16): Ne, Ar, Kr, Xe, Ca, Sr, Ni, Cu, Rh, Pd, Ag, Ir, Pt, Au, Al, Pb
- **bcc** (13): Li, Na, K, Rb, Cs, Ba, V, Cr, Fe, Nb, Mo, Ta, W
- **perovskite** (10): SrTiO₃, BaTiO₃, KTaO₃, BaZrO₃, KMgF₃, KZnF₃, KNiF₃, KMnF₃, KCoF₃, RbCaF₃
- **CsCl** (9): CsCl, CsBr, CsI, TlCl, TlBr, NiAl, FeAl, CoAl, CuZn
- **wurtzite** (8): ZnO, BeO, AlN, GaN, InN, CdS, CdSe, BN
- **A15** (5): Nb₃Sn, V₃Si, Cr₃Si, Mo₃Si, Nb₃Al
- **diamond** (4): C, Si, Ge, Sn
- **2H-MoS₂** (4): MoS₂, WS₂, MoSe₂, WSe₂
- **A7** (3): As, Sb, Bi
- **A8** (2): Se, Te
- **cuprite** (2): Cu₂O, Ag₂O
- **Cu₃Au** (2): Cu₃Au, Ni₃Al
- **pyrite** (2): FeS₂, RuS₂
- **CdI₂** (2): TiS₂, CdI₂
- **PdO** (2): PdO, PtO
- **bct** (1): In
- **graphite** (1): graphite
- **sc** (1): Po
- **BiF₃** (1): BiF₃
- **ReO₃** (1): ReO₃
- **h-BN** (1): h-BN
- **WC** (1): WC
- **anatase** (1): TiO₂
- **corundum** (1): Al₂O₃
- **XeF₂** (1): XeF₂

## What was tested

Every start structure is optimized twice, with the current master (`master`) and with the PR (`pr`). The inputs are identical except that the `pr` inputs of the sets `cell_opt` and `cell_opt_sheared` set `USE_MODEL_HESSIAN T`. For the cell sets the PR is cp2k/cp2k#6748, for the molecules it is the α fix, now cp2k/cp2k#6751.

- `cell_opt`, 31 runs: ten layered crystals (h-BN, MoS₂, WSe₂, GaSe, Mg(OH)₂, PbO, Bi₂Se₃, Bi₂Te₃, black P, MoO₃), each started with the stacking axis compressed by 4 % (`*_compressed`) and expanded by 4 % (`*_expanded`), MoO₃ also from its experimental cell (`MoO3exp_start`); five cubic crystals (Si, diamond, NaCl, KTaO₃, Ne) with the lattice constant scaled by −2 % and +2 %.
- `cell_opt_sheared`, 12 runs: six three-dimensionally bonded crystals (Si, diamond, α-quartz, rutile TiO₂, wurtzite ZnO, urea) in their experimental structures, strained by x → (1 ± ε) x with 1-2 % normal and 1-1.5 % shear components in ε at fixed fractional coordinates (`*_sheared_plus`, `*_sheared_minus`).
- `skala_start_cells`, 5 runs: SnSe₂, SnS₂, PtS₂, ZrSe₂ and PbO (litharge), started from the start cells of RPA cell optimizations of these layered crystals.
- `cell_opt_pbe_without_d3`, 7 runs: SnSe₂, SnS₂, PtS₂, ZrSe₂, PbO (litharge), GaSe and WS₂ from their experimental cells with PBE without dispersion correction, so that the layers start far too close and the optimization has to expand the stacking axis a lot. The summary table also gives the largest rise of the energy in one step above the lowest energy reached before, in meV per formula unit.
- `cell_opt_239_crystals`, 1912 runs: 239 experimental crystals of 30 structure types, each from a compressed and an expanded start cell with random shear and randomly displaced atoms, each with four start Hessians (unit, model Hessian with lowest eigenvalue 0.1, 10⁻² and 10⁻³ Ha/bohr²). This set has its own method, CP2K version and folder layout; see the section "239 crystals" above.
- `geo_opt_molecules`, 204 runs: 51 molecules (G2 molecules without unpaired electrons, with H, B-F and Al-Cl, plus HSSH, PCl₃, SiH₃Cl and P₄), each from the G2 geometry (`g2`) and from that geometry with every atom displaced randomly (σ = 0.1 Å, fixed seed; `rattled`), each with the atoms as listed (`fwd`) and in the reverse order (`rev`) at the same coordinates.

Method of the cell sets: PBE-D3(BJ) (PBE without dispersion correction in `cell_opt_pbe_without_d3`), TZV2P-MOLOPT-PBE-GTH basis sets with GTH-PBE pseudopotentials, plane-wave cutoff 1000 Ry with `REL_CUTOFF` 60, Monkhorst-Pack k meshes, Fermi-Dirac smearing at 300 K for Bi₂Se₃, Bi₂Te₃ and the set `skala_start_cells`, `STRESS_TENSOR ANALYTICAL`, `KEEP_SPACE_GROUP T`, `CELL_OPT` with the default optimizer `BFGS`, `MAX_FORCE` 10⁻⁴ Ha/bohr, `RMS_FORCE` 5·10⁻⁵ Ha/bohr, `PRESSURE_TOLERANCE` 10 bar, `MAX_ITER` 100. Method of the molecules: PBE, DZVP-MOLOPT-SR-GTH basis sets with GTH-PBE pseudopotentials, cutoff 500 Ry, cubic box of at least 14 Å, `GEO_OPT` with `BFGS` and the default convergence criteria.

CP2K versions: the `master` runs of all cell sets use the current CP2K master at commit c3cad9147c. This commit contains cp2k/cp2k#6753, which converts the atomic forces of `CELL_OPT` to the reference cell with the chain rule, so both versions of the cell sets include that change. The `pr` runs of the sets `cell_opt` and `cell_opt_sheared` use the updated cp2k/cp2k#6748, rebased onto the current CP2K master at commit b97038e937 (which also contains cp2k/cp2k#6751), with the lowest Hessian eigenvalue 0.1 Ha/bohr². Their inputs contain `&BFGS USE_MODEL_HESSIAN T &END BFGS` inside `&CELL_OPT`, because the final PR keeps `F` as default; the outputs were computed with a build of the updated PR in which `T` was still the default for `CELL_OPT`, which runs the same code as the final PR with `T` set in the input. The `pr` runs of the sets `skala_start_cells` and `cell_opt_pbe_without_d3` were not rerun: they use the earlier version of cp2k/cp2k#6748 rebased onto c3cad9147c, in which the lowest Hessian eigenvalue was 10⁻³ Ha/bohr² and the model Hessian was the default. The molecule set belongs to the α fix (cp2k/cp2k#6751) and was not rerun: it was computed with the current master at commit 2bb242e7d1 and with the branch of the α fix.

The number of force evaluations is the number of total-energy lines (`ENERGY|`) in the output; in both versions this includes the evaluation at the converged point at the end of the optimization.

## Folder layout

- `calculations/<set>/<case>/{master,pr}/`: `run.inp` (CP2K input) and `run.out.gz` (output); for the molecules `<case>` is `<molecule>/<start>_<order>`.
- `summary_<set>.csv`: one row for each test case with the force evaluations of the current master and of the PR, whether both converged, the final energies in Ha, their difference (PR minus current master) in meV, and the longest series of optimization steps without a new lowest energy.
- `evidence_tables.md`: the two example tables above as printed by `scripts/evidence_tables.py`.
- `figures/fig_evaluations.pdf`: the figure.
- `figures/fig_energy_vs_step.pdf` (and `.png`): energy per force evaluation (logarithmic axis) of h-BN and MoS₂ (compressed start cells), current CP2K master vs the PR, drawn by `scripts/plot_energy_vs_step.py` from `calculations/cell_opt/<case>/{master,pr}/run.out.gz`.
- `scripts/`: `make_testbed.py`, `make_testbed_sheared.py`, `make_skala_pbed3.py`, `make_pbe_without_d3.py` and `make_molecule_inputs.py` write the inputs (templates in `input_templates/` and `template.inp`), `collect_benchmark.py` writes the summary tables, `evidence_tables.py` prints the two example tables, `plot_benchmark.py` draws the figure.

## How to reproduce

- One calculation: build CP2K with spglib at the commits named above and at the branch of the PR, then run `cp2k.psmp -i run.inp -o run.out` in the folder of the run. The cell inputs need the files `BASIS_MOLOPT_UZH`, `POTENTIAL_UZH` and `dftd3.dat`, the molecule inputs `BASIS_MOLOPT` and `GTH_POTENTIALS`, all distributed with CP2K.
- Summary tables: `python3 collect_benchmark.py <calculations folder> <output folder>`. The outputs are gzipped and the script reads `run.out.gz` directly.
- Example tables: `python3 evidence_tables.py <calculations folder>`.
- Figure: `python3 plot_benchmark.py <folder with summary_*.csv> <figure.pdf>` (Python with numpy and matplotlib).
- Inputs of the cell sets: `python make_testbed.py <outdir> <setting>...`, `python make_testbed_sheared.py <outdir> <setting>...` `python make_skala_pbed3.py <outdir> <variant>...` and `python make_pbe_without_d3.py <outdir> <variant>...`; the setting `bfgs` is the default optimizer used here.
- Inputs of the molecules: `python3 make_molecule_inputs.py` in the folder that is to hold the inputs (needs ASE for the G2 geometries).

## Model Hessians of Swart and Bickelhaupt and of Wang et al. (same 239 crystals)

Proposed in the review of cp2k/cp2k#6748. The same 478 start cells as above, with two further model Hessians in place of the one of Lindh, each with the same lower eigenvalue bound 0.1 Ha/bohr² as the PR. `figures/fig_swart_wang.png` (and `.pdf`) shows the result.

![Force evaluations and runs with rising energy for the model Hessians of Swart-Bickelhaupt, Wang et al. and Lindh](figures/fig_swart_wang.png)

(a) Force evaluations with the two model Hessians against the unit start Hessian of the current CP2K master, one point for each start cell where both converge. (b) Total force evaluations and (c) number of optimizations whose energy rises more than 10 meV per cell above the start energy, over the 470 start cells where all four settings converge.

**The two model Hessians** (test patch on the PR, not part of it): ρ_AB = exp(1 − r_AB/(r_A + r_B)) with covalent radii r_A of Pyykkö and Atsumi (Chem. Eur. J. 15, 186 (2009), metals −10 %, the table `setrcov` in CP2K), bond spring 0.35 ρ_AB^3, angle spring k (ρ_AB ρ_BC (0.12 + 0.88 sin θ))^2.

- Swart and Bickelhaupt, Int. J. Quantum Chem. 106, 2536 (2006), with the constants as given by Wang et al.: bonds only for ρ_AB ≥ 0.3, k = 0.15.
- Wang, Luo, Wang, Liu, J. Chem. Theory Comput. 21, 10893 (2025) (arXiv:2508.07544, Appendix B): all atom pairs are bonds, angles for ρ_AB ρ_BC ≥ 0.09, k = 0.075, angles near 0° scaled down and near-linear angles with a second bending direction as described there.

**Files.**

- `calculations/cell_opt_239_crystals/<crystal>/{compressed,expanded}/{swart,wang}/`: `run.inp` and `run_filtered.out` as above (the inputs are those of `e1`).
- `summary_cell_opt_swart_wang.csv`: one row for each run, columns as in `summary_cell_opt_239_crystals.csv`.
- `scripts/cell_opt_swart_wang/`: `swart_wang_patch.py` (applies the model to `src/motion/bfgs_optimizer.F` of the PR, `S` or `W`), `patch_swart.diff` and `patch_wang.diff` (the resulting changes), `plot_swart_wang.py` (draws the figure and prints the totals: `python3 scripts/cell_opt_swart_wang/plot_swart_wang.py`).
