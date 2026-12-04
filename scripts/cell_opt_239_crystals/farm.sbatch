#!/bin/bash
#SBATCH -N 1
#SBATCH --ntasks-per-node=128
#SBATCH --exclusive
#SBATCH --mem=0
# CELL_OPT start-Hessian benchmark on the 239 experimental crystals; each line of $LIST = "<run folder> <runtime>"
# (runtime_e1 = cp2k/cp2k#6748 at 8d69208cbc, min_eig 0.1; runtime_e2/e3 = same with 1e-2/1e-3); NPAR 16 runs x 8 MPI ranks
P=/path/to/cp2k_build_of_pr6748
export TOP=$PWD/../..
module load DefaultModules toolchain/foss/2025b >/dev/null 2>&1
source $P/install/cp2k_env >/dev/null 2>&1
export CP2K_DATA_DIR=$P/data OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run_one() {
  cd "$TOP/$1" && [ ! -e run.out ] || return
  LD_LIBRARY_PATH="$TOP/$2:$LD_LIBRARY_PATH" srun --exact --mem-per-cpu=1875M -n 8 -c 1 --cpu-bind=cores \
    "$TOP/$2/cp2k.psmp" -i run.inp -o run.out
  echo "$(date +%T) done $1"
}
export -f run_one
xargs -P 16 -L 1 bash -c 'run_one "$0" "$1"' < "${LIST:?set LIST}"
