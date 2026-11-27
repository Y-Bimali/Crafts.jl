#!/bin/bash -l
# Runs the regression test, scripts/test/runtests.jl, as a short Slurm job: a check that the environment
# works on the cluster's compute nodes and gives the same results as where the fixture was made.
#
# Submit from the Crafts.jl folder:
#     sbatch scripts/slurm/test.sbatch
# and read slurm-crafts-test-<job id>.out: it should end with every test passing.

#SBATCH --job-name=crafts-test
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --time=01:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f scripts/test/runtests.jl ] || { echo "Submit from the Crafts.jl folder."; exit 1; }
# One Julia thread per CPU the job can use, which can be fewer than it reserved, as with
# --hint=nomultithread on nodes with two threads per core. nproc would count OMP_NUM_THREADS instead.
threads=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

echo "Job $SLURM_JOB_ID on $(hostname), $threads threads ($SLURM_CPUS_PER_TASK CPUs reserved), started $(date)"
echo "Crafts.jl $(git rev-parse --short HEAD); $(julia --version); the Manifest wants $(grep -m1 julia_version scripts/Manifest.toml)"
julia --project=scripts -t "$threads" scripts/test/runtests.jl
