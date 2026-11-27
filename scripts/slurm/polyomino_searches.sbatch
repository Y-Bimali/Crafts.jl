#!/bin/bash -l
# Runs scripts/run/polyomino_searches.jl as a Slurm job: one node, one Julia process, a search per thread.
#
# Submit from the Crafts.jl folder, naming the folder this run's results go to:
#     CRAFTS_DATA=$HOME/crafts-runs/singles-8k sbatch scripts/slurm/polyomino_searches.sbatch maxpolys=8000 4 5 6 7 8
# The arguments after the script are the driver's: name=value settings, then the classes, in order. Submitting
# the same command again resumes: the searches already saved are skipped.
#
# Half an hour before the time limit the job creates the STOP file, so that the searches under way finish
# and the class is saved. Create it yourself to stop early:
#     touch $CRAFTS_DATA/search-trees/polyominoes/STOP
# The class file is also saved every 5 minutes, so even a job killed outright loses little.
#
# Check the lines marked CHECK against your cluster's documentation before the first run. On nodes with two
# threads per core, Slurm usually counts each thread as a CPU: ask for all of a node's threads, as in
# --cpus-per-task=128 on 64 cores, and do not add --hint=nomultithread, which leaves half of them unused.
# Options given to sbatch override the #SBATCH lines below.

#SBATCH --job-name=crafts-polyominoes
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32          # CHECK: the threads, at most the cores of one node
#SBATCH --mem-per-cpu=2G            # CHECK: see `sacct` after a run for what was used
#SBATCH --time=24:00:00             # CHECK: at most the partition's limit, see `sinfo -s`
#SBATCH --signal=B:USR1@1800        # USR1 to this script 30 minutes before the time limit
#SBATCH --output=slurm-%x-%j.out    # the log, in the folder sbatch was run from

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f scripts/run/polyomino_searches.jl ] || { echo "Submit from the Crafts.jl folder."; exit 1; }
[ -n "${CRAFTS_DATA:-}" ] || { echo "Set CRAFTS_DATA to the folder for this run's results."; exit 1; }
export CRAFTS_DATA
# One Julia thread per CPU the job can use, which can be fewer than it reserved, as with
# --hint=nomultithread on nodes with two threads per core. nproc would count OMP_NUM_THREADS instead.
threads=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc)
# The searches are already one per thread; keep the linear algebra libraries from starting threads of their own.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

stopfile="$CRAFTS_DATA/search-trees/polyominoes/STOP"
mkdir -p "$(dirname "$stopfile")"
# A STOP file left from an earlier job would stop this one at once.
rm -f "$stopfile"

echo "Job $SLURM_JOB_ID on $(hostname), $threads threads ($SLURM_CPUS_PER_TASK CPUs reserved), started $(date)"
echo "Crafts.jl $(git rev-parse --short HEAD)$([ -n "$(git status --porcelain)" ] && echo ', with uncommitted changes')"
echo "$(julia --version); the Manifest wants $(grep -m1 julia_version scripts/Manifest.toml)"
echo "Arguments: $*"
echo "Results in $CRAFTS_DATA"

# Julia runs in the background so that this script can act on the signal while it runs.
julia --project=scripts -t "$threads" scripts/run/polyomino_searches.jl "$@" &
pid=$!
trap 'echo "$(date): time nearly up, creating $stopfile"; touch "$stopfile"' USR1
status=0
wait "$pid" || status=$?
# After the signal, `wait` returns at once, while Julia finishes the searches under way and saves.
while kill -0 "$pid" 2>/dev/null; do
    status=0
    wait "$pid" || status=$?
done
echo "Finished $(date), exit status $status"
exit "$status"
