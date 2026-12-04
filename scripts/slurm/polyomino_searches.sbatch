#!/bin/bash -l
# Runs scripts/run/polyomino_searches.jl as a Slurm job: one node, a search per thread.
#
# Submit from the Crafts.jl folder, naming the folder this run's results go to:
#     CRAFTS_DATA=$HOME/crafts-runs/singles-8k sbatch scripts/slurm/polyomino_searches.sbatch maxpolys=8000 4 5 6 7 8
# The arguments after the script are the driver's: name=value settings, then the classes, in order. Submitting
# the same command again resumes: the searches already saved are skipped. With many threads, add procs=N to
# split them among N Julia processes, about one per 16 threads, as in procs=8 on 128: in a single process,
# garbage collection stalls every thread at once, and on 128 threads kept them a quarter busy.
# Pairs warm started from a folder of singles' results, the full search only where the warm start misses:
#     CRAFTS_DATA=$HOME/crafts-runs/pairs-ws-8k sbatch scripts/slurm/polyomino_searches.sbatch \
#         maxsize=100 maxpolys=8000 warmstart=500 parts=$HOME/crafts-runs/singles-ext procs=2 4-7
#
# Half an hour before the time limit the job creates its own stop file, STOP-<job id>, so that the searches
# under way finish and the class is saved. Create it yourself to stop that job early, or STOP to stop every
# job using the folder, which a job then refuses to start under until it is removed:
#     touch $CRAFTS_DATA/search-trees/polyominoes/STOP-<job id>    # or .../STOP
# The class file is also saved every 5 minutes, so even a job killed outright loses little.
#
# Several jobs can share a results folder, each running other classes, sized to them with --cpus-per-task:
# a class takes at least as long as its slowest search, which a bigger job does not shorten much. Never run
# the same class in two jobs at once.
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
source scripts/slurm/common.sh
threads=$(usable_cpus)
# The searches are already one per thread; keep the linear algebra libraries from starting threads of their own.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

stopall="$CRAFTS_DATA/search-trees/polyominoes/STOP"
mkdir -p "$(dirname "$stopall")"
[ -e "$stopall" ] && { echo "$stopall exists and would stop this job at once: remove it to run."; exit 1; }
# This job's own stop file, which the driver checks besides STOP, see _stoprequested in lib/runclasses.jl.
stopfile="$stopall-$SLURM_JOB_ID"
export CRAFTS_STOP="$stopfile"

echo "Job $SLURM_JOB_ID on $(hostname), $threads threads ($SLURM_CPUS_PER_TASK CPUs reserved), started $(date)"
echo "Crafts.jl $(commit)"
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
rm -f "$stopfile"
echo "Finished $(date), exit status $status"
exit "$status"
