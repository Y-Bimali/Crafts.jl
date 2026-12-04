#!/bin/bash -l
# Runs scripts/run/polyomino_searches.jl as a Slurm array: task I runs chunk I of N of each class named, in
# a file of its own, each task a single process, by default of one thread, so that tasks share nothing but
# the results folder. See `chunk_family` in scripts/lib/runclasses.jl.
#
# Submit from the Crafts.jl folder, with N, the number of chunks, in CRAFTS_CHUNKS, and the array 1 to N:
#     CRAFTS_DATA=$HOME/crafts-runs/pairs-ws-8k CRAFTS_CHUNKS=64 sbatch --array=1-64%32 \
#         scripts/slurm/polyomino_chunks.sbatch maxsize=100 maxpolys=8000 warmstart=1000 parts=$HOME/crafts-runs/singles-ext 6-7
# %32 runs at most 32 tasks at once. The arguments after the script are the driver's, without chunk=, which
# the script adds. N is fixed for a class: resubmit tasks that stopped or failed with the same CRAFTS_CHUNKS,
# as in --array=3,17, and each resumes its chunk. Once every task is done, merge the chunks into the class
# files, with the same arguments and merge=N, on a login node or in a short job:
#     CRAFTS_DATA=... julia --project=scripts scripts/run/polyomino_searches.jl maxsize=100 ... merge=64 6-7
#
# A large warm-started class runs better as two arrays, one per phase, each merged before the next starts:
# the warm starts, which gain little from threads, on one thread per task, then the full searches of the
# pairs they missed, costliest first, on several threads per task, one search at a time, searches=1, each
# using all of them, which shortens the slowest searches. Each phase has its own N:
#     CRAFTS_CHUNKS=500 sbatch --array=1-500 scripts/slurm/polyomino_chunks.sbatch ... phase=warm 7-7
#     julia --project=scripts scripts/run/polyomino_searches.jl ... phase=warm merge=500 7-7
#     CRAFTS_CHUNKS=200 sbatch --array=1-200 --cpus-per-task=8 scripts/slurm/polyomino_chunks.sbatch ... phase=full searches=1 7-7
#     julia --project=scripts scripts/run/polyomino_searches.jl ... phase=full merge=200 7-7
# where ... stands for the same arguments each time, warmstart= and parts= among them.
#
# Memory: a task runs one search at a time, so it needs as much as its largest search, which every search's
# line in the log gives so far as "process peak". Set --mem from an earlier class's peaks.
#
# Before the first array after changing the code or the Manifest, precompile once on a login node, so that
# the tasks do not all precompile at once:
#     julia --project=scripts -e 'using Pkg; Pkg.precompile()'
#
# Half an hour before the time limit each task creates its own stop file, STOP-<job id>_<task id>, so that
# its search under way finishes and its chunk is saved; STOP stops every task, as for the single-job script.
# A search longer than that half hour is lost and runs again when the task is resubmitted.

#SBATCH --job-name=crafts-chunks
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1           # the threads of each task
#SBATCH --mem=8G                    # CHECK: per task, at least the largest search's peak
#SBATCH --time=3-00:00:00           # CHECK: at most the partition's limit, see `sinfo -s`
#SBATCH --signal=B:USR1@1800        # USR1 to this script 30 minutes before the time limit
#SBATCH --output=slurm-%x-%A_%a.out # the log of each task, in the folder sbatch was run from

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f scripts/run/polyomino_searches.jl ] || { echo "Submit from the Crafts.jl folder."; exit 1; }
[ -n "${CRAFTS_DATA:-}" ] || { echo "Set CRAFTS_DATA to the folder for this run's results."; exit 1; }
[ -n "${CRAFTS_CHUNKS:-}" ] || { echo "Set CRAFTS_CHUNKS to the number of chunks, N."; exit 1; }
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] || { echo "Submit as an array, --array=1-$CRAFTS_CHUNKS."; exit 1; }
chunk=$SLURM_ARRAY_TASK_ID
(( chunk >= 1 && chunk <= CRAFTS_CHUNKS )) || { echo "Task $chunk is not one of the $CRAFTS_CHUNKS chunks."; exit 1; }
export CRAFTS_DATA
source scripts/slurm/common.sh
threads=$(usable_cpus)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

stopall="$CRAFTS_DATA/search-trees/polyominoes/STOP"
mkdir -p "$(dirname "$stopall")"
[ -e "$stopall" ] && { echo "$stopall exists and would stop this task at once: remove it to run."; exit 1; }
stopfile="$stopall-${SLURM_ARRAY_JOB_ID}_$chunk"
export CRAFTS_STOP="$stopfile"

echo "Job ${SLURM_ARRAY_JOB_ID}_$chunk ($SLURM_JOB_ID) on $(hostname), $threads threads, started $(date)"
echo "Crafts.jl $(commit)"
echo "$(julia --version); the Manifest wants $(grep -m1 julia_version scripts/Manifest.toml)"
echo "Arguments: $* chunk=$chunk/$CRAFTS_CHUNKS"
echo "Results in $CRAFTS_DATA"

status=0
run_until_stopped "$stopfile" "$threads" "$@" "chunk=$chunk/$CRAFTS_CHUNKS" || status=$?
echo "Finished $(date), exit status $status"
exit "$status"
