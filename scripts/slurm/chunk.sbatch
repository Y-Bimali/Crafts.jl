#!/bin/bash
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
### Runs the .jl file given, from Crafts.jl/scripts, for one task of an array, with the task's number as its
### one argument, the chunk to run. Needs CRAFTS_DIR, and what the file reads, in the environment it is
### submitted from, which sbatch passes on. As
###     sbatch --array=1-100 Crafts.jl/scripts/slurm/chunk.sbatch run/F_search.jl
### The last line of its log, "done: exit N", is how the task itself ended, whatever Slurm records, see status.sh.

# Compile for every kind of CPU of the cluster's nodes, not only this one's, see README.md.
export JULIA_CPU_TARGET="generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1);x86-64-v4,-rdrnd,base(1)"
cd "$CRAFTS_DIR/scripts" || { echo "done: exit 1, no folder $CRAFTS_DIR/scripts"; exit 1; }
echo "$(date) on $(hostname): $(julia --version), Crafts.jl $(git rev-parse --short HEAD 2>/dev/null)"
julia --project -t "$SLURM_CPUS_PER_TASK" "$1" "$SLURM_ARRAY_TASK_ID"
status=$?
echo "done: exit $status"
exit $status
