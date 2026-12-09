#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=4:00:00
### Runs the .jl files given, from Crafts.jl/scripts, one after the other, each in a Julia of its own,
### stopping at the first that fails. Needs CRAFTS_DIR, and what the files read, in the environment it is
### submitted from, which sbatch passes on. As
###     CRAFTS_DIR=$HOME/Crafts.jl sbatch -c8 Crafts.jl/scripts/slurm/one.sbatch test/runtests.jl
### The last line of its log, "done: exit N", is how the job itself ended, whatever Slurm records, see status.sh.

# Compile for every kind of CPU of the cluster's nodes, not only this one's, see README.md.
export JULIA_CPU_TARGET="generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1);x86-64-v4,-rdrnd,base(1)"
cd "$CRAFTS_DIR/scripts" || { echo "done: exit 1, no folder $CRAFTS_DIR/scripts"; exit 1; }
echo "$(date) on $(hostname): $(julia --version), Crafts.jl $(git rev-parse --short HEAD 2>/dev/null)"
for f in "$@"; do
    echo "--- $f"
    julia --project -t "$SLURM_CPUS_PER_TASK" "$f" || { status=$?; echo "done: exit $status, in $f"; exit $status; }
done
echo "done: exit 0"
