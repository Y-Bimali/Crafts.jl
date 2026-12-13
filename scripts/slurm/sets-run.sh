#!/bin/bash
### Submits a run of sets of polyominoes, as run.sh does a class's run, which see: the full search of each
### set, one per task of the array. Its A is the file of run/sets/ given, which picks the sets and writes the
### file the tasks read, see `write_sets` in lib/classes/sets.jl, and also compiles the code before they
### start; the run's NAME is that file's name, and NF, the number of sets, the second argument. On the login
### node, as for the quads:
###     bash Crafts-sets/scripts/slurm/sets-run.sh run/sets/quads-c1loops-le6.jl 38
### with CPUS, MEM and TIME, each task's, set before it to change them. It runs from a checkout of its own,
### CRAFTS_DIR, so that pulling into ~/Crafts.jl during a run, whose tasks start over days, changes nothing.
### Make it once, without compiling, which A does for the cluster's CPUs:
###     git -C ~/Crafts.jl fetch && git -C ~/Crafts.jl worktree add --detach ~/Crafts-sets origin/bindingruledesign
###     cd ~/Crafts-sets/scripts && JULIA_PKG_PRECOMPILE_AUTO=0 julia --project -e 'using Pkg; Pkg.instantiate()'
### and update it, between runs, with: git -C ~/Crafts.jl fetch && git -C ~/Crafts-sets checkout --detach origin/bindingruledesign
set -e
[ $# -eq 2 ] || { echo "usage: bash sets-run.sh run/sets/<name>.jl <number of sets>"; exit 1; }

# --- Settings
export CRAFTS_DIR=$HOME/Crafts-sets
export CRAFTS_DATA=$HOME/crafts-runs/sets            # the merged file goes in search-trees/polyominoes
export NAME=$(basename "$1" .jl)                     # the run's own folder is $CRAFTS_DATA/work/$NAME
export NF=$2                                         # chunks: one per set
# The searches to lift statuses from, each optional: the singles' results folder; the pairs', each pair from
# the first folder with it; the triples' set files, each triple from the first file with it.
export SINGLES=$HOME/crafts-runs/singles-ext
export PAIRS=$HOME/crafts-runs/pairs-greed5-keep-8k:$HOME/crafts-runs/pairs-nogreed-8k:$HOME/crafts-runs/pairs-ws-8k
export TRIPLES=$HOME/crafts-runs/triples-pilot/search-trees/polyominoes/triples-c1loops-le6.jld2
CPUS=${CPUS:-16} MEM=${MEM:-64G} TIME=${TIME:-1-00:00:00}   # each task's

[ -f "$CRAFTS_DIR/scripts/$1" ] || { echo "no file $CRAFTS_DIR/scripts/$1"; exit 1; }
for d in "$SINGLES" ${PAIRS//:/ }; do
    [ -z "$d" ] || [ -d "$d" ] || { echo "no folder $d"; exit 1; }
done
for f in ${TRIPLES//:/ }; do
    [ -f "$f" ] || { echo "no file $f"; exit 1; }
done

# --- Jobs, as in run.sh: to resume, comment out the lines of the stages done, and give F the chunks to rerun.
work=$CRAFTS_DATA/work/$NAME
mkdir -p "$work/logs"
cd "$CRAFTS_DIR/scripts"
one() { sbatch --parsable --job-name="$NAME.$1" --output="$work/logs/%x-%j.log" "${@:2}"; }
arr() { sbatch --parsable --job-name="$NAME.$1" --output="$work/logs/%x-%A_%a.log" "${@:2}"; }
last=""
after() { echo ${last:+--dependency=afterany:$last}; }

A=$(one A $(after) slurm/one.sbatch "$1" run/E_chunk.jl); last=$A
F=$(arr F $(after) --array=1-$NF -c$CPUS --mem=$MEM -t$TIME slurm/chunk.sbatch run/F_search.jl); last=$F
G=$(one G $(after) slurm/one.sbatch run/G_merge.jl); last=$G

echo "$A $F $G" >> "$work/jobs.txt"
sbatch --parsable --job-name="$NAME.status" $(after) -c1 --mem=1G -t0:10:00 --output="$work/status.txt" \
    slurm/status.sh "$work" > /dev/null
echo "Submitted A $A, F $F, G $G. Logs in $work/logs; once G ends, $work/status.txt"
