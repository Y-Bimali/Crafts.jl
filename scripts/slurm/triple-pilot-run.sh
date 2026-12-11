#!/bin/bash
### Submits the pilot of the triples, as run.sh does a class's run, which see: the full search of every set
### of three distinct polyominoes of up to MAXCELLS cells with no symmetry and a loop, one per task of the
### array, each taking statuses from the singles' and pairs' searches, see run/A_triples.jl. A, which selects
### the triples and writes the file the tasks read, also compiles the code before they start. On the login node:
###     bash Crafts-triples/scripts/slurm/triple-pilot-run.sh
### It runs from a checkout of its own, CRAFTS_DIR, so that runs going on in ~/Crafts.jl keep their code.
### Make it once, without compiling, which A does for the cluster's CPUs:
###     git -C ~/Crafts.jl fetch && git -C ~/Crafts.jl worktree add --detach ~/Crafts-triples origin/bindingruledesign
###     cd ~/Crafts-triples/scripts && JULIA_PKG_PRECOMPILE_AUTO=0 julia --project -e 'using Pkg; Pkg.instantiate()'
### and update it with: git -C ~/Crafts.jl fetch && git -C ~/Crafts-triples checkout --detach origin/bindingruledesign
set -e

# --- Settings
export CRAFTS_DIR=$HOME/Crafts-triples
export CRAFTS_DATA=$HOME/crafts-runs/triples-pilot   # the merged file goes in search-trees/polyominoes
export NAME=triples-le6                              # the run's own folder is $CRAFTS_DATA/work/$NAME
export MAXCELLS=6
export MAXSIZE=100 MAXPOLYS=8000 GREED=100 TIES=keep # greedmode :level, see TRIPLES_PARAMS
export SINGLES=$HOME/crafts-runs/singles-ext         # the singles' searches to lift from
# The pairs' searches to lift from, each pair from the first folder with it; a pair in none is not lifted from.
export PAIRS=$HOME/crafts-runs/pairs-greed5-keep-8k:$HOME/crafts-runs/pairs-nogreed-8k:$HOME/crafts-runs/pairs-ws-8k
export NF=28                                         # chunks: the number of triples, 28 for MAXCELLS=6, one each

for d in "$CRAFTS_DIR/scripts" "$SINGLES" ${PAIRS//:/ }; do
    [ -d "$d" ] || { echo "no folder $d"; exit 1; }
done

# --- Jobs, as in run.sh: to resume, comment out the lines of the stages done, and give F the chunks to rerun.
work=$CRAFTS_DATA/work/$NAME
mkdir -p "$work/logs"
cd "$CRAFTS_DIR/scripts"
one() { sbatch --parsable --job-name="$NAME.$1" --output="$work/logs/%x-%j.log" "${@:2}"; }
arr() { sbatch --parsable --job-name="$NAME.$1" --output="$work/logs/%x-%A_%a.log" "${@:2}"; }
last=""
after() { echo ${last:+--dependency=afterany:$last}; }

A=$(one A $(after) slurm/one.sbatch run/A_triples.jl run/E_chunk.jl); last=$A
F=$(arr F $(after) --array=1-$NF -c8 --mem=32G -t2-00:00:00 slurm/chunk.sbatch run/F_search.jl); last=$F
G=$(one G $(after) slurm/one.sbatch run/G_merge.jl); last=$G

echo "$A $F $G" >> "$work/jobs.txt"
sbatch --parsable --job-name="$NAME.status" $(after) -c1 --mem=1G -t0:10:00 --output="$work/status.txt" \
    slurm/status.sh "$work" > /dev/null
echo "Submitted A $A, F $F, G $G. Logs in $work/logs; once G ends, $work/status.txt"
