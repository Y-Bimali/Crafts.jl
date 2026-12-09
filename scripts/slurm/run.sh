#!/bin/bash
### Submits a run's stages as Slurm jobs, each waiting for the one before to end, and returns. Edit the
### settings, then, on the login node:
###     bash Crafts.jl/scripts/slurm/run.sh
### The stages, and how to check, resume and clean up a run, are in README.md beside this file.
set -e

# --- Settings
export CRAFTS_DIR=$HOME/Crafts.jl
export CRAFTS_DATA=$HOME/crafts-runs/pairs-ws-8k  # results folder: the merged class files go in search-trees/polyominoes
export NAME=pairs-6-7                             # the run's own folder is $CRAFTS_DATA/work/$NAME
export CLASS=6-7                                  # A reads this and the settings below; the later stages, A's file
export MAXSIZE=100 MAXPOLYS=8000 GREED=5 TIES=keep   # singles have run with GREED=nothing
export SINGLES=$HOME/crafts-runs/singles-ext      # the singles' searches the warm starts start from
export BUDGET=1000                                # each warm start's enumerations
export NW=1000 NF=600                             # chunks of the warm starts and of the full searches

# --- Jobs. Each line waits for the job of the line before to end, if that line ran: to resume a run, comment
# out the lines of the stages done, and give an array the chunks to rerun, as --array=12,45. Without warm
# starts, as for singles, comment out C and D and put E in A's job: one.sbatch run/A_singles.jl run/E_chunk.jl.
# %N after an array's range runs at most N of its tasks at once.
work=$CRAFTS_DATA/work/$NAME
mkdir -p "$work/logs"
cd "$CRAFTS_DIR/scripts"
one() { sbatch --parsable --job-name="$NAME.$1" --output="$work/logs/%x-%j.log" "${@:2}"; }
arr() { sbatch --parsable --job-name="$NAME.$1" --output="$work/logs/%x-%A_%a.log" "${@:2}"; }
last=""
after() { echo ${last:+--dependency=afterany:$last}; }

A=$(one A $(after) slurm/one.sbatch run/A_pairs.jl run/B_chunk.jl); last=$A
C=$(arr C $(after) --array=1-$NW%200 -c1 --mem=6G -t12:00:00 slurm/chunk.sbatch run/C_warmstart.jl); last=$C
D=$(one D $(after) slurm/one.sbatch run/D_merge.jl run/E_chunk.jl); last=$D
F=$(arr F $(after) --array=1-$NF%300 -c4 --mem=16G -t2-00:00:00 slurm/chunk.sbatch run/F_search.jl); last=$F
G=$(one G $(after) slurm/one.sbatch run/G_merge.jl); last=$G

echo "$A $C $D $F $G" >> "$work/jobs.txt"
sbatch --parsable --job-name="$NAME.status" $(after) -c1 --mem=1G -t0:10:00 --output="$work/status.txt" \
    slurm/status.sh "$work" > /dev/null
echo "Submitted A $A, C $C, D $D, F $F, G $G. Logs in $work/logs; once G ends, $work/status.txt"
