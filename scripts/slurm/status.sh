#!/bin/bash
### How each job of a run ended, by Slurm's record (sacct) and by the job's own log, for the jobs in the
### run's jobs.txt. run.sh submits it to run after G, into status.txt; or at any time:
###     bash Crafts.jl/scripts/slurm/status.sh $CRAFTS_DATA/work/$NAME
### Prints:
###   1. per stage, how many jobs Slurm records in each state (COMPLETED, FAILED, TIMEOUT, ...);
###   2. each job Slurm records as FAILED, with the last line of its log;
###   3. each log whose last line is not "done: exit 0".
### A log's last line says:
###   "done: exit 0"  it ended well; if Slurm says FAILED, Slurm is wrong;
###   "done: exit N"  the script failed; the error is just above in the log;
###   anything else   Slurm stopped it, at its time or memory limit (see its state), or it is still running.
### A rerun task's log is new; the failed one's stays, and stays listed.
work=${1:?usage: status.sh WORK_FOLDER}
ids=$(tr -s ' \n' ',' < "$work/jobs.txt"); ids=${ids#,}; ids=${ids%,}
echo "== $(date): jobs $ids"
sacct -X -n -j "$ids" -o JobName%30,State%12 | sort | uniq -c
echo "== FAILED, with the log's last line"
sacct -X -n -j "$ids" -o JobID%20,State%12 | awk '$2 == "FAILED" {print $1}' | while read -r j; do
    echo "$j: $(tail -n 1 "$work"/logs/*-"$j".log 2>/dev/null)"
done
echo "== Logs not ending in \"done: exit 0\""
for f in "$work"/logs/*.log; do
    [ "$(tail -n 1 "$f")" = "done: exit 0" ] || echo "$(basename "$f"): $(tail -n 1 "$f")"
done
