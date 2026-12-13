# Running on a Slurm cluster

A run searches one class, say the pairs of 6 and 7 cells, in stages, each a `.jl` file in `scripts/run`:

| Stage | Job | Makes, in `$CRAFTS_DATA/work/$NAME/` unless said |
|---|---|---|
| A `A_pairs.jl`, `A_singles.jl`, `sets/*.jl` | one job | `targets.jld2`, the searches to run; `search-trees/polyominoes/polyominoes.jld2` |
| B `B_chunk.jl` | in A's job | `chunks-warm.jld2`, the searches dealt into NW chunks |
| C `C_warmstart.jl` | array of NW | `warm/NNNN.jld2`, a chunk's warm starts |
| D `D_merge.jl` | one job | `search-trees/polyominoes/pairs-6-7-warmstart.jld2`; `targets.jld2` narrowed to the misses |
| E `E_chunk.jl` | in D's job | `chunks-full.jld2`, the full searches dealt into NF chunks, costliest first |
| F `F_search.jl` | array of NF | `full/NNNN.jld2`, a chunk's full searches |
| G `G_merge.jl` | one job | `search-trees/polyominoes/pairs-6-7.jld2` |

Without warm starts, as for singles, a run is A, E, F and G. What each stage does is in `lib/stages.jl`.

| File here | |
|---|---|
| `run.sh` | the settings of a run, and the `sbatch` line of each stage; run on the login node |
| `sets-run.sh` | the same for a run of sets of polyominoes, its A given, one set per task |
| `one.sbatch` | runs `.jl` files one after the other in one job (A+B, D+E, G, the tests) |
| `chunk.sbatch` | runs a stage's `.jl` file for one task of an array (C, F) |
| `status.sh` | the run's jobs as Slurm records them, beside how each job ended by its own log |

## Setting up, once

On the login node, from your home folder, as every command here is, with Julia as `scripts/Manifest.toml`
wants it (`julia_version`). Run from inside `Crafts.jl`, the paths point one folder too deep, and Julia
makes an empty environment in `Crafts.jl/Crafts.jl` rather than install the real one:

```
git clone ... Crafts.jl          # or, once cloned: git -C Crafts.jl pull
echo 'export JULIA_CPU_TARGET="generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1);x86-64-v4,-rdrnd,base(1)"' >> ~/.bashrc
rm -rf ~/.julia/compiled/v1.13   # once: caches compiled for one CPU only, see below
JULIA_PKG_PRECOMPILE_AUTO=0 julia --project=Crafts.jl/scripts -e 'using Pkg; Pkg.instantiate()'
```

The last line only downloads; nothing is compiled on the login node. The first job to load the packages,
A or the tests, compiles them, for every kind of CPU, which takes a while once. The tests, from your home
folder, with the log in it as `slurm-<job id>.out`:

```
CRAFTS_DIR=$HOME/Crafts.jl sbatch -c8 Crafts.jl/scripts/slurm/one.sbatch test/runtests.jl
```

## A run

Edit the settings at the top of `run.sh`, then `bash Crafts.jl/scripts/slurm/run.sh`. It submits the
jobs, each waiting for the one before to end, prints their ids, and returns: you can log out. A reads the
settings and saves them in `targets.jld2`; the later stages read them from there, so a setting changed
after A has run changes nothing. A refuses a `NAME` already begun, a class file that exists, and a class
file another run in `work/` makes, until that run's folder is deleted.

To start a different kind of run, give it an A of its own, as `A_singles.jl` and `A_pairs.jl` are, making
its entries, see the top of `lib/entries.jl`; the other stages stay as they are.
A different kind of search, as warm starts of triples from pairs, is a function in `lib/entries.jl`, and
a C or F of its own that passes it to `run_chunk`.

**Extending earlier searches**, as the singles 7-9 were from maxpolys 8000 to 16000: in an A, give each
entry a `prior`, the earlier search, `singleref(PRIOR, n, i)` for single `i` of `n` cells in the results
folder `PRIOR`, and run with larger caps or greed; the full search then reuses everything the prior
evaluated (`extend_designs_target_vmf`). To extend only some, as those of fewest species 4 or more, make
entries of those alone.

## Watching

```
squeue -u $USER                                   # jobs waiting and running
tail $CRAFTS_DATA/work/$NAME/logs/*.C-*_45.log    # one task's log: a line per search, with its peak memory
grep -h '^\[' $CRAFTS_DATA/work/$NAME/logs/*.F-* | wc -l   # full searches done so far
bash Crafts.jl/scripts/slurm/status.sh $CRAFTS_DATA/work/$NAME
```

`status.sh` counts the jobs by stage and Slurm state, then lists each job Slurm records as FAILED with the
last line of its log, and each log not ending in `done: exit 0`. Every job's log ends with `done: exit N`,
how the job itself ended. A FAILED job whose log ends `done: exit 0` ended well and Slurm misrecorded it,
see below; with any other exit, the log above says why; with no `done` line, Slurm stopped it, at its time or
memory limit (sacct's State says which). `run.sh` also submits it to run once G ends, into `status.txt`.

## When something fails

A merge, D or G, refuses unless every chunk is finished, and prints the ones that are not, as
`--array=12,45`. A chunk saves after each search and skips the searches it has when run again, so a chunk
stopped at its time limit loses only the search under way. To resume: in `run.sh`, comment out the lines
of the stages done, give the array the chunks to rerun, as `--array=12,45`, and run it again. Each line
waits only for the line before, if that line ran.

If D refuses, E is not run, and the full searches find no chunks and end at once, as does G.

## Cleaning up

Once the merged class files are copied and checked, the chunks can go:

```
rm -r $CRAFTS_DATA/work/$NAME/{warm,full,chunks-warm.jld2,chunks-full.jld2}
```

keeping `targets.jld2`, the logs and `jobs.txt`, which are small. To run a class again into the same results folder, delete
its class files and the old run's whole folder, `work/$NAME`, or A refuses.

## Sizing

A task needs the memory of its largest search: each search's line in the log gives the task's peak so far.
The pilot of 4-7 in 64 chunks peaked at 3.4 GB a task. A full search gains from threads (3.1 times faster
on 4, 4.7 times on 8, laptop), a warm start little (1.4 times on 8), so the warm starts run on one CPU a
task and the full searches on four. `%N` after an array's range, as `--array=1-1000%200`, runs at most N
of its tasks at once.

## Why it is set up this way
Note: I can't completely confirm that the reasonings here are correct, but the idea that an inefficiency was observed and the fix described resolved it is correct.

**Arrays of chunks, one search at a time.** Julia pauses every thread of a process for each garbage
collection. Run as one process on a 128-thread node (pairs 4-4 to 4-6, job 3313803), the searches kept the
threads a quarter busy, each about 3 times as slow as on a laptop. Searches share nothing but their
results, so each array task runs a chunk in a process of its own, its searches one at a time, each on all
the task's threads. In the 64-chunk pilot of 4-7 (job 3732816), searches took 0.3 to 0.5 times as long,
by the median, as in one process of 16 threads (job 3703067).

**Costliest first.** For 6-6, 5-6 and the warm start misses of 4-7, full searches for pairs tended to be
more costly in time when the sum of the enumerations of the constituent singles' searches was high. Thus, we
use this heuristic to predict the relative costliness of pairs, sort the pairs by predicted costliness
first, and assign each chunk every `n`th search. This spreads slow searches between chunks, and each chunk
starts rather than ends with them.

**Julia's caches.** Julia saves the code it compiles for a package in `~/.julia/compiled`, by default for
the CPU of the machine that compiled it, `native`. The cluster's nodes have several kinds of CPU, and the
first array of 1000 tasks (6-7's warm starts, 2026-12-04) started on them all at once, after a change to
Crafts: each kind of node found the others' caches unusable and compiled its own into the same folder, while
other tasks read it. 72 tasks failed on loading, about 800 hung without searching. `JULIA_CPU_TARGET` has
Julia compile once for a list of CPUs, and each node runs the best it can:

- `generic`: any x86-64, the fallback;
- `sandybridge,-xsaveopt,clone_all`: CPUs from about 2011, with AVX, every function compiled for them;
- `haswell,-rdrnd,base(1)`: from about 2013, with AVX2 and FMA, only the functions that gain recompiled;
- `x86-64-v4,-rdrnd,base(1)`: CPUs with AVX-512, the same way.

It is the list Julia's own x86-64 releases are built with: the `JULIA_CPU_TARGETS` of `x86_64` in
[JuliaCI's build settings](https://github.com/JuliaCI/julia-buildkite/blob/main/utilities/build_envs.sh).
The syntax, `clone_all` and `base(n)` are in Julia's docs, [Specifying multiple system image
targets](https://docs.julialang.org/en/v1/devdocs/sysimg/#Specifying-multiple-system-image-targets), whose
example is the same list without its last entry, and
[`JULIA_CPU_TARGET`](https://docs.julialang.org/en/v1/manual/environment-variables/#JULIA_CPU_TARGET), which
covers package caches too. A, a single job, compiles before any array starts.
Caches compiled before without it are deleted once (above), since Julia keeps using a cache usable on its
own CPU rather than compiling for the list.

**Exit codes.** In that array, tasks that ended well were recorded by Slurm as FAILED, exit 1, after
printing exit 0, as were small test jobs while it ran; not understood. So a job waits for the one before
to end (`afterany`), not to succeed, each stage checks what it needs (a merge, that every chunk is done),
and every job's log ends with how it really ended, which `status.sh` sets beside Slurm's record.
