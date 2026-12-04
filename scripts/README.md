# Scripts

The search for binding rules under which target structures stay designable, the polyomino searches run with
it, and plots of their results. Why things are done the way they are is in [DECISIONS.md](DECISIONS.md).

## Environments

Two Julia environments, so that a cluster needs only the first:

- `scripts/`, to run searches: Crafts (this repository), Roly, Graphs, Convex, HiGHS, JLD2.
- `scripts/plotting/`, to read and plot results: the same, plus CairoMakie, GLMakie and Oscar.

Set one up once, from the Crafts.jl folder:

```
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/plotting -e 'using Pkg; Pkg.instantiate()'
```

Results go to `data/` and `figs/` beside the Crafts.jl folder, outside the repository. The environment
variables `CRAFTS_DATA` and `CRAFTS_FIGS` put them elsewhere.

## Layout

```
lib/
  search.jl             loads the search; include this one
  search/enumeration.jl   bounded check, structure enumeration, designable hull LP
  search/forms.jl         seed, target layouts, implied structures, target symmetries
  search/vmfsearch.jl     the search: verdicts, records, pruning, greed, extending a prior search
  search/warmstart.jl     the warm-started search, from searches for a partition of the targets
  store.jl              compact storage of a search's output, and class files of searches
  runclasses.jl         running a family's classes of searches: threads, saving, resuming, stopping
  classes/polyominoes.jl  the polyomino family: targets, keys, files; loads all of the above
  targets.jl            loads the targets/ files
  targets/              named shapes (SQMATS, TRMATS), one-sided polyominoes, polyforms from matrices
  paths.jl              where data and figures go
  analysis/hasse.jl     designability Hasse diagrams (needs Oscar)
  analysis/geometry.jl  a polyomino's bonds, loops, symmetry and orbits (needs targets.jl)
  plotting/             tree, species-table, multiplicity-grid, binding-rule and Hasse plots
run/polyomino_searches.jl   runs the polyomino searches
plotting/                   scripts making figures from saved searches
test/                       regression test of the search and its storage
slurm/                      job scripts for running the searches on a Slurm cluster
decisions/                  figures DECISIONS.md refers to
```

## Running the polyomino searches

```
julia --project=scripts -t auto scripts/run/polyomino_searches.jl            # every class
julia --project=scripts -t auto scripts/run/polyomino_searches.jl 4 4-5 5-6  # these, in this order
```

Every class has polyominoes of 4 to 8 cells; the singles of 9 cells, `9`, run only when named.

`maxsize`, `maxpolys` and `greed` can be set for the run as name=value before the classes, as in
`maxpolys=8000 4 5 6`, and `procs=N` runs the searches on N Julia processes sharing the threads, each with
its own garbage collector: with more than about 16 threads, use one process per 16.

`warmstart=B parts=FOLDER`, for pairs, first tries a warm start of each pair from the searches of its two
polyominoes in the singles' files of FOLDER, a results folder, stopping at a witness or after B
enumerations, and runs the full search only on the pairs it found no witness for. The warm starts go to
`pairs-n1-n2-warmstart.jld2`, the full searches to `pairs-n1-n2.jld2`, as usual but for those pairs alone.
See the top of `run/polyomino_searches.jl` for these and the other options.

A class is the singles of one size or the pairs of two sizes, saved in one file in
`data/search-trees/polyominoes/`. The searches of a class run side by side on the threads, the file is
saved every 5 minutes, and targets already in it are skipped, so a run that stops picks up where it left
off. To stop cleanly, press Ctrl-C or create `data/search-trees/polyominoes/STOP`: the searches under way
finish and the class is saved. LP anomalies, which point to a bug or a failed solve, are printed in full
to the log in blocks starting `!!!`, so `grep '!!!'` finds them.

## On a Slurm cluster

`slurm/polyomino_searches.sbatch` runs the searches as a job on one node, a search per thread, and
`slurm/test.sbatch` runs the regression test; how to submit, stop and resume is at the top of each. Once,
on a login node, since compute nodes often have no internet:

```
julia --version    # should match julia_version in scripts/Manifest.toml
julia --project=scripts -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

Then from Crafts.jl, `sbatch scripts/slurm/test.sbatch`, and, with a results folder of its own for each set
of parameters, as in
`CRAFTS_DATA=$HOME/crafts-runs/singles-8k sbatch scripts/slurm/polyomino_searches.sbatch maxpolys=8000 4 5 6 7 8`.
Jobs with the same parameters can share a folder, each running other classes, so that each can be sized to
its classes and run at the same time as the others; never run one class in two jobs at once.

A large class can instead run in chunks, as a Slurm array: `slurm/polyomino_chunks.sbatch` runs chunk I of N
of each class named in task I, by default on one thread, each chunk in its own file under
`chunks/<class file name>/`, then the driver's `merge=N`, with the same arguments, merges the chunks into
the class files. How to submit, resume and merge is at the top of the script. With several CPUs per task,
`searches=1` runs the full searches one at a time, each on all of them, which shortens the slowest. A
warm-started class can run its phases as two arrays, `phase=warm` then `phase=full`, each merged before
the next: the warm starts on one thread per task, then the full searches of the pairs they missed,
costliest first, on several.

## Reading results

```julia
include("scripts/lib/classes/polyominoes.jl")
saved = load_class(5, 6)              # the pairs of 5 and 6 cells
out = result(saved, (5, 6), (2, 2))   # one search's full output, see _search_designs_target_vmf
level_stats(saved, (2, 2))            # its counts and times per level
hull_contents(saved, (5, 6), (2, 2), 7)   # the designable hull of its system 7, recomputed
```

`out` can be extended with larger caps or greed, reusing everything it evaluated:
`extend_designs_target_vmf(out, classtargets(5, 6, (2, 2)), UnitSquare; maxsize=50, maxpolys=8000, greed=5, greedmode=:parent)`.
See `lib/store.jl` for what a class file holds and how a search is stored.

## Plots

```
julia --project=scripts/plotting -t auto scripts/plotting/plot_search.jl 5-6 2,2   # one search's trees and targets
julia --project=scripts/plotting scripts/plotting/polyomino_pair_figs.jl          # figures over all classes
```

## Tests

```
julia --project=scripts -t auto scripts/test/runtests.jl
```

reruns the searches of `test/fixture.jld2` (the singles of 4 and 5 cells and the pairs of 4 and 4) and
checks that they come out the same, that storage round-trips, that extending a search matches a fresh
one, that mirror images carry over, and that classes run warm started or in chunks are saved as they
should be. `test/make_fixture.jl` remakes the fixture, for when the
search's results are meant to change. The package's own tests are run with `Pkg.test()` from Crafts.jl.

## Before this layout

The tag `pre-cleanup` holds the scripts as they were before this layout, including the search before
vertex-merged forms (`scripts/lib/designabletargettree.jl` there) and the scripts comparing the two
(`scripts/run/regenerate_vmf_searches.jl`, `scripts/run/compare_vmf_searches.jl`).
