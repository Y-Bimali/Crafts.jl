# Scripts

The search for binding rules under which target structures stay designable, the polyomino searches run with
it, and plots of their results. Why things are done the way they are is in [DECISIONS.md](DECISIONS.md);
running on a Slurm cluster, in [slurm/README.md](slurm/README.md).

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
  core.jl               loads paths, targets, the search and the store: what every script needs
  search.jl             loads the search
  search/enumeration.jl   bounded check, structure enumeration, designable hull LP
  search/forms.jl         seed, target layouts, implied structures, target symmetries
  search/vmfsearch.jl     the search: verdicts, records, pruning, greed, extending a prior search
  search/warmstart.jl     the warm-started search, from searches for a partition of the targets
  search/lifting.jl       statuses a search of several targets lifts from searches of some of them
  store.jl              compact storage of a search's output, and class files of searches
  stages.jl             the stages of a run: targets, chunks, searching a chunk, merging; provenance
  entries.jl            one search of a run: the full search, with lifts or not, the warm start, the warm-up;
                        stages.jl loads it
  classes/polyominoes.jl  the polyominoes: targets, keys, files, default keywords, a run's entries;
                          loads core.jl
  classes/sets.jl       sets of three to five polyominoes, searched together: their entries and stage A;
                          loads polyominoes.jl, geometry.jl and stages.jl
  targets.jl            loads the targets/ files
  targets/              named shapes (SQMATS, TRMATS), one-sided polyominoes, polyforms from matrices
  paths.jl              where data and figures go
  analysis/hasse.jl     designability Hasse diagrams (needs Oscar)
  analysis/geometry.jl  a polyomino's bonds, loops, symmetry and orbits (needs targets.jl)
  plotting/             tree, species-table, multiplicity-grid, binding-rule and Hasse plots
run/                        the stages of a run, A to G, one file each
                            sets/, an A for each run of sets of polyominoes
                            and convert_parents.jl, for files of searches saved before 2026-12-11
plotting/                   scripts making figures from saved searches
test/                       regression test of the search and its storage
slurm/                      running the stages on a Slurm cluster, see its README
decisions/                  figures DECISIONS.md refers to
```

## Running the polyomino searches

A run searches one class, the singles of one size or the pairs of two sizes, in stages, the files of
`run/`: A lists the searches, B and E deal them into chunks, C and F run a chunk's warm starts and full
searches, D and G merge the chunks into the class files in `data/search-trees/polyominoes/`. The settings
are environment variables, which A reads. On a cluster, `slurm/run.sh` submits the stages as jobs, see
[slurm/README.md](slurm/README.md). On a laptop, the same stages one after another, as for singles 5 in two
chunks, from `scripts/`:

```
export NAME=singles-5 CLASS=5 MAXPOLYS=8000 NF=2
julia --project run/A_singles.jl && julia --project run/E_chunk.jl &&
  julia --project -t auto run/F_search.jl 1 && julia --project -t auto run/F_search.jl 2 &&
  julia --project run/G_merge.jl
```

A pair class warm started also sets `SINGLES`, a results folder with the singles' searches of both sizes,
and `BUDGET`, and runs A_pairs, B, C, D, E, F and G. The keywords not set are those of `SINGLES_PARAMS` and
`PAIRS_PARAMS` in `lib/classes/polyominoes.jl`. A chunk saves after each search and skips those it has, so
a chunk stopped picks up where it left off when run again. Sets of three to five distinct
polyominoes, each one search of all its pieces, have an A per run in `run/sets/`, as `quads-c1loops-le6.jl`,
then E, F and G, with `SINGLES`, `PAIRS` and `TRIPLES`, searches to lift statuses from, and the keywords of
`SETS_PARAMS`, see `lib/classes/sets.jl`; `slurm/sets-run.sh` submits a run from a checkout of its own.
LP anomalies, which point to a bug or a failed solve, are printed in full to the log in blocks starting
`!!!`, so `grep '!!!'` finds them.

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
one, that mirror images carry over, and that a run's stages, warm started or not, in chunks, make the
class files they should. `test/make_fixture.jl` remakes the fixture, for when the
search's results are meant to change. The package's own tests are run with `Pkg.test()` from Crafts.jl.

## Before this layout

The tag `pre-cleanup` holds the scripts as they were before this layout, including the search before
vertex-merged forms (`scripts/lib/designabletargettree.jl` there) and the scripts comparing the two
(`scripts/run/regenerate_vmf_searches.jl`, `scripts/run/compare_vmf_searches.jl`).
