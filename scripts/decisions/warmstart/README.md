# Warm-start benchmarks, 2026-12-01 to 2026-12-03

Evidence for DECISIONS.md's section on the warm start: the fresh full search, `create_designs_target_vmf`,
against warm starts, `warmstart_designs_target_vmf`, from the saved singles' searches, on samples of
polyomino pairs. Everything here is at the tag `warmstart-bench`; the commit after it keeps only a summary.

- `code/measure.jl` runs the searches and writes the CSV files of `data/`, one row per pair.
- `code/analyze.jl` reads those alone and prints `output/analysis.txt`: `:all` against `:cross`, each
  class's estimated total time with a warm start tried first, and a budget for the best-first warm start;
  see "Reading analysis.txt" below.
- `code/diagnose.jl` reruns the checks of mechanism and prints `output/diagnosis.txt`: why a miss is slow
  (below), that `:all` adds nothing to `:cross` on 4-5, how often starting systems reach the cap, and how
  often the saved full searches end at the floor, the slowest against the fastest, which motivated the warm
  start. Its section (0), printed first, holds the sentences and tables DECISIONS.md and the READMEs quote
  from these checks, every number computed by the script, as section (0) of `analysis.txt` does for the
  CSV files.

## Run conditions

- One search at a time, nothing else heavy running, on a laptop: AMD Ryzen 7 PRO 250 (16 threads), 14 GB,
  under WSL2; Julia 1.13.3, 8 threads. Every run went through
  `systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 -p CPUQuota=800% nice -n 19 julia
  --project=scripts -t 8 --heap-size-hint=6G <script>`, from the Crafts.jl folder, and compiled on a small
  pair before timing anything. Times are wall times.
- Code: the data were measured with the warm start as it stood just before its commit, 4f64442, which then
  made the cap on starting systems unconditional and the default `ties` `:keep`; `measure.jl` passes
  `ties` explicitly. The checks below and `diagnose.jl`'s output ran on 4f64442 with the next changes to the
  search, those of the budget commit.
- Input: the class files of `data/search-trees/polyominoes`, unchanged since 2026-11-24: the pairs' saved
  searches (`pairs-4-4` to `pairs-6-6`, for the samples, the caps and the saved times) and the singles'
  (`singles-4` to `singles-6`, greed nothing, for the warm starts' parts).
- Caps, from each class file: maxsize 50, maxpolys 4000, greed 5, greedmode `:parent`.
- `ties`: `:keep` for the fresh searches, `:break` for the warm starts, the warm start's default then.
- The cap on starting systems (`maxpolys` structures or more) was not applied when the data were measured;
  it is always on since 4f64442. It drops 20 of 23,961 starting choices in 6-6 and none in the
  smaller classes (`output/diagnosis.txt`, (0) and (3)).

The CSV files were written by earlier scripts, run as above; `measure.jl`, `analyze.jl` and `diagnose.jl`
consolidate them, and were checked against the files. Both samples come out the same. Rerunning 93 pairs of
`classes.csv` (every 4-4 and 4-5 pair, 4 each of 5-6 and 6-6), 2 of `fair66.csv`, 3 of `all66.csv` and 1 of
`prior66.csv` gives the same hits, floors and fewest species, and the same enumerations but in three places,
all explained by the search, none by the consolidation. The breadth-first warm starts that stop at a witness
(`cross_breadth`, `all_breadth`) differ by up to 6 either way: the stop is racy across threads, work under way
when a thread finds the witness finishing (one pair, run 5 times: 1,291 or 1,292). The best-first ones
(`cross_best`) run 2-6 fewer: the budget commit lets a witness stop a best-first expansion part way, where
before the expansion finished. The prior run takes 12 records from the warm start, not 16: the budget commit
also has the full search evaluate the 4 starting systems it meets rather than take their derived outcomes,
which have no LP outcome. `analyze.jl` gives the same estimates as the original reports, the bootstrap
intervals aside, resampled in another row order; `diagnose.jl`, the same level counts.

## The CSV files

`measure.jl fair`, then `classes`, `prior` and `all`. A pair's key is `a-b`, the two polyominoes' numbers;
`floor` is the larger of the two singles' fewest species, a witness a valid system at or below it; `saved_`
is the saved full search, `fresh_` the one run here; `_low` is the fewest species found, empty if none.

- `classes.csv`: every pair of 4-4, 4-5 and 5-5 (`stratum` 0). 4-6, 5-6 and 6-6 have too many pairs, so each
  class's pairs are ranked by their saved full search's time and cut into four strata, bands of that ranking:
  the fastest half (`stratum` 1), the next 30% (2), the next 15% (3) and the slowest 5% (4); 10 pairs are
  drawn at random from each, `N` the stratum's size. Sampling the slow tail apart keeps it from being missed:
  its 5% of pairs take 38-53% of the class's fresh search time; the analysis then weights each pair by `N` /
  10. The fresh search: `fresh_source` `run`, `fair` when taken from `fair66.csv`, or `none` for five 6-6
  stratum-4 pairs not run, to shorten the run (saved searches of 1.4-2.1 h), whose time `analyze.jl`
  estimates. Four warm starts, each with `_time`, `_hit`, `_low` and `_enum`, its enumerations:
  `cross_breadth` and `cross_best` (`:cross`, witness, breadth- and best-first), `cross_full` (`:cross`,
  breadth-first, no witness stop, a hit if it reaches the floor) and `all_breadth` (`:all`, breadth-first,
  witness).
- `fair66.csv`: 33 6-6 pairs, the 15 slowest saved searches that reach the floor, the 8 slowest that do
  not and 10 others at random: the fresh search (`fresh_enum`, its enumerations) and the `:cross` witness
  warm start, breadth- and best-first (`_time`, `_witness`).
- `prior66.csv`: three of those the warm start missed, its output passed as the prior of the full search:
  the extension's time, fewest species, records taken from the warm start (`ext_cached`), enumerations
  run and in all, and whether its output is the fresh search's (`same`).
- `all66.csv`: the 33 pairs, `:all`, breadth-first, without a witness stop: its fewest species (`low`), the
  valid systems there (`atlow`), how many Exact (`exact_atlow`) and their fewest structures
  (`best_atlow`), the valid systems in all (`n`), enumerations and time.

## Reading analysis.txt

Every estimate is over a whole class: a sampled pair stands for `N` / 10 pairs of its stratum, a pair of a
fully measured class for itself. The 5 6-6 pairs of stratum 4 with no fresh search get their saved time over
10.7 (first line): the median ratio of saved to fresh time over the 19 pairs of `fair66.csv` whose saved time
is at least 0.9 of the least in that stratum.

(0) The sentences DECISIONS.md and the summary README quote from these data, every number in them computed by
`analyze.jl` from the CSV files, and the cost table: copy from here rather than retype.

(1) `:all` against `:cross`, both breadth-first with a witness stop: per class, the pairs where both found
a witness, only `:all`, only `:cross`, or neither, with the weighted share of the class in parentheses; the
last column is `:all`'s total time over `:cross`'s. Below, whether `:all` ever went below the floor.

(2) Is trying a warm start first worth it? The policy: run the warm start, and the full search only if it
misses. A hit costs the warm start's time, a miss the warm start's and the full search's. `full search alone`:
the estimated hours to run the full search on every pair of the class, the baseline. Per warm start: `hit`,
the share of the class it finds a witness for; `total h`, the estimated hours to settle every pair of the
class under the policy; `vs full`, those hours as a percentage of the baseline's, with a 90% interval from
resampling each stratum's pairs: under 100% the policy saves time, 66% for best-first on 6-6 meaning about 16
h instead of 24 h, over 100% it costs time; `saved h`, the full search's time less the warm start's, summed
over hits (negative where the warm start is the slower); `lost h`, the warm starts' time on misses; `worst
miss`, the slowest one, in seconds. `hits vs fresh low`: for the `:cross` breadth-first hits with a fresh
search, whether the floor is below, at or above the fresh search's fewest species.

(3) The best-first warm start with a budget. First, per class, its hits' and misses' largest time and
enumerations, the 90th percentile in parentheses, and the median fresh search time of the sampled pairs,
unweighted. Then the policy of (2) again, but the warm start gives up once it has spent a budget, in seconds
in the first table and in enumerations in the second, one column per budget. A warm start that gives up counts
as a miss: it costs the share of its full run that fits in the budget, as if it progressed steadily, and then
the full search. Each cell is the estimated hours to settle every pair of the class under that policy, as a
percentage of the hours to run the full search on every pair: 16% for 6-6 at 500 enumerations means about 3.9
h instead of 24.2 h. In parentheses, how many of the sampled pairs the warm start would have found a witness
for but gives up on. `none` is no budget, the best-first row of (2).

## Why a miss is slow: 6-6 (6, 42)

From `output/diagnosis.txt`, (0) and (1). The breadth-first `:cross` warm start of 6-6 (6, 42) misses, in 79 s
against the fresh search's 4.1 s (times vary between runs: an earlier one gave 87 s and 4.7 s, a run on low
battery 154 s and 7.6 s; the counts do not). Each level of both: the merges, those pruned as descending from a
form rejected on a level above (counted per merge, not per distinct form), the distinct new forms (records),
and the records by outcome, TooManyStructures, Unbounded and TooLarge by their group's status, Undesignable
and Designable by verdict.

| search | species | merges | pruned (merges) | records | unevaluated | TooManyStructures | Unbounded | TooLarge | Undesignable | Designable |
|---|---|---|---|---|---|---|---|---|---|---|
| fresh | 11 | 264 | 0 | 264 | 0 | 0 | 30 | 0 | 187 | 47 |
| fresh | 10 | 2200 | 1900 | 265 | 0 | 0 | 0 | 0 | 0 | 265 |
| fresh | 9 | 4500 | 4078 | 362 | 0 | 0 | 0 | 0 | 0 | 362 |
| fresh | 8 | 10224 | 9724 | 398 | 0 | 0 | 1 | 0 | 15 | 382 |
| fresh | 7 | 25872 | 25293 | 338 | 0 | 4 | 19 | 0 | 43 | 272 |
| fresh | 6 | 21252 | 21244 | 4 | 0 | 0 | 0 | 0 | 4 | 0 |
| warm start | 7 | 2048 | 0 | 2048 | 0 | 337 | 346 | 30 | 1291 | 44 |
| warm start | 6 | 1584 | 1338 | 246 | 0 | 59 | 184 | 3 | 0 | 0 |

Only 4 of the warm start's 32 starting systems are among the fresh search's 382 valid systems of 8 species.
Starting below the seed, the warm start has no rejected forms above to prune with, and evaluates all 2,048 of
its first merges, where the fresh search prunes 98% of its own. The fresh search's rejections above 7 species
would have pruned 1,996 of the warm start's 2,004 failed 7-species records: all 337 TooManyStructures and 30
TooLarge, 344 of 346 Unbounded, 1,285 of 1,291 Undesignable, and none of its 44 valid ones. Enumerating the
396 records that reach the 4,000-structure cap takes 79% of the warm start's enumeration time. A species
merged across the targets lets many of the structures it was part of in each single's system fuse: a child
whose structures were counted allows a median 3.2× its first parent's (13× at the 90th percentile), against
1.8× (6×) in the fresh search.
