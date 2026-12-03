# Warm-start benchmarks, 2026-12-01 to 2026-12-03

The evidence behind DECISIONS.md's paragraph on the warm start. The tag `warmstart-bench` has, in this folder,
the scripts that measured, analyzed and diagnosed it (`code/`), the run conditions, the data (`data/`, CSV)
and the outputs (`output/analysis.txt`, `output/diagnosis.txt`), explained in its README. The numbers below
are printed by the tag's `code/analyze.jl` (section (0) of `output/analysis.txt`) and `code/diagnose.jl`
(section (0) of `output/diagnosis.txt`), not typed in.

The fresh full search was run against warm starts from the saved singles' searches, each search alone on 8
threads: on every pair of 4-4, 4-5 and 5-5, and on 40 pairs each of 4-6, 5-6 and 6-6, 10 from each of four
strata, bands of the class's pairs ranked by their saved search time (the fastest 50%, the next 30%, the
next 15%, the slowest 5%), each sampled pair then standing for its stratum. Caps from the saved class files
(maxsize 50, maxpolys 4000, greed 5); the warm starts ran with `ties=:break`, the fresh searches with
`:keep`.

## Motivation

The slowest full searches end at their floor disproportionately often. Over every saved pair search, the
share whose fewest species is at or below the floor, among each class's fastest and slowest by saved time
(from the tag's `output/diagnosis.txt`, (0); 4-4, with 13 pairs, left out):

| Class | Pairs | Fastest 10% | All | Slowest 10% | Slowest 5% |
|---|---|---|---|---|---|
| 4-5 | 72 | 4/7 (57%) | 54/72 (75%) | 7/7 (100%) | 4/4 (100%) |
| 5-5 | 87 | 2/9 (22%) | 45/87 (52%) | 8/9 (89%) | 4/4 (100%) |
| 4-6 | 225 | 12/22 (55%) | 171/225 (76%) | 21/22 (95%) | 11/11 (100%) |
| 5-6 | 570 | 18/57 (32%) | 320/570 (56%) | 52/57 (91%) | 28/28 (100%) |
| 6-6 | 920 | 17/92 (18%) | 476/920 (52%) | 84/92 (91%) | 43/46 (93%) |

The warm start is a shortcut to witnessing that result in those searches: it starts from the singles' fewest
species and, with `witness=true`, stops once it finds a valid system at or below the floor.

## `:all` adds nothing to `:cross` on pairs

On the 292 pairs, `:all` found a witness in exactly the pairs `:cross` did and never went below the floor, at
1.05-1.17× the time on 4-5 to 6-6 (0.64× on 4-4's 13 pairs), with 21-27% more enumerations. All 3,095 valid
systems `:all` found on 4-5 keep both parts at their fewest species: each is made by cross merges alone, as
`:cross` makes them. This appears generally true for pairs, but guarantees nothing for larger target sets,
where the fewest species can provably lie below the floor.

## Cost over whole classes

The policy: try the warm start, and run the full search only on the pairs it misses. A hit costs the warm
start's time, a miss the warm start's and the full search's. Each percentage below is the estimated time to
settle every pair of the class under the policy, as a percentage of the time to run the full search on every
pair (the second column): under 100% the warm start saves time, over 100% it costs time. Hits is the share of
the class's pairs the warm start finds a witness for.

| Class | Full search alone | Hits | Best-first | Breadth-first | Best-first, 500-enumeration budget |
|---|---|---|---|---|---|
| 4-4 | 0.00 h | 62% | 57% | 96% | 57% |
| 4-5 | 0.03 h | 72% | 58% | 131% | 55% |
| 4-6 | 0.70 h | 87% | 4% | 48% | 4% |
| 5-5 | 0.12 h | 51% | 58% | 229% | 54% |
| 5-6 | 5.18 h | 59% | 36% | 78% | 25% |
| 6-6 | 24.17 h | 48% | 66% | 138% | 16% |

Every hit had the fresh search's fewest species (193 pairs with a fresh search). The hits are where the time
is: every sampled 6-6 pair above the 0.8 quantile of saved time hit, best-first in at most 22 s: about 18 h of
full search for the class's slowest fifth reduced to 11 minutes. Below the median 2 of 10 hit. 6-6's 12
sampled misses, all below the 0.8 quantile, took 0-373 s best-first (median 41 s), against 1-95 s (median 8 s)
for the full search. A miss passed on as the prior of the full search saves it only 0.1-0.9% of its
enumerations (3 pairs).

## A budget in enumerations

The largest best-first hit took 27 (4-4), 64 (4-5), 199 (4-6), 263 (5-5), 352 (5-6), 372 (6-6) enumerations,
the largest miss 84 (4-4), 665 (4-5), 48 (4-6), 879 (5-5), 2261 (5-6), 7482 (6-6). A budget of 500
enumerations loses no hit in any class, and brings 6-6 to 16%. Counted in enumerations rather than seconds,
the budget does not depend on the machine. `budget=N` sets it.

## Why a miss is slow: 6-6 (6, 42)

From the tag's `output/diagnosis.txt`, (0). The breadth-first `:cross` warm start of 6-6 (6, 42) misses, in 79
s against the fresh search's 4.1 s. Each level of both: the merges, those pruned as descending from a form
rejected on a level above (counted per merge, not per distinct form), the distinct new forms (records), and
the records by outcome, TooManyStructures, Unbounded and TooLarge by their group's status, Undesignable and
Designable by verdict.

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

## Starting systems at the cap

Starting systems that together allow `maxpolys` structures or more are left out, as the full search would find
them `TooManyStructures`: under `:cross` a merge keeps every structure but those made only of the species
merged. The cap was not applied when these data were measured, and rarely applies: 20 of 23,961 starting
choices in 6-6, none in the smaller classes.
