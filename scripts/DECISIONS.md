# Decisions

Why the search and the polyomino runs work the way they do, with the evidence at the time. The code
comments say what things do; this says why, and when to revisit.

## Verdicts use the designable hull of the exact targets

A rule set made by merges from the fully addressable seed implies one structure per target, its exact
targets (`implied_structure`). The verdict (`_variant_verdict`) solves for their designable hull, the
smallest designable set of structures containing them:

- `Exact`: the hull is the exact targets alone.
- `WithVariants`: the hull also holds variants, structures with a target's shape but other species or
  turns, and nothing else.
- `Undesignable`: the hull holds a structure of another shape.

The distinction between defining designability as for the target shapes, the rules-implied target structures plus like shapes in their hull, or the implied structures alone is critical to how the idea of undesignability propogates through the search tree. In the first and third cases, undesignable rule sets can have designable rule sets as merge-descendants. In the second, undesignability is (appears thus far to be) inherited by all merge-descendants, enabling pruning before expensive computations (structure enumeration/LP solve).

![Shape/exact undesignability is not inherited](decisions/undesignable-not-inherited/exact-designable-inheritance.png)

This figure shows the Hasse diagrams (only new structures shown at each node) of five binding rule sets where the target shape is the S-tetromino. 1, 2, and 3 are all one merge away from 4, but the target shape is only designable in 2, 3, and 4. However, we see that the exact target (background in white) implied by the merges from 1, 2, and 3 to 4, is `Undesignable` in 4 (its hull contains other structures). Meanwhile, 5, obtainable by a merge from 3, is a subgraph of 4 and the exact target is designable. The 3-to-5 merge collapses the `WithVariants` case of 3 into the `Exact` case in 5.

## What prunes

Merges of a rule set rejected for one of these reasons are dropped, since every merge would inherit the characterstic:

- `Unbounded`, `TooLarge`: a merge keeps every bond, so whatever shapes (i.e. infinite or too large) the rule set 
  can assemble, its merges can to.
- `Undesignable`, from the LP or a free fail: a merge maps each structure to one of the same shape, and
  composition vectors linearly, with the exact targets mapped to the merge's. Intuitively, a merge projects the convex polyhedron of the parent into the child's space, and then adds the constraints (half-spaces) of new structures made possible by the new rules. The face corresponding to the hull of the target is not "split" by the projection, and not by the new inequalities in a way that isolates the target constraint relative to the constraints of other structures in its original hull. So if the rule set's hull holds a structure of another shape, so does every merge's. 

`TooManyStructures` does not prune: a merge can project distinct structures of the same shape into one structure, reducing structure count.

The prune check compares each new form with every pruned form above it. `AncestorSet`
(src/vertexmergedform.jl) rules most out with a bitmask of species pairs sharing a vertex, which made the
check 50 to 130 times faster on the 6+6 (2, 37) search with the same answers. Merging was about 3% of that
search's time, but the check grows with merges times pruned forms. The mask covers 16 species; past that
it falls back to the plain check.

## Hull LPs: HiGHS, dual simplex, no presolve

`hull_lp` solves with HiGHS's dual simplex without presolve, which ends at a vertex, so the slacks come out
0 or 1 to rounding rather than to an interior-point tolerance. Presolve only costs time on LPs this small.
It was about 3.5 times as fast as Clarabel through Convex on one thread, and 12 to 16 times on many.

About once in 10^4 LPs it takes a bad pivot without presolve and ends `OTHER_ERROR`. Those are solved again
with the primal simplex with presolve (`HULL_FALLBACK`). The dual simplex with presolve does not do: on a
10-species record of a 5+6 polyomino pair, (2, 53), with 67 structures, it ends `OTHER_ERROR` either way, where the
primal simplex, HiGHS's interior-point method and Clarabel all end `OPTIMAL` with the same hull.

An LP anomaly, a slack further than `SLACK_TOL` (1e-3) from 0 and 1 or a status other than `OPTIMAL`,
cannot happen in exact arithmetic, so it means a bug or a failed solve. Each is printed in full to the log
(`!!!`) and counted as `lpanomalies`. Solve that LP with another solver to see which.

## The bounded check is capped at Roly v0.3.0's length

`enumerate_bounded` runs Roly's `isbounded` only as a quick way to find unbounded witnesses before the
capped enumeration, which decides whatever it leaves open. The snake-graph `isbounded` of Roly 5dbb674 is
capped at the length v0.3.0 searched to (`legacy_maxlength`). At equal lengths the two cost the same, and
its own default length can take minutes: 217 s on one 5-6 rule set, against 1.7 s for its capped
enumeration.

A recheck of every `TooLarge` and `TooManyStructures` record in for all 4+4, 4+5, 5+5, 4+6, and 5+6 polyomino pairs found 693 that are `Unbounded` with a witness longer than the old cap. The capped new version catches 275 of them; one more step of length would catch 601, and five more all of them.

Revisit with a budget on the snakes explored, or a hybrid that shortcuts bounded rule sets. The recheck's
data is kept outside the repository (data/search-trees/isbounded-recheck). In general, finding the right length cap/snake count for a given `maxpolys` is useful in determining when the `isbounded` check transitions from a time-saver to an extra step.

## Empirical notes on greed

Evidence from the polyomino-pair generations:

The pairs keep the 5 best valid children of each parent (`greedmode=:parent`), ranked by the number of
structures they allow, fewest first, and every child tied with the fifth, see below. `:legacy` greed 10, as the search before vertex-merged forms used, grows a level up to tenfold from the one above, and took minutes for a single pair of pentominoes.

Even under `:parent` greed, the number of kept systems grows 2 to 2.5 times per level: 1, 5, 24, 96, 280,
698, 1668, 3965 and 4932 in 6+6 (2, 37), which took 317 minutes, mostly enumerating. Larger targets will
need a cap per level as well. Every search was capped at `maxsize` 50 particles and `maxpolys` 4000 structures.

With `ties=:break`, ties on the number of structures are broken by the number of bonds, fewest first, then by a key of the
rules, the smaller of the `canonical_id`s of their canonical graph and of its mirror image's; children
still tied with the fifth are all kept. None of the three depends on how the seed's species are numbered,
nor changes under mirroring, so neither does which children are kept, and the children still tied are the
same rules up to relabeling or mirroring, which no such rank could order. The key is a hash, so which of
two tied children it prefers is arbitrary but fixed by the pinned NautyGraphs.

Before, ties were broken by the order children were made in, which depends on how the seed's species are
numbered, so a target's mirror image could keep different children (5 of the 57 kept at 5 species in pairs
4-4 (2, 6)). In the saved searches, 12% (6+6) to 34% (4+4) of the parents with more than 5 valid children
had a tie at the fifth, usually one child more. Keeping every tied child instead kept 1.36 to 1.44 times as
many systems in pairs 4-4, 4-5 and 5-5, at 1.24 to 1.39 times the time, as the extra children compound
over the levels. In those ties, the bonds differed only 2% to 5% of the time, always by one, and decided
the cut in most of those; the key decided all but 2 (4-4), 26 (4-5) and 36 (5-5). Breaking ties this way
kept 1.05 to 1.08 times as many systems as breaking them by creation, with 1.03 to 1.05 times the
enumerations.

Keeping every tied child, `ties=:keep`, is now the default, for lack of a tie-break that can be defended;
`ties=:break` breaks ties as above. Under `:parent` greed `:keep` keeps a superset of what `:break` keeps at
every level, since each parent's children do not depend on the other parents, so a `:keep` search can
extend a `:break` one and run only what that one did not. On pairs 4-4 and 4-5 at maxpolys 4000, extending
gave the same output as a fresh `:keep` search, running 18% (4-4) and 25% (4-5) of the enumerations the
fresh one ran. With greed 5 at maxpolys 8000, extending the 5-6 and 6-6 searches to `:keep` kept 1.46 and
1.50 times the systems, running a third of the enumerations a fresh search would. It never did worse than
`:break`, found one species fewer in 5 of the 1,490 searches, 5-6 (2, 56), (3, 7), (13, 41) and 6-6
(31, 41), (37, 39), and fewer structures at the same species in 31 more. In (3, 7) and (37, 39), where
`:break` had done worse than breaking ties by creation, it recovers that result exactly.

## Mirror images are searched once (for polyomino pairs)

Of a target and its mirror image, only the one whose key comes first is searched. The other's output is
the first's mirrored (`carry_search`), every system the mirror image of the first's. Since greed's ranking
does not change under mirroring, this is what a search of the mirror image would find, up to the order
of the systems.

## Several processes on many threads

Julia pauses every thread of a process for each garbage collection. Run as one process on a 128-thread
node (pairs 4-4 to 4-6 without greed, maxpolys 8000, job 3313803), the searches kept the threads only a
quarter busy (25.5% CPU efficiency), though more than 128 searches' worth of work was waiting for the first
3 hours, and each search took about 3 times as long as on a laptop with 8 threads; the heap reached 258 GB.
So `run_class!` can run its searches on worker processes (`procs=N`, `start_workers`), each with its own
heap and collector, one search per thread as before, results saved by the main process. Each worker has
an interactive thread the searches never run on, which receives them and returns their results: without
it, a search holding the thread that does this held back every result and new search of its process, and
pairs 4-5 took 68 rather than 27 minutes.

On a laptop with 16 threads (pairs 4-5 without greed, maxpolys 8000), the searches' summed time fell from
4.56 h on one process to 3.33 h on 2 of 8 threads, and GC from 20% to 18% of the time; 4 processes of 4
gave 2.62 h and 13%, but ran before the interactive thread was added. The class's time is set by its
slowest search, about 27 minutes in each, so the runs took 29.1, 26.6 and 27.6 minutes. One process per 16
threads is a guess from these runs and has to be checked on the cluster.

## Storage

A search's output is stored compactly (`compact_output`): each system as the merge that makes its first
form from its first parent's, rebuilt merge by merge, and the failed records the same way, with fields only
for the records that have a value. Every saved search was checked to decode back exactly, and the
regression test checks the round trip. All 6+6 pairs take about 108 MB.

The searches keep everything needed to extend them (`extend_designs_target_vmf`): every evaluated record's
outcome, so that raising `greed`, `maxpolys` or `maxsize` later costs only what the old search did not
evaluate.
