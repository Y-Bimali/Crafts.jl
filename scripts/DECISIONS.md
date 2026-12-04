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

## Greed

The pairs keep, of each parent's valid children, the 5 allowing the fewest structures and every child tied
with the fifth (`greed=5`, `greedmode=:parent`, `ties=:keep`). Under `:parent` greed, what a parent keeps
does not depend on the others, so raising `greed` or `maxpolys`, or going from `:break` to `:keep`, keeps a
superset, and the larger search can extend the smaller (`extend_designs_target_vmf`), running only what it
did not.

Even so, the kept systems grow 2–2.5× per level: 1, 5, 24, 96, 280, 698, 1668, 3965, 4932 in 6+6 (2, 37)
at maxpolys 4000, 317 min. `:legacy` greed 10, the search before vertex-merged forms, grew up to tenfold
per level.

Ties at the cut are common: 12% (6+6) to 34% (4+4) of parents with more than 5 valid children. The rules
tried:

| Ties | Rule | Problem |
|---|---|---|
| by creation (until d91754e) | order the children were made in | depends on how species are numbered, so a mirror image could keep different children |
| `:break` | fewest bonds, then a canonical-graph hash | invariant, but the hash picks arbitrarily; did worse than creation order in (3, 7) and (37, 39) of 1,490 5-6 and 6-6 searches |
| `:keep` (default) | keep every tied child | none; 1.46× (5-6) and 1.50× (6-6) the systems of `:break` |

At greed 5 and maxpolys 8000, `:keep` never did worse than `:break`. It found one species fewer in 5 of
1,490 searches, including (3, 7) and (37, 39), which recover the creation-order result, and fewer
structures in 31 more. Extending from `:break` ran a third of a fresh search's enumerations.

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

A Slurm array of single-threaded tasks, each running a chunk of a class into its own file
(`chunk_family`, `merge_chunks!`), goes further: the searches share nothing but the results folder, so
nothing is gained by running them in one process, and each task has a heap of its own. Every `n`th key of
the class goes to a chunk, so that neighboring keys, which cost alike, spread over the chunks. A warm-started
class runs both its phases in each chunk, since whether a target's warm start misses depends on it alone.
A large one runs better in two arrays, one per phase (`phase=warm`, `phase=full`, `missed_family`), merged
in between. The warm starts gain little from threads, best first (1.4 times on 8 threads, 4-7 (4, 8),
laptop), and a full search much (4.7 times), but in one array a task of several threads would leave most
of them idle through its few warm starts, one per thread, waiting on the slowest. So the warm starts run
on one thread per task and the full searches on several, one at a time (`searches=1`). The full searches
go to the chunks costliest first, as predicted by the enumerations of the two singles' searches
(`paircost`), so that each chunk gets a share of the slow ones and runs them first rather than ending on
one: over the full searches of 6-6 and 5-6 and the misses of 4-7, the predicted costliest fifth held about
45% of the time, against 49-54% for the costliest fifth by time.
A task must have the memory of its largest search, where threads in one process share theirs, so each
search's line in the log gives its process's peak memory.

## Warm start: `:cross`, best-first, with a budget

`warmstart_designs_target_vmf` starts from the lowest levels of searches for a partition of the targets,
instead of from the seed, and, with `witness=true`, stops at a witness, a valid system at or below the floor,
the largest of the parts' fewest species. On polyomino pairs, 4-4 to 6-6, `:cross` merges suffice: `:all`
found a witness in exactly the same pairs, at 1.05-1.17× the time from 4-5 up (for pairs only; for larger
target sets the fewest species can lie below the floor). Every witness had the full search's fewest species,
and trying the warm start first, with the full search only where it misses, settles a whole class in 4-66% of
the full search's time best-first, 48-229% breadth-first. A miss is slow, the warm start lacking the rejected
forms the full search prunes with (as diagnosed on 6-6 (6, 42)), so best-first takes one, `budget=N`, counted
in enumerations so as not to depend on the machine: 500 lost no hit, and brings 6-6 to 16%. Evidence in
`decisions/warmstart/README.md`; the scripts, data and outputs at the tag `warmstart-bench`.

The warm start was motivated by the slowest full searches ending at their floor disproportionately often: over
every saved pair search of 4-5 to 6-6, 89-100% of each class's slowest 10% did, against 18-57% of its fastest
10% and 52-76% of all. It is a shortcut to witnessing that result in those searches.

## Storage

A search's output is stored compactly (`compact_output`): each system as the merge that makes its first
form from its first parent's, rebuilt merge by merge, and the failed records the same way, with fields only
for the records that have a value. Every saved search was checked to decode back exactly, and the
regression test checks the round trip. All 6+6 pairs take about 108 MB.

The searches keep everything needed to extend them (`extend_designs_target_vmf`): every evaluated record's
outcome, so that raising `greed`, `maxpolys` or `maxsize` later costs only what the old search did not
evaluate.
