### Runs the polyomino searches of lib/classes/polyominoes.jl: every one-sided polyomino of 4 to 8 cells as a
### single target, and every pair of two distinct ones, by default capped at maxsize 50 and maxpolys 4000, the
### singles without greed and the pairs with greed 5 under `:parent` greed, keeping all ties. The classes run
### in the order of `CLASSES`: the singles, the pairs of equal sizes, then the others by total size. The
### singles of 9 cells run only when named, as `9`. See `run_class!` for saving, resuming and stopping, and
### for the `!!!` reports of LP anomalies in the log.
###
### Run from Crafts.jl:
###     julia --project=scripts -t auto scripts/run/polyomino_searches.jl [maxpolys=8000 ...] [5 4-5 ...]
### naming classes to run only those, in that order, and `maxsize`, `maxpolys` or `greed` (a number or
### `nothing`) as name=value to change them for every class run. `procs=N` runs the searches on N worker
### processes, which share out Julia's threads, each with its own memory and garbage collector, see
### `start_workers`: with many threads, a collection in one process of them all stalls every thread, so use
### about one process per 16 threads. `ties=break` breaks greed's ties by bonds then graph, rather than
### keeping every child tied with the last kept on the number of structures, see `_select_children`.
### `prior=FOLDER` extends each search from the same class's search in FOLDER, a results folder as
### CRAFTS_DATA names one, rather than starting afresh: it reuses what that one evaluated, see
### `extend_designs_target_vmf`, for a run whose searches keep a superset of what those kept, as with
### `ties=keep` from `ties=break`, or a larger greed or maxpolys. With it, `lowest=A-B` runs only the
### searches whose search in FOLDER, or its mirror image's, found a system of A to B species at fewest, `A-`
### or `-B` leaving that end open, as in `lowest=4-`. `warmstart=B parts=FOLDER` runs each class of pairs
### warm started, see `run_warmstarted!`: a warm start of every pair from the searches of its two polyominoes
### in the singles' files of FOLDER, `:cross`, best first, stopping at a witness or after B enumerations
### (`nothing` for no budget), saved to pairs-n1-n2-warmstart.jld2, then the full search of only the pairs it
### found no witness for, to pairs-n1-n2.jld2. With `phase=warm` it runs only the warm starts, with `phase=full`
### only those full searches, read from the warm starts' file, which must be whole, and ordered costliest
### first as the singles' searches predict, see `paircost`: the two phases then run as separate jobs, each
### chunked and merged on its own, with an N of its own. `chunk=I/N` runs only chunk I of N of each class,
### in a file of its own, see `chunk_family`, as the tasks of a Slurm array do; once every chunk is done, the
### same command with `merge=N` in place of `chunk=I/N` makes the class files of them, searching nothing, see
### `merge_chunks!`. `searches=M` runs at most M full searches at once in each process, each then using the
### threads left for its evaluations, which a full search gains from, about 4.7 times faster on 8 threads
### than on 1 (4-7 (4, 8), laptop), where a warm start, best first, gains little (1.4 times), so warm starts
### still run one per thread. Defining `RUN = false` before including this file only defines everything.
### See scripts/slurm for running on a cluster.

include("../lib/classes/polyominoes.jl")
include("../lib/runclasses.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

# The command line's name=value settings of the searches, its number of processes, the folder of the
# searches it extends, if any, and its classes.
function _parseargs(args)
    sets = [Symbol(name) => value for (name, value) in (split(a, '='; limit=2) for a in args if occursin('=', a))]
    procs, prior, lowest, budget, parts, chunk, nmerge, searches, phase = 1, nothing, nothing, false, nothing, nothing, nothing, nothing, nothing
    overrides = Pair{Symbol,Any}[]
    for (name, value) in sets
        if name == :procs
            procs = parse(Int, value)
        elseif name == :prior
            isdir(value) || throw(ArgumentError("prior=$value is not a folder"))
            prior = abspath(value)
        elseif name == :parts
            isdir(value) || throw(ArgumentError("parts=$value is not a folder"))
            parts = abspath(value)
        elseif name == :warmstart
            budget = value == "nothing" ? nothing : parse(Int, value)
        elseif name == :chunk
            i, n = parse.(Int, split(value, '/'))
            1 <= i <= n || throw(ArgumentError("chunk=$value: not chunk I of N, 1 <= I <= N"))
            chunk = (i, n)
        elseif name == :merge
            nmerge = parse(Int, value)
        elseif name == :phase
            value in ("warm", "full") || throw(ArgumentError("phase must be warm or full, not $value"))
            phase = Symbol(value)
        elseif name == :searches
            searches = parse(Int, value)
            searches >= 1 || throw(ArgumentError("searches=$value: at least 1"))
        elseif name == :lowest
            a, b = occursin('-', value) ? split(value, '-'; limit=2) : (value, value)
            lowest = (isempty(a) ? 0 : parse(Int, a)):(isempty(b) ? typemax(Int) : parse(Int, b))
        elseif name == :ties
            value in ("break", "keep") || throw(ArgumentError("ties must be break or keep, not $value"))
            push!(overrides, name => Symbol(value))
        elseif name in (:maxsize, :maxpolys, :greed)
            push!(overrides, name => (value == "nothing" ? nothing : parse(Int, value)))
        else
            throw(ArgumentError("only maxsize, maxpolys, greed, ties, procs, prior, lowest, warmstart, parts, " *
                                "chunk, merge, searches and phase can be set, not $name"))
        end
    end
    isnothing(lowest) || !isnothing(prior) || throw(ArgumentError("lowest= needs prior="))
    # `budget` false: no warm start.
    warm = budget !== false
    warm == !isnothing(parts) || throw(ArgumentError("warmstart= and parts= go together"))
    warm && !isnothing(prior) && throw(ArgumentError("warmstart= cannot extend a prior= run"))
    classes = parseclass.(filter(a -> !occursin('=', a), args))
    isempty(classes) && (classes = CLASSES)
    warm && any(c -> length(c) == 1, classes) && throw(ArgumentError("warmstart= runs pairs only: name them"))
    isnothing(chunk) || isnothing(nmerge) || throw(ArgumentError("chunk= runs a chunk, merge= merges them: not both"))
    isnothing(phase) || warm || throw(ArgumentError("phase= needs warmstart= and parts="))
    phase == :warm && !isnothing(searches) && throw(ArgumentError("searches= is for full searches, not phase=warm"))
    return NamedTuple(overrides), procs, prior, lowest, budget, parts, chunk, nmerge, searches, phase, classes
end
const OVERRIDES, PROCS, PRIOR, LOWEST, BUDGET, PARTS, CHUNK, MERGE, SEARCHES, PHASE, ARG_CLASSES = _parseargs(ARGS)

const POLY_SINGLES = merge((; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true), OVERRIDES)
const POLY_PAIRS = merge((; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true, ties=:keep), OVERRIDES)
const POLYOMINOES = polyomino_family(class -> length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)

# The class's file in the results folder `dir`, as `load_classfile` reads it, for `prior=`.
priorclass(dir, class) = load_classfile(classfile_in(dir, class))

# The warm starts of the pairs of a run with `warmstart=` and `parts=`: their keywords are those of the full
# search, `POLY_PAIRS`, and `warmstart`, those of the warm start itself, its budget `budget`.
warmstart_family(budget, dir) =
    merge(POLYOMINOES, (; file=class -> warmstartfile(class...),
                          params=class -> (; POLY_PAIRS..., warmstart=(; merges=:cross, witness=true, order=:best, budget)),
                          parts=(class, key) -> pairparts(dir, class, key)))

# The parts of the warm start of the pair `key` of `class`: each polyomino's search as a single target, in
# the singles' files of `dir`, see `_warmstart_here`.
function pairparts(dir, class, key)
    part(t, n, i) = (; targets=[t], file=classfile_in(dir, (n,)), key=i,
                       targetsof=Dict(k => classtargets(n, k) for k in (i, mirrorkey(n, i))))
    return [part(t, class[t], key[t]) for t in 1:2]
end

# The predicted cost of the full search of a pair of `class`, a function of its key: the enumerations of
# its two polyominoes' searches in the singles' files of `dir`, summed over their levels and added, for
# `phase=full`. Over the full searches of 6-6, 5-6 and the misses of 4-7, its rank correlates with their
# time's at 0.61 to 0.67, and the fifth it ranks costliest holds about 45% of their time, the costliest fifth
# by time 49-54%.
function paircost(dir, class)
    function enumerations(n)
        saved = load_classfile(classfile_in(dir, (n,)))
        row = findfirst(==("enumerations"), saved["levelkeys"])
        return i -> sum(saved["levels"][get(saved["mirrors"], i, i)][row, :])
    end
    e = Dict(n => enumerations(n) for n in unique(class))
    return key -> e[class[1]](key[1]) + e[class[2]](key[2])
end

# Check, before running, that the singles' files of `dir` have a search of every polyomino in `classes`.
function checkparts(dir, classes)
    for n in unique(n for class in classes for n in class)
        path = classfile_in(dir, (n,))
        isfile(path) || error("parts=$dir has no $(relpath(path, dir))")
        saved = load_classfile(path)
        lacking = [i for i in classkeys(n) if !haskey(saved["results"], get(saved["mirrors"], i, i))]
        isempty(lacking) || error("$path has no search of $(length(lacking)) singles, $(first(lacking)) first")
    end
end

# The fewest species of a system in each search of a class file, `saved`, by key, read from its levels.
function lowest_by_key(saved)
    lk = saved["levelkeys"]
    sp, out = findfirst(==("species"), lk), findfirst(==("output"), lk)
    return Dict(key => minimum(lv[sp, l] for l in axes(lv, 2) if lv[out, l] > 0) for (key, lv) in saved["levels"])
end

# The keys of a class whose search in the results folder `dir`, the one of a key and its mirror image's
# whose key comes first, found a system of a number of species in `range` at fewest, for `lowest=`.
function lowestkeys(dir, class, range)
    lows = lowest_by_key(priorclass(dir, class))
    return [key for key in classkeys(class...) if lows[min(key, mirrorkey(class..., key))] in range]
end

function run_all(classes=ARG_CLASSES; procs=PROCS, prior=PRIOR, lowest=LOWEST, budget=BUDGET, parts=PARTS,
                 chunk=CHUNK, nmerge=MERGE, searches=SEARCHES, phase=PHASE)
    println("Singles: $POLY_SINGLES\nPairs: $POLY_PAIRS\nData: $DATA_DIR")
    isnothing(prior) || println("Extending the searches in $prior")
    warmstart = isnothing(parts) ? nothing : warmstart_family(budget, parts)
    if !isnothing(warmstart)
        isnothing(nmerge) && checkparts(parts, classes)
        println("Warm started from the singles in $parts, with a budget of ",
                isnothing(budget) ? "no limit" : "$budget enumerations")
    end
    family = isnothing(prior) ? POLYOMINOES : merge(POLYOMINOES, (; prior=class -> priorclass(prior, class)))
    if !isnothing(lowest)
        a, b = first(lowest), last(lowest)
        println("Only those whose prior search found a system of ",
                b == typemax(Int) ? "at least $a" : a == 0 ? "at most $b" : "$a to $b", " species at fewest")
        family = merge(family, (; keys=class -> lowestkeys(prior, class, lowest)))
    end
    if phase == :warm
        println("Only the warm starts")
        family, warmstart = warmstart, nothing
    elseif phase == :full
        println("Only the full searches of the pairs the warm starts missed, costliest first")
        family, warmstart = missed_family(family, warmstart, classes;
                                           cost=isnothing(nmerge) ? class -> paircost(parts, class) : nothing), nothing
    end
    if !isnothing(nmerge)
        println("Merging the $nmerge chunks of each class")
        foreach(class -> isnothing(warmstart) ? merge_chunks!(family, class, nmerge) :
                                                merge_warmstarted!(family, warmstart, class, nmerge), classes)
        return
    end
    if !isnothing(searches)
        println("At most $searches full searches at once in each process")
        family = merge(family, (; searches))
    end
    if !isnothing(chunk)
        println("Chunk $(chunk[1]) of $(chunk[2]) of each class")
        family = chunk_family(family, chunk...)
        isnothing(warmstart) || (warmstart = chunk_family(warmstart, chunk...))
    end
    if procs > 1
        start_workers(procs, [joinpath(@__DIR__, "..", "lib", "classes", "polyominoes.jl"), joinpath(@__DIR__, "..", "lib", "runclasses.jl")])
        println("Searches on $(nworkers()) processes of $(remotecall_fetch(Threads.nthreads, first(workers()))) threads")
    end
    save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    run_classes(family, classes; warmstart)
end

(@isdefined(RUN) && !RUN) || run_all()
