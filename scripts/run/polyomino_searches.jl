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
### or `-B` leaving that end open, as in `lowest=4-`. Defining `RUN = false` before including this file only
### defines everything. See scripts/slurm for running on a cluster.

include("../lib/classes/polyominoes.jl")
include("../lib/runclasses.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

# The command line's name=value settings of the searches, its number of processes, the folder of the
# searches it extends, if any, and its classes.
function _parseargs(args)
    sets = [Symbol(name) => value for (name, value) in (split(a, '='; limit=2) for a in args if occursin('=', a))]
    procs, prior, lowest = 1, nothing, nothing
    overrides = Pair{Symbol,Any}[]
    for (name, value) in sets
        if name == :procs
            procs = parse(Int, value)
        elseif name == :prior
            isdir(value) || throw(ArgumentError("prior=$value is not a folder"))
            prior = abspath(value)
        elseif name == :lowest
            a, b = occursin('-', value) ? split(value, '-'; limit=2) : (value, value)
            lowest = (isempty(a) ? 0 : parse(Int, a)):(isempty(b) ? typemax(Int) : parse(Int, b))
        elseif name == :ties
            value in ("break", "keep") || throw(ArgumentError("ties must be break or keep, not $value"))
            push!(overrides, name => Symbol(value))
        elseif name in (:maxsize, :maxpolys, :greed)
            push!(overrides, name => (value == "nothing" ? nothing : parse(Int, value)))
        else
            throw(ArgumentError("only maxsize, maxpolys, greed, ties, procs, prior and lowest can be set, not $name"))
        end
    end
    isnothing(lowest) || !isnothing(prior) || throw(ArgumentError("lowest= needs prior="))
    classes = parseclass.(filter(a -> !occursin('=', a), args))
    return NamedTuple(overrides), procs, prior, lowest, isempty(classes) ? CLASSES : classes
end
const OVERRIDES, PROCS, PRIOR, LOWEST, ARG_CLASSES = _parseargs(ARGS)

const POLY_SINGLES = merge((; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true), OVERRIDES)
const POLY_PAIRS = merge((; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true, ties=:keep), OVERRIDES)
const POLYOMINOES = polyomino_family(class -> length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)

# The class's file in the results folder `dir`, as `load_classfile` reads it, for `prior=`.
priorclass(dir, class) = load_classfile(joinpath(dir, relpath(classfile(class...), DATA_DIR)))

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

function run_all(classes=ARG_CLASSES; procs=PROCS, prior=PRIOR, lowest=LOWEST)
    println("Singles: $POLY_SINGLES\nPairs: $POLY_PAIRS\nData: $DATA_DIR")
    isnothing(prior) || println("Extending the searches in $prior")
    family = isnothing(prior) ? POLYOMINOES : merge(POLYOMINOES, (; prior=class -> priorclass(prior, class)))
    if !isnothing(lowest)
        a, b = first(lowest), last(lowest)
        println("Only those whose prior search found a system of ",
                b == typemax(Int) ? "at least $a" : a == 0 ? "at most $b" : "$a to $b", " species at fewest")
        family = merge(family, (; keys=class -> lowestkeys(prior, class, lowest)))
    end
    if procs > 1
        start_workers(procs, [joinpath(@__DIR__, "..", "lib", "classes", "polyominoes.jl"), joinpath(@__DIR__, "..", "lib", "runclasses.jl")])
        println("Searches on $(nworkers()) processes of $(remotecall_fetch(Threads.nthreads, first(workers()))) threads")
    end
    save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    run_classes(family, classes)
end

(@isdefined(RUN) && !RUN) || run_all()
