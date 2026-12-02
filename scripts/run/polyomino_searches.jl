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
### `ties=keep` from `ties=break`, or a larger greed or maxpolys. Defining `RUN = false` before including
### this file only defines everything. See scripts/slurm for running on a cluster.

include("../lib/classes/polyominoes.jl")
include("../lib/runclasses.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

# The command line's name=value settings of the searches, its number of processes, the folder of the
# searches it extends, if any, and its classes.
function _parseargs(args)
    sets = [Symbol(name) => value for (name, value) in (split(a, '='; limit=2) for a in args if occursin('=', a))]
    procs, prior = 1, nothing
    overrides = Pair{Symbol,Any}[]
    for (name, value) in sets
        if name == :procs
            procs = parse(Int, value)
        elseif name == :prior
            isdir(value) || throw(ArgumentError("prior=$value is not a folder"))
            prior = abspath(value)
        elseif name == :ties
            value in ("break", "keep") || throw(ArgumentError("ties must be break or keep, not $value"))
            push!(overrides, name => Symbol(value))
        elseif name in (:maxsize, :maxpolys, :greed)
            push!(overrides, name => (value == "nothing" ? nothing : parse(Int, value)))
        else
            throw(ArgumentError("only maxsize, maxpolys, greed, ties, procs and prior can be set, not $name"))
        end
    end
    classes = parseclass.(filter(a -> !occursin('=', a), args))
    return NamedTuple(overrides), procs, prior, isempty(classes) ? CLASSES : classes
end
const OVERRIDES, PROCS, PRIOR, ARG_CLASSES = _parseargs(ARGS)

const POLY_SINGLES = merge((; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true), OVERRIDES)
const POLY_PAIRS = merge((; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true, ties=:keep), OVERRIDES)
const POLYOMINOES = polyomino_family(class -> length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)

# The class's file in the results folder `dir`, as `load_classfile` reads it, for `prior=`.
priorclass(dir, class) = load_classfile(joinpath(dir, relpath(classfile(class...), DATA_DIR)))

function run_all(classes=ARG_CLASSES; procs=PROCS, prior=PRIOR)
    println("Singles: $POLY_SINGLES\nPairs: $POLY_PAIRS\nData: $DATA_DIR")
    isnothing(prior) || println("Extending the searches in $prior")
    family = isnothing(prior) ? POLYOMINOES : merge(POLYOMINOES, (; prior=class -> priorclass(prior, class)))
    if procs > 1
        start_workers(procs, [joinpath(@__DIR__, "..", "lib", "classes", "polyominoes.jl"), joinpath(@__DIR__, "..", "lib", "runclasses.jl")])
        println("Searches on $(nworkers()) processes of $(remotecall_fetch(Threads.nthreads, first(workers()))) threads")
    end
    save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    run_classes(family, classes)
end

(@isdefined(RUN) && !RUN) || run_all()
