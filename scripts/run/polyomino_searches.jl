### Runs the polyomino searches of lib/classes/polyominoes.jl: every one-sided polyomino of 4 to 8 cells as a
### single target, and every pair of two distinct ones, by default capped at maxsize 50 and maxpolys 4000, the
### singles without greed and the pairs with greed 5 under `:parent` greed. The classes run in the order of
### `CLASSES`: the singles, the pairs of equal sizes, then the others by total size. The singles of 9 cells
### run only when named, as `9`. See `run_class!` for saving,
### resuming and stopping, and for the `!!!` reports of LP anomalies in the log.
###
### Run from Crafts.jl:
###     julia --project=scripts -t auto scripts/run/polyomino_searches.jl [maxpolys=8000 ...] [5 4-5 ...]
### naming classes to run only those, in that order, and `maxsize`, `maxpolys` or `greed` (a number or
### `nothing`) as name=value to change them for every class run. `procs=N` runs the searches on N worker
### processes, which share out Julia's threads, each with its own memory and garbage collector, see
### `start_workers`: with many threads, a collection in one process of them all stalls every thread, so use
### about one process per 16 threads. Defining `RUN = false` before including this file only defines
### everything. See scripts/slurm for running on a cluster.

include("../lib/classes/polyominoes.jl")
include("../lib/runclasses.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

# The command line's name=value settings of the searches, its number of processes, and its classes.
function _parseargs(args)
    sets = [Symbol(name) => value for (name, value) in (split(a, '='; limit=2) for a in args if occursin('=', a))]
    procs = 1
    overrides = Pair{Symbol,Any}[]
    for (name, value) in sets
        name == :procs && (procs = parse(Int, value); continue)
        name in (:maxsize, :maxpolys, :greed) ||
            throw(ArgumentError("only maxsize, maxpolys, greed and procs can be set, not $name"))
        push!(overrides, name => (value == "nothing" ? nothing : parse(Int, value)))
    end
    classes = parseclass.(filter(a -> !occursin('=', a), args))
    return NamedTuple(overrides), procs, isempty(classes) ? CLASSES : classes
end
const OVERRIDES, PROCS, ARG_CLASSES = _parseargs(ARGS)

const POLY_SINGLES = merge((; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true), OVERRIDES)
const POLY_PAIRS = merge((; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true), OVERRIDES)
const POLYOMINOES = polyomino_family(class -> length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)

function run_all(classes=ARG_CLASSES; procs=PROCS)
    println("Singles: $POLY_SINGLES\nPairs: $POLY_PAIRS\nData: $DATA_DIR")
    if procs > 1
        start_workers(procs, [joinpath(@__DIR__, "..", "lib", "classes", "polyominoes.jl"), joinpath(@__DIR__, "..", "lib", "runclasses.jl")])
        println("Searches on $(nworkers()) processes of $(remotecall_fetch(Threads.nthreads, first(workers()))) threads")
    end
    save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    run_classes(POLYOMINOES, classes)
end

(@isdefined(RUN) && !RUN) || run_all()
