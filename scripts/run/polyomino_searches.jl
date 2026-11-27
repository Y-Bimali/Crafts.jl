### Runs the polyomino searches of lib/classes/polyominoes.jl: every one-sided polyomino of 4 to 8 cells as a
### single target, and every pair of two distinct ones, by default capped at maxsize 50 and maxpolys 4000,
### the singles without greed and the pairs with greed 5 under `:parent` greed. The classes run in the order of `CLASSES`:
### the singles, the pairs of equal sizes, then the others by total size. See `run_class!` for saving,
### resuming and stopping, and for the `!!!` reports of LP anomalies in the log.
###
### Run from Crafts.jl:
###     julia --project=scripts -t auto scripts/run/polyomino_searches.jl [maxpolys=8000 ...] [5 4-5 ...]
### naming classes to run only those, in that order, and `maxsize`, `maxpolys` or `greed` (a number or
### `nothing`) as name=value to change them for every class run. Defining `RUN = false` before including
### this file only defines everything. See scripts/slurm for running on a cluster.

include("../lib/classes/polyominoes.jl")
include("../lib/runclasses.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

# The command line's name=value arguments, and its classes.
function _parseargs(args)
    sets = filter(a -> occursin('=', a), args)
    overrides = map(sets) do a
        name, value = split(a, '='; limit=2)
        Symbol(name) in (:maxsize, :maxpolys, :greed) ||
            throw(ArgumentError("only maxsize, maxpolys and greed can be set, not $name"))
        Symbol(name) => (value == "nothing" ? nothing : parse(Int, value))
    end
    classes = parseclass.(filter(a -> !occursin('=', a), args))
    return NamedTuple(overrides), isempty(classes) ? CLASSES : classes
end
const OVERRIDES, ARG_CLASSES = _parseargs(ARGS)

const POLY_SINGLES = merge((; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true), OVERRIDES)
const POLY_PAIRS = merge((; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true), OVERRIDES)
const POLYOMINOES = polyomino_family(class -> length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)

function run_all(classes=ARG_CLASSES)
    println("Singles: $POLY_SINGLES\nPairs: $POLY_PAIRS\nData: $DATA_DIR")
    jldsave(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    run_classes(POLYOMINOES, classes)
end

(@isdefined(RUN) && !RUN) || run_all()
