### Runs the polyomino searches of lib/classes/polyominoes.jl: every one-sided polyomino of 4 to 8 cells as a
### single target, and every pair of two distinct ones, capped at maxsize 50 and maxpolys 4000, the singles
### without greed and the pairs with greed 5 under `:parent` greed. The classes run in the order of `CLASSES`:
### the singles, the pairs of equal sizes, then the others by total size. See `run_class!` for saving,
### resuming and stopping, and for the `!!!` reports of LP anomalies in the log.
###
### Run from Crafts.jl:
###     julia --project=scripts -t auto scripts/run/polyomino_searches.jl [5 4-5 ...]
### naming classes to run only those, in that order. Defining `RUN = false` before including this file only
### defines everything.

include("../lib/classes/polyominoes.jl")
include("../lib/runclasses.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

const POLY_SINGLES = (; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true)
const POLY_PAIRS = (; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true)
const POLYOMINOES = polyomino_family(class -> length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)

function run_all(classes=isempty(ARGS) ? CLASSES : parseclass.(ARGS))
    jldsave(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    run_classes(POLYOMINOES, classes)
end

(@isdefined(RUN) && !RUN) || run_all()
