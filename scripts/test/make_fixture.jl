### Makes fixture.jld2, the searches runtests.jl compares against: the singles of 4 and 5 cells and the pairs
### of 4 and 4, as run/polyomino_searches.jl runs them, compact, with their stats. Remake it only when the
### search's results are meant to change, and say why in the commit.
###     julia --project=scripts -t auto scripts/test/make_fixture.jl

RUN = false
include("../run/polyomino_searches.jl")

const FIXTURE_CLASSES = [(4,), (5,), (4, 4)]

function make_fixture(path=joinpath(@__DIR__, "fixture.jld2"))
    results, stats, params = Dict{Any,Any}(), Dict{Any,Any}(), Dict{Any,Any}()
    for class in FIXTURE_CLASSES, key in classkeys(class...)
        mirrorkey(class..., key) < key && continue
        ps = POLYOMINOES.params(class)
        st = Dict{Symbol,Real}()
        out = create_designs_target_vmf(classtargets(class..., key), UnitSquare; ps..., stats=st)
        results[(class, key)] = compact_output(out)
        stats[(class, key)] = filter(((k, _),) -> !startswith(string(k), "time_"), st)
        params[(class, key)] = ps
    end
    jldsave(path; results, stats, params)
    println("saved ", length(results), " searches to ", path)
end

(@isdefined(MAKE) && !MAKE) || make_fixture()
