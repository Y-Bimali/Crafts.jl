### Regression test of the search and its storage, against fixture.jld2, see make_fixture.jl:
### - every search of the fixture, run again, gives the same compact output and counts,
### - a compact output expands and compacts back to itself,
### - extending a search with a larger greed gives what a fresh search with it does, reusing its outcomes,
###   and so does extending one between the tie rules, both ways,
### - a mirror image's search, carried over from its image's, is what a fresh search of it finds,
### - a warm start, whole or cut short by a budget, decodes back to itself, and extending from it gives the
###   fresh search,
### - a class run on worker processes is saved as one run on threads is.
###     julia --project=scripts -t auto scripts/test/runtests.jl

using Test
RUN = false
include("../run/polyomino_searches.jl")

const FIXTURE = load(joinpath(@__DIR__, "fixture.jld2"))
const NOTIME = k -> !startswith(string(k), "time_")

@testset "polyomino searches" begin
    @testset "rerun $(classlabel(class)) $key" for ((class, key), c) in sort!(collect(FIXTURE["results"]); by=first)
        st = Dict{Symbol,Real}()
        out = create_designs_target_vmf(classtargets(class..., key), UnitSquare; FIXTURE["params"][(class, key)]..., stats=st)
        @test isequal(compact_output(out), c)
        @test filter(((k, _),) -> NOTIME(k), st) == FIXTURE["stats"][(class, key)]
        @test isequal(compact_output(expand_output(c, classtargets(class..., key))), c)
    end

    @testset "extend $key" for key in [(1, 2), (2, 6)]
        class, targets = (4, 4), classtargets(4, 4, key)
        ps = FIXTURE["params"][(class, key)]
        prior = expand_output(FIXTURE["results"][(class, key)], targets; params=ps)
        bigger = (; ps..., greed=ps.greed + 2)
        st = Dict{Symbol,Real}()
        ext = extend_designs_target_vmf(prior, targets, UnitSquare; bigger..., stats=st)
        @test isequal(compact_output(ext), compact_output(create_designs_target_vmf(targets, UnitSquare; bigger...)))
        @test st[:cached] > 0 && st[:enumerations_run] < st[:enumerations]
    end

    # Between the tie rules, both ways: `:keep` from `:break` runs only what that did not, and `:break` from
    # `:keep` runs only the few records `:keep` pruned unevaluated, below an undesignable record `:break`
    # does not have (7 of 753 in (2, 6)).
    @testset "ties of $key" for key in [(1, 2), (2, 6)]
        class, targets = (4, 4), classtargets(4, 4, key)
        ps = FIXTURE["params"][(class, key)]
        kept = FIXTURE["results"][(class, key)]
        broken = create_designs_target_vmf(targets, UnitSquare; ps..., ties=:break)
        st = Dict{Symbol,Real}()
        prior = expand_output(compact_output(broken), targets; params=(; ps..., ties=:break))
        ext = extend_designs_target_vmf(prior, targets, UnitSquare; ps..., stats=st)
        @test isequal(compact_output(ext), kept)
        @test st[:cached] > 0 && st[:enumerations_run] < st[:enumerations]
        st = Dict{Symbol,Real}()
        rebuilt = extend_designs_target_vmf(expand_output(kept, targets; params=ps), targets, UnitSquare; ps...,
                                            ties=:break, stats=st)
        @test isequal(compact_output(rebuilt), compact_output(broken))
        @test st[:enumerations_run] < st[:enumerations] / 20
    end

    # The search of a mirror image, carried over from its image's: every system the mirror image of the
    # image's, and the systems and those kept as a fresh search of the mirror image finds them.
    @testset "mirror of $key" for key in [(1, 3), (2, 6)]
        ps = FIXTURE["params"][((4, 4), key)]
        mk = mirrorkey(4, 4, key)
        saved = Dict{String,Any}("results" => Dict{Any,Any}(key => FIXTURE["results"][((4, 4), key)]),
                                 "params" => Dict{Any,Any}(key => ps), "mirrors" => Dict{Any,Any}(mk => key))
        source = result(saved, (4, 4), key)
        carried = result(saved, (4, 4), mk)
        @test all(Crafts._canonicalforms(c)[1] == Crafts._canonicalforms(s)[2] for (c, s) in zip(carried.systems, source.systems))
        fresh = create_designs_target_vmf(classtargets(4, 4, mk), UnitSquare; ps...)
        graphs(o, which) = Set(first(Crafts._canonicalforms(r)) for (r, e) in zip(o.systems, o.expanded) if which(e))
        @test graphs(carried, _ -> true) == graphs(fresh, _ -> true)
        @test graphs(carried, identity) == graphs(fresh, identity)
    end

    # A warm start from the singles' searches: its compact form decodes back to it, and a full search
    # extended from it is the fresh one, whole or cut short by a budget, which stops it within the
    # enumerations already under way.
    @testset "warm start $key" for key in [(1, 3), (2, 6)]
        class, targets = (4, 4), classtargets(4, 4, key)
        ps = FIXTURE["params"][(class, key)]
        part(i) = (targets=[i], out=expand_output(FIXTURE["results"][((4,), key[i])], classtargets(4, key[i]);
                                                  params=FIXTURE["params"][((4,), key[i])]))
        parts = [part(1), part(2)]
        roundtrip(ws) = isequal(compact_warmstart(expand_warmstart(compact_warmstart(ws), targets; params=ws.params)),
                                compact_warmstart(ws))
        st = Dict{Symbol,Real}()
        whole = warmstart_designs_target_vmf(targets, parts, UnitSquare; ps..., witness=false, stats=st)
        @test !whole.cutoff && roundtrip(whole)
        @test isequal(compact_output(extend_designs_target_vmf(whole, targets, UnitSquare; ps...)), FIXTURE["results"][(class, key)])
        for order in (:breadth, :best)
            sb = Dict{Symbol,Real}()
            cut = warmstart_designs_target_vmf(targets, parts, UnitSquare; ps..., order, budget=0, stats=sb)
            @test cut.cutoff && get(sb, :enumerations, 0) == 0 && isnothing(cut.witness) && roundtrip(cut)
            @test isequal(compact_output(extend_designs_target_vmf(cut, targets, UnitSquare; ps...)), FIXTURE["results"][(class, key)])
        end
        sb = Dict{Symbol,Real}()
        half = warmstart_designs_target_vmf(targets, parts, UnitSquare; ps..., witness=false, budget=st[:enumerations] ÷ 2, stats=sb)
        @test st[:enumerations] ÷ 2 <= sb[:enumerations] <= st[:enumerations] && roundtrip(half)
        @test isequal(compact_output(extend_designs_target_vmf(half, targets, UnitSquare; ps...)), FIXTURE["results"][(class, key)])
    end

    @testset "worker processes" begin
        dir = mktempdir()
        family(name) = merge(POLYOMINOES, (; file=class -> joinpath(dir, "$name.jld2"), stopfile=joinpath(dir, "STOP")))
        threads = redirect_stdout(() -> run_class!(family("threads"), (5,)), devnull)
        start_workers(2, [joinpath(@__DIR__, "..", "lib", "classes", "polyominoes.jl"), joinpath(@__DIR__, "..", "lib", "runclasses.jl")])
        procs = redirect_stdout(() -> run_class!(family("workers"), (5,)), devnull)
        rmprocs(workers())
        ks = keys(threads["results"])
        @test procs["runs"][end]["workers"] == 2 && Set(keys(procs["results"])) == Set(ks)
        @test all(isequal(procs["results"][k], threads["results"][k]) for k in ks)
        @test all(filter(((s, _),) -> NOTIME(s), procs["stats"][k]) == filter(((s, _),) -> NOTIME(s), threads["stats"][k]) for k in ks)
    end
end
