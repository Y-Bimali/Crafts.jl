### Regression test of the search and its storage, against fixture.jld2, see make_fixture.jl:
### - every search of the fixture, run again, gives the same compact output and counts,
### - a compact output expands and compacts back to itself,
### - extending a search with a larger greed gives what a fresh search with it does, reusing its outcomes,
###   and so does extending one between the tie rules, both ways,
### - a mirror image's search, carried over from its image's, is what a fresh search of it finds,
### - a warm start, whole or cut short by a budget, decodes back to itself, and extending from it gives the
###   fresh search,
### - a record a stopped best-first evaluation left unevaluated is not taken for a failed one,
### - a class run warm started runs the full search on exactly the pairs its warm starts missed,
### - a class run in chunks, plain or warm started, merges into the file a whole run makes,
### - a class run warm started in two phases apart, each in chunks, runs the full searches of exactly the pairs
###   the merged warm starts missed, costliest first by the singles' searches,
### - a class run one search at a time gives the same searches,
### - a class run on worker processes is saved as one run on threads is.
###     julia --project=scripts -t auto scripts/test/runtests.jl

using Test
RUN = false
include("../run/polyomino_searches.jl")

const FIXTURE = load(joinpath(@__DIR__, "fixture.jld2"))
const NOTIME = k -> !startswith(string(k), "time_")

# A results folder in `dir` holding the fixture's singles of 4 cells as a class file, for warm starts' parts,
# each search's enumerations, for `paircost`, made up: as many as its key.
function fixture_parts(dir)
    partsdir = joinpath(dir, "parts")
    path = classfile_in(partsdir, (4,))
    mkpath(dirname(path))
    ks = [i for i in classkeys(4) if mirrorkey(4, i) >= i]
    jldsave(path; results=Dict{Any,Any}(i => FIXTURE["results"][((4,), i)] for i in ks),
            params=Dict{Any,Any}(i => FIXTURE["params"][((4,), i)] for i in ks),
            levels=Dict{Any,Any}(i => (m = zeros(length(LEVEL_KEYS), 2); m[findfirst(==(:enumerations), LEVEL_KEYS), 1] = i; m)
                                 for i in ks),
            levelkeys=string.(LEVEL_KEYS),
            mirrors=Dict{Any,Any}(i => mirrorkey(4, i) for i in classkeys(4) if mirrorkey(4, i) < i))
    return partsdir
end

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

    # A record a stopped best-first evaluation left unevaluated, filed in a group enumerated before it, is left
    # out of the failed records, as one of a group never enumerated is, rather than taken for a failed one.
    @testset "unevaluated records" begin
        seed = fully_addressable_designs(classtargets(4, 4, (1, 3)), UnitSquare)
        vmf = VertexMergedForm(nspecies(seed), species(seed, 1))
        level = SearchLevel{typeof(seed),typeof(first(Crafts._canonicalforms(seed)))}()
        k = _add_record!(level, vmf, vmf, seed, Crafts._canonicalforms(seed; perm=true))
        failed() = _failed!((vmfs=VertexMergedForm[], reasons=FailReason[], nstructures=Int[], maxsizes=Int[],
                             lpoutcomes=Int8[]), level)
        @test isempty(failed().vmfs)
        level.groups[level.records[k].group].status = Bounded
        @test isempty(failed().vmfs)
        level.records[k].verdict = Undesignable
        @test failed().reasons == [FailFreeFail]
    end

    # A class run warm started, from a folder of the fixture's singles: the full searches are of exactly the
    # pairs whose warm start found no witness, and are the fresh ones; each warm start decodes back to itself.
    @testset "warm-started class" begin
        dir = mktempdir()
        stopfile = joinpath(dir, "STOP")
        warm = merge(warmstart_family(500, fixture_parts(dir)), (; file=_ -> joinpath(dir, "warm.jld2"), stopfile))
        full = redirect_stdout(() -> run_warmstarted!(merge(POLYOMINOES, (; file=_ -> joinpath(dir, "full.jld2"), stopfile)),
                                                      warm, (4, 4)), devnull)
        ws = load_classfile(joinpath(dir, "warm.jld2"))
        missed = Set(key for (key, c) in ws["results"] if c.witness == 0)
        @test !isempty(missed) && length(missed) < length(ws["results"])
        @test Set(keys(full["results"])) == missed
        @test all(isequal(c, FIXTURE["results"][((4, 4), key)]) for (key, c) in full["results"])
        @test full["mirrors"] == Dict(key => source for (key, source) in ws["mirrors"] if source in missed)
        for (key, c) in ws["results"]
            ps = ws["params"][key]
            @test ps.warmstart.budget == 500
            w = expand_warmstart(c, classtargets(4, 4, key); params=ps)
            @test isequal(compact_warmstart(w), c)
            c.witness == 0 || @test nspecies(w.systems[w.witness]) <= w.floor
        end
    end

    # A class run in chunks, merged: every search the fixture's, each with its chunk's run, the mirror images
    # linked as in a whole run; warm started, the full searches of exactly the pairs the warm starts missed.
    # The merge refuses a missing chunk and a class file already made.
    @testset "chunks" begin
        dir = mktempdir()
        stopfile = joinpath(dir, "STOP")
        fam(name) = merge(POLYOMINOES, (; file=class -> joinpath(dir, name, "$(classlabel(class)).jld2"), stopfile))
        quiet(f) = redirect_stdout(f, devnull)
        n = 5
        for i in 1:n
            quiet(() -> run_class!(chunk_family(fam("plain"), i, n), (5,)))
        end
        merged = quiet(() -> merge_chunks!(fam("plain"), (5,), n))
        @test length(merged["runs"]) == n && Set(values(merged["run"])) == Set(1:n)
        @test merged["mirrors"] == Dict{Any,Any}(i => mirrorkey(5, i) for i in classkeys(5) if mirrorkey(5, i) < i)
        @test Set(keys(merged["results"])) == Set(i for i in classkeys(5) if mirrorkey(5, i) >= i)
        @test all(isequal(c, FIXTURE["results"][((5,), i)]) for (i, c) in merged["results"])
        @test_throws ErrorException quiet(() -> merge_chunks!(fam("plain"), (5,), n))
        rm(joinpath(dir, "plain", "singles 5.jld2"))
        rm(chunkfile(joinpath(dir, "plain", "singles 5.jld2"), 2, n))
        @test_throws ErrorException quiet(() -> merge_chunks!(fam("plain"), (5,), n))

        warm = merge(warmstart_family(500, fixture_parts(dir)), (; file=_ -> joinpath(dir, "warm", "warm.jld2"), stopfile))
        n = 3
        for i in 1:n
            quiet(() -> run_warmstarted!(chunk_family(fam("full"), i, n), chunk_family(warm, i, n), (4, 4)))
        end
        full = quiet(() -> merge_warmstarted!(fam("full"), warm, (4, 4), n))
        ws = load_classfile(joinpath(dir, "warm", "warm.jld2"))
        @test length(ws["runs"]) == n && length(ws["results"]) == count(k -> mirrorkey(4, 4, k) >= k, classkeys(4, 4))
        missed = Set(key for (key, c) in ws["results"] if c.witness == 0)
        @test !isempty(missed) && Set(keys(full["results"])) == missed
        @test all(isequal(c, FIXTURE["results"][((4, 4), key)]) for (key, c) in full["results"])
    end

    # The phases of a warm-started class run apart, each in chunks of its own number: the full searches of
    # exactly the pairs the merged warm starts missed, each chunk's costliest first, merging into the fixture's.
    @testset "phases" begin
        dir = mktempdir()
        stopfile = joinpath(dir, "STOP")
        quiet(f) = redirect_stdout(f, devnull)
        parts = fixture_parts(dir)
        warm = merge(warmstart_family(500, parts), (; file=_ -> joinpath(dir, "warm", "warm.jld2"), stopfile))
        full = merge(POLYOMINOES, (; file=_ -> joinpath(dir, "full", "full.jld2"), stopfile))
        @test_throws ErrorException quiet(() -> missed_family(full, warm, [(4, 4)]))
        foreach(i -> quiet(() -> run_class!(chunk_family(warm, i, 2), (4, 4))), 1:2)
        ws = quiet(() -> merge_chunks!(warm, (4, 4), 2))

        cost = paircost(parts, (4, 4))
        source(i) = min(i, mirrorkey(4, i))
        @test all(cost(key) == source(key[1]) + source(key[2]) for key in classkeys(4, 4))
        missed = quiet(() -> missed_family(full, warm, [(4, 4)]; cost=class -> paircost(parts, class)))
        ks = missed.keys((4, 4))
        @test Set(ks) == Set(k for k in classkeys(4, 4) if ws["results"][get(ws["mirrors"], k, k)].witness == 0)
        @test issorted(ks; by=key -> -cost(key)) && length(unique(cost.(ks))) > 1
        n = 3
        @test all(issorted(chunk_family(missed, i, n).keys((4, 4)); by=key -> -cost(key)) for i in 1:n)
        foreach(i -> quiet(() -> run_class!(chunk_family(missed, i, n), (4, 4))), 1:n)
        merged = quiet(() -> merge_chunks!(missed, (4, 4), n))
        @test Set(keys(merged["results"])) == Set(_sources(missed, (4, 4)))
        @test all(isequal(c, FIXTURE["results"][((4, 4), key)]) for (key, c) in merged["results"])

        @test_throws ArgumentError _parseargs(["phase=full", "4-4"])
        @test_throws ArgumentError _parseargs(["phase=warm", "warmstart=500", "parts=$parts", "searches=1", "4-4"])
        @test _parseargs(["phase=full", "warmstart=500", "parts=$parts", "searches=1", "4-4"])[10] == :full
    end

    # At most one search at a time, each then on every thread, gives the same searches.
    @testset "one search at a time" begin
        dir = mktempdir()
        one = merge(POLYOMINOES, (; file=_ -> joinpath(dir, "one.jld2"), stopfile=joinpath(dir, "STOP"), searches=1))
        saved = redirect_stdout(() -> run_class!(one, (5,)), devnull)
        @test Set(keys(saved["results"])) == Set(i for i in classkeys(5) if mirrorkey(5, i) >= i)
        @test all(isequal(c, FIXTURE["results"][((5,), i)]) for (i, c) in saved["results"])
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
