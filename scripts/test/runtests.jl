### Regression test of the search and its storage, against fixture.jld2, see make_fixture.jl:
### - every search of the fixture, run again, gives the same compact output and counts,
### - a compact output expands and compacts back to itself,
### - extending a search with a larger greed gives what a fresh search with it does, reusing its outcomes,
###   and so does extending one between the tie rules, both ways,
### - a mirror image's search, carried over from its image's, is what a fresh search of it finds,
### - a warm start, whole or cut short by a budget, decodes back to itself, and extending from it gives the
###   fresh search,
### - a record a stopped best-first evaluation left unevaluated is not taken for a failed one,
### - a run's stages, see lib/stages.jl, in chunks, warm started or not, make the class files the fixture's
###   searches do: the full searches of exactly the pairs the warm starts missed, costliest first by the
###   singles' searches, a chunk rerun skipping what it did, a merge refusing unfinished chunks, and an
###   entry with a prior extending it; the warm-up, see lib/entries.jl, running for each kind of entry,
### - statuses lifted from the singles' searches, see lib/search/lifting.jl, leave the valid systems as they
###   are.
###     julia --project=scripts -t auto scripts/test/runtests.jl

using Test
include("../lib/classes/polyominoes.jl")
include("../lib/stages.jl")

const FIXTURE = load(joinpath(@__DIR__, "fixture.jld2"))
const NOTIME = k -> !startswith(string(k), "time_")

# A results folder in `dir` holding the fixture's singles of 4 cells as a class file, for warm starts' parts,
# with each search's enumerations made up, for the pairs' costs, see `pair_entries`: as many as its key.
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

    # Statuses lifted from the singles' searches, a mirror image's carried over from its image's: the valid
    # systems and the network of the full search without them, under caps tight enough that every kind lifts.
    @testset "lifted from parts $key" for key in [(1, 5), (2, 6)]
        targets, caps = classtargets(4, 4, key), (maxsize=12, maxpolys=60)
        parts = map(enumerate(key)) do (t, i)
            own = mirrorkey(4, i) >= i ? i : mirrorkey(4, i)
            recs = tree_records(FIXTURE["results"][((4,), own)])
            own == i || (recs = relabel_records(recs, part_map(classtargets(4, own), classtargets(4, i))))
            liftpart(recs, classtargets(4, i), 4(t - 1) .+ (1:4); partcaps=FIXTURE["params"][((4,), own)], caps...,
                     source=1)
        end
        fresh = create_designs_target_vmf(targets, UnitSquare; caps..., greedmode=:parent)
        st = Dict{Symbol,Real}()
        lifted = create_designs_target_vmf(targets, UnitSquare; caps..., greedmode=:parent, stats=st, parts)
        @test first.(lifted.vmfs) == first.(fresh.vmfs)
        @test collect(Graphs.edges(lifted.network)) == collect(Graphs.edges(fresh.network))
        @test lifted.verdicts == fresh.verdicts && lifted.nstructures == fresh.nstructures
        @test st[:lifted_unbounded] > 0 && st[:lifted_toomany] > 0 && st[:enumerations_run] < st[:enumerations]
        @test stored_failed(compact_output(lifted)).sources == lifted.failed.sources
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
                             lpoutcomes=Int8[], sources=UInt8[]), level)
        @test isempty(failed().vmfs)
        level.groups[level.records[k].group].status = Bounded
        @test isempty(failed().vmfs)
        level.records[k].verdict = Undesignable
        @test failed().reasons == [FailFreeFail]
    end

    # A run of pairs 4-4 warm started from a folder of the fixture's singles, then one of singles 5, through
    # the stages as the run/*.jl files call them, each array's chunks one after another.
    @testset "stages" begin
        dir = mktempdir()
        quiet(f) = redirect_stdout(f, devnull)
        parts = fixture_parts(dir)
        work = joinpath(dir, "work", "pairs-4-4")
        outfiles = Dict("warm" => joinpath(dir, "warm.jld2"), "full" => joinpath(dir, "full.jld2"))
        params = Dict{String,Any}("warm" => warm_params(PAIRS_PARAMS, 500), "full" => PAIRS_PARAMS)
        entries, mirrors = pair_entries(4, 4; singles=parts)
        @test mirrors == Dict(key => mirrorkey(4, 4, key) for key in classkeys(4, 4) if mirrorkey(4, 4, key) < key)
        @test [e.key for e in entries] == [key for key in classkeys(4, 4) if !haskey(mirrors, key)]
        # The made-up enumerations of fixture_parts: as many as the key of the search, its mirror image's
        # if linked to it.
        source(i) = min(i, mirrorkey(4, i))
        @test all(e.cost == source(e.key[1]) + source(e.key[2]) for e in entries)
        quiet(() -> write_targets(work, entries, mirrors; params, outfiles, label="pairs 4-4"))
        @test_throws ErrorException quiet(() -> write_targets(work, entries, mirrors; params, outfiles, label="pairs 4-4"))
        # Nor another run making the same class file.
        again = joinpath(dir, "work", "pairs-4-4-again")
        @test_throws ErrorException quiet(() -> write_targets(again, entries, mirrors; params, outfiles, label="pairs 4-4"))
        @test !isdir(again)

        # The warm-up runs, for each kind of entry, here a warm start's; a failing one says so and goes on.
        @test quiet(() -> warmup(warmstart_entry, first(entries), params["warm"])) isa Real
        @test quiet(() -> warmup((e, p) -> error("failed"), (; key=0, targets=fill([1 1], 2)), PAIRS_PARAMS)) === nothing

        nw = 3
        quiet(() -> chunk_targets(work, "warm", nw))
        chunks = load(chunkspath(work, "warm"))["chunks"]
        @test sort!([e.key for c in chunks for e in c]) == sort!([e.key for e in entries])
        @test all(issorted(c; by=e -> -e.cost) for c in chunks) && length(unique(e.cost for e in entries)) > 1
        foreach(i -> quiet(() -> run_chunk(work, "warm", i, warmstart_entry)), 1:nw - 1)
        # A chunk run again does nothing; a merge refuses a missing chunk.
        before = load_classfile(chunkout(work, "warm", 1))
        quiet(() -> run_chunk(work, "warm", 1, warmstart_entry))
        @test load_classfile(chunkout(work, "warm", 1))["runs"] == before["runs"]
        @test_throws ErrorException quiet(() -> merge_chunks(work, "warm"))
        quiet(() -> run_chunk(work, "warm", nw, warmstart_entry))
        ws = quiet(() -> merge_chunks(work, "warm"))
        @test length(ws["runs"]) == nw && Set(keys(ws["results"])) == Set(e.key for e in entries)
        @test ws["mirrors"] == mirrors
        for (key, c) in ws["results"]
            ps = ws["params"][key]
            @test ps == params["warm"]
            w = expand_warmstart(c, classtargets(4, 4, key); params=ps)
            @test isequal(compact_warmstart(w), c)
            c.witness == 0 || @test nspecies(w.systems[w.witness]) <= w.floor
        end

        quiet(() -> keep_missed(work, "warm"))
        quiet(() -> keep_missed(work, "warm"))  # again, as a rerun of D would
        missed = [e.key for e in entries if ws["results"][e.key].witness == 0]
        @test !isempty(missed) && length(missed) < length(entries)
        t = load(targetspath(work))
        @test [e.key for e in t["entries"]] == missed
        @test t["mirrors"] == Dict(key => s for (key, s) in mirrors if s in missed)

        nf = length(missed) + 1  # one chunk is left empty
        quiet(() -> chunk_targets(work, "full", nf))
        foreach(i -> quiet(() -> run_chunk(work, "full", i, search_entry)), 1:nf)
        full = quiet(() -> merge_chunks(work, "full"))
        @test Set(keys(full["results"])) == Set(missed) && full["mirrors"] == t["mirrors"]
        @test all(isequal(c, FIXTURE["results"][((4, 4), key)]) for (key, c) in full["results"])

        # An entry with a prior, the merged search of a key, extends it to a larger greed, as a fresh search.
        key = first(missed)
        matrices(k) = [POLYS[4][k[1]], POLYS[4][k[2]]]
        bigger = (; PAIRS_PARAMS..., greed=PAIRS_PARAMS.greed + 2)
        prior = (; file=outfiles["full"], key, targetsof=Dict(k => matrices(k) for k in (key, mirrorkey(4, 4, key))))
        s = search_entry((; key, targets=matrices(key), prior), bigger)
        @test s.stats[:cached] > 0
        @test quiet(() -> warmup(search_entry, (; key, targets=matrices(key), prior), bigger)) isa Real
        @test isequal(s.result, compact_output(create_designs_target_vmf(classtargets(4, 4, key), UnitSquare; bigger...)))

        # Singles 5, without warm starts: the fixture's searches, the mirror images linked.
        work = joinpath(dir, "work", "singles-5")
        entries, mirrors = single_entries(5)
        @test quiet(() -> warmup(search_entry, first(entries), SINGLES_PARAMS)) isa Real
        quiet(() -> write_targets(work, entries, mirrors; params=Dict("full" => SINGLES_PARAMS),
                                  outfiles=Dict("full" => joinpath(dir, "singles-5.jld2")), label="singles 5"))
        quiet(() -> chunk_targets(work, "full", 4))
        foreach(i -> quiet(() -> run_chunk(work, "full", i, search_entry)), 1:4)
        merged = quiet(() -> merge_chunks(work, "full"))
        @test merged["mirrors"] == Dict{Any,Any}(i => mirrorkey(5, i) for i in classkeys(5) if mirrorkey(5, i) < i)
        @test Set(keys(merged["results"])) == Set(i for i in classkeys(5) if mirrorkey(5, i) >= i)
        @test all(isequal(c, FIXTURE["results"][((5,), i)]) for (i, c) in merged["results"])
    end
end
