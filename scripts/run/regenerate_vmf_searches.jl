### Runs the search of explore/designabletargettree_vmf.jl for the single tetrominoes and pentominoes,
### the eight shape and every pair of tetrominoes, keeping its output as it returns it, a named tuple of
### `systems`, `network`, `vmfs`, `verdicts`, `nstructures` and `expanded`. These replace the trees of
### the legacy search of lib/designabletargettree.jl, now in data/explore/legacy, which
### compare_vmf_searches.jl compares them with.
###
### The legacy trees were made with `create_designs_target` in its default shape mode, its bounded check
### capped at maxsize 30 and maxpolys 3000 for the single targets and the pairs, as
### explore/run/heuristic_comparison.jl records, and at maxsize 100 for the eight shape, under maxpolys
### 3000 and 2000, as its keys say. The same caps are used here, the single targets and the eight shape
### without greed, and the pairs with greed 10 under the `:legacy` greed mode.
###
### Of the 21 pairs of the 7 tetrominoes, 8 are the mirror images of others, as explore/run/legacy/
### tetro_pairs.jl lists them: the pair of L and Z, say, of that of J and S. Those are not searched but
### derived, see `mirror_search`, after the 13 distinct pairs, from the pair they mirror.
###
### Each group goes to its own file in data/search-trees, saved after every target, and a target
### already in its file is skipped, so an interrupted run picks up where it stopped:
### - `results`: the output of each search, by target,
### - `times`: the wall time of each search, in seconds,
### - `stats`: the counts and phase times the search adds up, see `_search_designs_target_vmf`,
### - `params`: the search parameters of each target, with `mirrored_from`, the pair mirrored, for a
###   derived pair, whose time is that of deriving it and whose stats are empty.
### The groups run cheapest first: tetrominoes, pentominoes, the eight shape, then the pairs.
###
### With `PROFILE`, each search is also sampled by the profiler, and the samples are saved to
### data/search-trees/profiles/<group>/<target>.jls. `view_profile(group, target)` opens one as a flame graph in
### ProfileView, as `view_profile("tetrominoes", "S")` or `view_profile("tetro-pairs", ("I", "J"))`.
### The profiler keeps at most `PROFILE_BUFFER` instruction pointers, a sample of every thread taking
### one per stack frame, so each group samples at its own interval, longer for the longer searches; a
### profile cut short by a full buffer is reported.
###
### Run from Crafts.jl, in the REPL:
###     julia --project=scripts -t auto
###     julia> include("scripts/run/regenerate_vmf_searches.jl")
### Defining `REGENERATE = false` before the include only defines everything, without searching, and
### `PROFILE = false` searches without the profiler.

using Roly, Crafts, Clarabel, Convex, JLD2, Graphs, Profile, Serialization, Dates
include("../lib/paths.jl")
include("../lib/targetmatrices.jl")
include("../lib/polyformfrommatrix.jl")
include("../explore/designabletargettree_vmf.jl")

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

@isdefined(PROFILE) || (PROFILE = true)
@isdefined(PROFILE_BUFFER) || (PROFILE_BUFFER = 20_000_000)

# Search parameters of each group, with the profiler's sampling interval in seconds.
const SINGLES = (; maxsize=30, maxpolys=3000, greed=nothing, greedmode=:level)
const EIGHTSHAPE = Dict("ms100mp2k" => (; maxsize=100, maxpolys=2000, greed=nothing, greedmode=:level),
                        "ms100mp3k" => (; maxsize=100, maxpolys=3000, greed=nothing, greedmode=:level))
const PAIRS = (; maxsize=30, maxpolys=3000, greed=10, greedmode=:legacy)
const PROFILE_DELAY = Dict("tetrominoes" => 0.001, "pentominoes" => 0.005, "eightshape" => 0.05,
                           "tetro-pairs" => 0.2)

# The pairs of distinct tetrominoes, as explore/run/legacy/tetro_pairs.jl lists them: those not the mirror
# images of one another, searched, and then the mirror images of the chiral ones, derived from them.
const TETRO_PAIRS = [("I", "J"), ("I", "O"), ("I", "S"), ("I", "T"),
                     ("J", "L"), ("J", "O"), ("J", "S"), ("J", "T"), ("J", "Z"),
                     ("O", "S"), ("O", "T"),
                     ("S", "T"), ("S", "Z")]
const TETRO_MIRRORS = [("I", "J") => ("I", "L"), ("I", "S") => ("I", "Z"), ("J", "O") => ("L", "O"),
                       ("J", "S") => ("L", "Z"), ("J", "T") => ("L", "T"), ("J", "Z") => ("L", "S"),
                       ("O", "S") => ("O", "Z"), ("S", "T") => ("T", "Z")]

sqtarget(group, name) = polyform_from_matrix(TargetInstantiators.SQMATS[group][name], UnitSquare)

_profilepath(group, key) = datapath("search-trees", "profiles", group, (key isa Tuple ? join(key) : string(key)) * ".jls")

"""
    view_profile(group, key)

Open the profile saved for target `key` of `group` as a flame graph in ProfileView.
"""
function view_profile(group, key)
    data, lidict = deserialize(_profilepath(group, key))
    @eval Main using ProfileView
    return Base.invokelatest(Main.ProfileView.view, data; lidict)
end

# The output for `targets` from `out`, the output for `sources`, their mirror images, see `carry_search`.
mirror_search(out, sources, targets) = carry_search(out, sources, targets; flip=true)

_seconds(t) = t < 120 ? "$(round(t; digits=1)) s" : t < 7200 ? "$(round(t / 60; digits=1)) min" : "$(round(t / 3600; digits=2)) h"

"""
    run_group!(group, file, jobs)

Run `create_designs_target_vmf(targets, UnitSquare; params...)` for each `(key, targets, params)` of
`jobs` not yet in `file`, a file in data/search-trees, saving the file after each. Returns the results.

A job `(key, targets, params, source => sources)` is not searched but derived from the result for
`source`, a job before it, whose targets `sources` are the mirror images of `targets`, see
`mirror_search`.
"""
function run_group!(group, file, jobs)
    path = datapath("search-trees", file)
    saved = isfile(path) ? load(path) : Dict{String,Any}()
    results = get(saved, "results", Dict{Any,Any}())
    times = get(saved, "times", Dict{Any,Any}())
    stats = get(saved, "stats", Dict{Any,Any}())
    params = get(saved, "params", Dict{Any,Any}())

    println("\n=== $group: $(length(jobs)) searches, $(count(j -> haskey(results, j[1]), jobs)) done before, saving to $path")
    PROFILE && Profile.init(n=PROFILE_BUFFER, delay=PROFILE_DELAY[group])
    grouptime = 0.0
    for (i, job) in enumerate(jobs)
        key, targets, ps = job
        tag = "[$group $i/$(length(jobs))] $key"
        if haskey(results, key)
            println("$tag: in the file already, skipped")
            continue
        end
        if length(job) == 4
            source, sources = last(job)
            haskey(results, source) || error("$tag: the pair it mirrors, $source, has no result yet")
            t = @elapsed out = mirror_search(results[source], sources, targets)
            results[key], times[key], stats[key] = out, t, Dict{Symbol,Real}()
            params[key] = merge(params[source], (; mirrored_from=source))
            jldsave(path; results, times, stats, params)
            println("$tag: derived from $source, its mirror image, in $(_seconds(t)), $(length(out.systems)) systems")
            flush(stdout)
            continue
        end
        println("\n$tag: $(sum(nparticles, targets)) particles, $ps, started $(Dates.format(now(), "HH:MM:SS"))")
        flush(stdout)

        st = Dict{Symbol,Real}()
        search() = create_designs_target_vmf(targets, UnitSquare; ps..., verbose=true, stats=st)
        PROFILE && Profile.clear()
        t = @elapsed out = PROFILE ? (@profile search()) : search()
        grouptime += t

        results[key], times[key], stats[key], params[key] = out, t, st, ps
        jldsave(path; results, times, stats, params)
        if PROFILE
            Profile.is_buffer_full() && println("$tag: the profile buffer filled, so the profile covers only the start")
            serialize(_profilepath(group, key), Profile.retrieve())
        end

        lowest = minimum(nspecies, out.systems)
        println("$tag: done in $(_seconds(t)), $(length(out.systems)) systems, $(count(out.expanded)) expanded, ",
                "lowest level $lowest species with $(count(r -> nspecies(r) == lowest, out.systems)) systems; ",
                "merging $(_seconds(get(st, :time_merging, 0.0))), evaluating $(_seconds(get(st, :time_evaluating, 0.0)))")
        flush(stdout)
    end
    println("=== $group finished, $(_seconds(grouptime)) in this session")
    return results
end

function regenerate_all()
    tetrominoes = sort!(collect(keys(TargetInstantiators.SQMATS["tetrominoes"])))
    pentominoes = sort!(collect(keys(TargetInstantiators.SQMATS["pentominoes"])))
    start = time()
    pairtargets(pair) = [sqtarget("tetrominoes", pair[1]), sqtarget("tetrominoes", pair[2])]
    run_group!("tetrominoes", "tetrominoes.jld2",
               [(name, [sqtarget("tetrominoes", name)], SINGLES) for name in tetrominoes])
    run_group!("pentominoes", "pentominoes.jld2",
               [(name, [sqtarget("pentominoes", name)], SINGLES) for name in pentominoes])
    run_group!("eightshape", "eightshape.jld2",
               [(key, [sqtarget("digits", "8")], EIGHTSHAPE[key]) for key in ("ms100mp2k", "ms100mp3k")])
    run_group!("tetro-pairs", "tetro-pairs.jld2",
               [[(pair, pairtargets(pair), PAIRS) for pair in TETRO_PAIRS];
                [(pair, pairtargets(pair), PAIRS, source => pairtargets(source)) for (source, pair) in TETRO_MIRRORS]])
    println("\nAll searches finished, $(_seconds(time() - start)) in this session.")
end

(@isdefined(REGENERATE) && !REGENERATE) || regenerate_all()
