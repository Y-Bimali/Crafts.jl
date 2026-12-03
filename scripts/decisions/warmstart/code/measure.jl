### The warm-start benchmarks' measurements, on samples of polyomino pairs: the fresh full search,
### `create_designs_target_vmf`, against warm starts, `warmstart_designs_target_vmf`, from the saved singles'
### searches, each timed alone. Every search takes its caps from the pair's saved class file. Writes the CSV
### files of ../data, one row per pair, appending, and skipping pairs already there. ../README.md has
### the run conditions and the columns.
###   julia --project=scripts -t 8 scripts/decisions/warmstart/code/measure.jl fair       (from Crafts.jl)
###   ... measure.jl classes | prior | all
### `classes` takes the fresh time of the 6-6 pairs `fair` measured from fair66.csv, so `fair` runs first.
include(joinpath(@__DIR__, "..", "..", "..", "lib", "classes", "polyominoes.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "lib", "plotting", "plotdata.jl"))   # system_nspecies
using Random, Printf

const DATA = joinpath(@__DIR__, "..", "data")

const SAVED = Dict{Any,Any}()
saved(class...) = get!(() -> load_class(class...), SAVED, class)
const SINGLE = Dict{Any,Any}()
single(n, k) = get!(() -> result(saved(n), (n,), k), SINGLE, (n, k))
fewest(o) = isempty(o.vmfs) ? nothing : minimum(length(first(v).vertices) for v in o.vmfs)

# The caps of the class's saved searches, the same for every pair of it.
caps(class) = (p = first(values(saved(class...)["params"])); (; p.maxsize, p.maxpolys, p.greed, p.greedmode))
parts(class, key) = [(targets=[1], out=single(class[1], key[1])), (targets=[2], out=single(class[2], key[2]))]
# The witness floor: the larger of the two singles' fewest species.
floorof(class, key) = max(fewest(single(class[1], key[1])), fewest(single(class[2], key[2])))

function fresh(class, key; kw...)
    st = Dict{Symbol,Real}()
    t = @elapsed out = create_designs_target_vmf(classtargets(class..., key), UnitSquare; caps(class)..., ties=:keep,
                                                 stats=st, kw...)
    return t, out, st
end
# The warm starts ran with ties=:break, the default then.
function warmstart(class, key; merges, witness, order, kw...)
    st = Dict{Symbol,Real}()
    t = @elapsed ws = warmstart_designs_target_vmf(classtargets(class..., key), parts(class, key), UnitSquare;
                                                   caps(class)..., ties=:break, merges, witness, order, stats=st, kw...)
    return t, ws, st
end
# Compile everything on a small pair, so no timing includes it.
function compile()
    c, k = (4, 4), first(sort(collect(keys(saved(4, 4)["times"]))))
    fresh(c, k)
    foreach(((_, m, w, o),) -> warmstart(c, k; merges=m, witness=w, order=o), MODES)
end

### CSV: a tuple is written a-b, `nothing` as an empty cell.
cell(v) = v isa Tuple ? join(v, "-") : isnothing(v) ? "" : string(v)
function append_row(file, columns, row)
    new = !isfile(file)
    open(file, "a") do io
        new && println(io, join(columns, ","))
        println(io, join((cell(get(row, c, nothing)) for c in columns), ","))
    end
end
# The rows of a CSV file, each a `Dict` from column to cell, as text; none if there is no file.
function read_csv(file)
    isfile(file) || return Dict{String,String}[]
    header, lines... = readlines(file)
    return [Dict(zip(split(header, ","), split(l, ","))) for l in lines]
end

### The class sample: every pair of 4-4, 4-5 and 5-5; for 4-6, 5-6 and 6-6, 10 random pairs from each of four
### strata of the saved search time, quantiles [0, 0.5), [0.5, 0.8), [0.8, 0.95), [0.95, 1].
function sample_pairs()
    rng = Xoshiro(20261202)
    plan = NamedTuple[]
    for c in ((4, 4), (4, 5), (5, 5))
        ks = sort(collect(keys(saved(c...)["times"])))
        append!(plan, [(; class=c, key=k, stratum=0, N=length(ks)) for k in ks])
    end
    edges = (0.0, 0.5, 0.8, 0.95, 1.0)
    for c in ((6, 6), (5, 6), (4, 6))
        ts = saved(c...)["times"]
        ks = sort(collect(keys(ts)); by=k -> ts[k])
        for h in 1:4
            stratum = ks[floor(Int, edges[h] * length(ks))+1:floor(Int, edges[h+1] * length(ks))]
            append!(plan, [(; class=c, key=k, stratum=h, N=length(stratum)) for k in shuffle(rng, stratum)[1:10]])
        end
    end
    return plan
end

### The 6-6 sample: the 15 slowest saved searches that reach the floor, the 8 slowest that do not, and 10 of
### the rest at random.
function sample_fair66()
    P = saved(6, 6)
    ks = sort!(collect(keys(P["results"])))
    low(k) = minimum(system_nspecies(P["results"][k]))
    atfloor = sort(filter(k -> low(k) <= floorof((6, 6), k), ks); by=k -> -P["times"][k])[1:15]
    above = sort(filter(k -> low(k) > floorof((6, 6), k), ks); by=k -> -P["times"][k])[1:8]
    rest = shuffle(MersenneTwister(1), setdiff(ks, atfloor, above))[1:10]
    return [atfloor; above; rest]
end
const PRIOR66 = [(11, 22), (6, 55), (6, 42)]   # three of fair66's misses

const CLASSES_COLS = ["N", "all_breadth_enum", "all_breadth_hit", "all_breadth_low", "all_breadth_time", "class",
                      "cross_best_enum", "cross_best_hit", "cross_best_low", "cross_best_time", "cross_breadth_enum",
                      "cross_breadth_hit", "cross_breadth_low", "cross_breadth_time", "cross_full_enum", "cross_full_hit",
                      "cross_full_low", "cross_full_time", "floor", "fresh_low", "fresh_source", "fresh_time", "key",
                      "saved_low", "saved_time", "stratum"]
# The four warm starts of every pair: name, merges, witness, order.
const MODES = [("cross_breadth", :cross, true, :breadth), ("cross_best", :cross, true, :best),
               ("cross_full", :cross, false, :breadth), ("all_breadth", :all, true, :breadth)]

function measure_classes(; dir=DATA, plan=sample_pairs())
    file = joinpath(dir, "classes.csv")
    fair = Dict(r["key"] => r for r in read_csv(joinpath(DATA, "fair66.csv")))
    for p in plan
        c, k = p.class, p.key
        any(r -> r["class"] == cell(c) && r["key"] == cell(k), read_csv(file)) && continue
        r = Dict{String,Any}("class" => c, "key" => k, "stratum" => p.stratum, "N" => p.N, "floor" => floorof(c, k),
                             "saved_time" => saved(c...)["times"][k], "saved_low" => fewest(result(saved(c...), c, k)))
        GC.gc()
        if c == (6, 6) && haskey(fair, cell(k))   # measured by `fair`, on the same machine
            f = fair[cell(k)]
            r["fresh_time"], r["fresh_low"], r["fresh_source"] = f["fresh_time"], f["fresh_low"], "fair"
        elseif c == (6, 6) && p.stratum == 4      # not run, to shorten the run; analyze.jl estimates it
            r["fresh_source"] = "none"
        else
            t, out, _ = fresh(c, k)
            r["fresh_time"], r["fresh_low"], r["fresh_source"] = t, fewest(out), "run"
        end
        for (name, merges, witness, order) in MODES
            GC.gc()
            t, ws, st = warmstart(c, k; merges, witness, order)
            r["$(name)_time"], r["$(name)_low"], r["$(name)_enum"] = t, fewest(ws), get(st, :enumerations, 0)
            # Without a witness stop, a hit is reaching the floor.
            r["$(name)_hit"] = witness ? !isnothing(ws.witness) : something(fewest(ws), typemax(Int)) <= r["floor"]
        end
        append_row(file, CLASSES_COLS, r)
        @printf("%s %-9s fresh %8.1f s | warm starts %s\n", c, string(k), something(get(r, "fresh_time", nothing), NaN),
                join(("$(m[1]) $(round(r["$(m[1])_time"]; digits=1)) s $(r["$(m[1])_hit"] ? "hit" : "miss")" for m in MODES), ", "))
        flush(stdout)
    end
end

const FAIR_COLS = ["best_time", "best_witness", "breadth_time", "breadth_witness", "floor", "fresh_enum", "fresh_low",
                   "fresh_time", "key", "saved_low", "saved_time"]
const PRIOR_COLS = ["ext_cached", "ext_enum", "ext_enum_run", "ext_low", "ext_time", "floor", "fresh_enum", "fresh_low",
                    "fresh_time", "key", "same", "saved_low", "saved_time", "ws_time", "ws_witness"]
const ALL_COLS = ["atlow", "best_atlow", "enum", "exact_atlow", "floor", "key", "low", "n", "saved_low", "saved_time", "time"]

# The 6-6 follow-ups, on `keys`:
# - fair: the fresh full search against the :cross witness warm start, both orders;
# - prior: a breadth-first :cross witness warm start that missed, passed as the prior of the full search;
# - all: :all, breadth-first, without a witness stop: how low it goes.
function measure66(mode; dir=DATA, keys=mode == "prior" ? PRIOR66 : sample_fair66())
    c = (6, 6)
    file, cols = joinpath(dir, "$(mode)66.csv"), Dict("fair" => FAIR_COLS, "prior" => PRIOR_COLS, "all" => ALL_COLS)[mode]
    for k in keys
        any(r -> r["key"] == cell(k), read_csv(file)) && continue
        r = Dict{String,Any}("key" => k, "floor" => floorof(c, k), "saved_time" => saved(c...)["times"][k],
                             "saved_low" => fewest(result(saved(c...), c, k)))
        GC.gc()
        if mode in ("fair", "prior")
            r["fresh_time"], out, st = fresh(c, k)
            r["fresh_low"], r["fresh_enum"] = fewest(out), st[:enumerations]
        end
        if mode == "fair"
            for order in (:breadth, :best)
                r["$(order)_time"], ws, _ = warmstart(c, k; merges=:cross, witness=true, order)
                r["$(order)_witness"] = !isnothing(ws.witness)
            end
        elseif mode == "prior"
            r["ws_time"], ws, _ = warmstart(c, k; merges=:cross, witness=true, order=:breadth)
            r["ws_witness"] = !isnothing(ws.witness)
            st = Dict{Symbol,Real}()
            r["ext_time"] = @elapsed ext = extend_designs_target_vmf(ws, classtargets(c..., k), UnitSquare; caps(c)...,
                                                                     ties=:keep, stats=st)
            r["ext_low"], r["ext_cached"] = fewest(ext), get(st, :cached, 0)
            r["ext_enum_run"], r["ext_enum"] = get(st, :enumerations_run, 0), get(st, :enumerations, 0)
            r["same"] = ext.nstructures == out.nstructures && ext.expanded == out.expanded &&
                        ext.failed.reasons == out.failed.reasons
        else
            r["time"], ws, st = warmstart(c, k; merges=:all, witness=false, order=:breadth)
            sp = [length(first(v).vertices) for v in ws.vmfs]
            r["low"], r["n"], r["enum"] = minimum(sp), length(ws.systems), get(st, :enumerations, 0)
            r["atlow"] = count(==(r["low"]), sp)
            r["best_atlow"] = minimum(ws.nstructures[sp .== r["low"]])
            r["exact_atlow"] = count(i -> sp[i] == r["low"] && ws.verdicts[i] == Exact, eachindex(sp))
        end
        append_row(file, cols, r)
        println(mode, " ", k, " done")
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    compile()
    println("threads $(Threads.nthreads())")
    ARGS[1] == "classes" ? measure_classes() : measure66(ARGS[1])
end
