### The warm-start benchmarks' checks of mechanisms, rerun from the saved class files with measure.jl's
### searches; prints what ../output/diagnosis.txt holds:
### (0) The sentences and tables DECISIONS.md and the README quote from these checks, every number in them
###     computed below.
### (1) 6-6 (6, 42), a miss much slower than its fresh search. Per level of both: the merges, those pruned as
###     descending from a form rejected on a level above (counted per merge, not per distinct form), the
###     distinct new forms (records), and the records by outcome. Whether the warm start's starting systems
###     are the fresh search's; how many of its first level the fresh search's rejections would have pruned;
###     each outcome's enumeration time; the children's structures against their first parent's.
### (2) Under :all, on every 4-5 pair: whether each valid system keeps both parts at their fewest species,
###     made by cross merges alone, as :cross makes them.
### (3) Per class, how often the starting choices, one lowest system of each single, reach maxpolys
###     structures together, the cap the warm start applies to its start.
### (4) Per class, over every saved pair search, the share that ends at the floor, among the fastest and
###     slowest by saved time: what motivated the warm start.
### Sections (1)-(4) print to `io` as they run, collecting what (0) quotes; (0) is printed first.
###   julia --project=scripts -t 8 scripts/decisions/warmstart/code/diagnose.jl \
###       > scripts/decisions/warmstart/output/diagnosis.txt
include(joinpath(@__DIR__, "measure.jl"))
using Statistics
compile()
io = IOBuffer()
pct(x) = "$(round(Int, 100x))%"
thousands(n) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")
# "all n" if every one of the n, else "k of n".
allof(k, n) = k == n ? "all $(thousands(n))" : "$(thousands(k)) of $(thousands(n))"

### (1)
c, k = (6, 6), (6, 42)
c1, k1 = c, k   # (1)'s pair, for (0): sections (2)-(4) reuse c and k
targets = classtargets(c..., k)
lvf, lvw = Dict{Symbol,Real}[], Dict{Symbol,Real}[]
tf, F, _ = fresh(c, k; levels=lvf)
tw, W, _ = warmstart(c, k; merges=:cross, witness=true, order=:breadth, levels=lvw)
@printf(io, "(1) 6-6 %s, caps %s: fresh search %.1f s, warm start (:cross, breadth-first, witness) %.1f s, %s\n\n",
        k, caps(c), tf, tw, isnothing(W.witness) ? "no witness" : "witness")

# The outcomes: the first three by the record's group status, Undesignable and Designable by its verdict.
outcomes = [("TooManyStructures", :toomanystructures), ("Unbounded", :unbounded), ("TooLarge", :toolarge),
            ("Undesignable", :undesignable)]
header = ["search", "species", "merges", "pruned (merges)", "records", "unevaluated", first.(outcomes)..., "Designable"]
leveltable = IOBuffer()
println(leveltable, "| ", join(header, " | "), " |")
println(leveltable, "|", repeat("---|", length(header)))
for (name, lv) in (("fresh", lvf), ("warm start", lvw)), l in lv
    g(key) = Int(get(l, key, 0))
    o = [g(key) for (_, key) in outcomes]
    designable = g(:exact) + g(:withvariants)
    row = [g(:species), g(:merges), g(:pruned), g(:records), g(:records) - sum(o) - designable, o..., designable]
    println(leveltable, "| $name | ", join(row, " | "), " |")
end
leveltable = String(take!(leveltable))
print(io, leveltable)

startspecies = nspecies(W.systems[1])
below = startspecies - 1
form(s) = first(Crafts._canonicalforms(s))
index = Dict(form(s) => i for (i, s) in enumerate(F.systems))
found = filter(>(0), [get(index, form(s), 0) for s in W.systems[eachindex(W.start)]])
atstart = filter(i -> nspecies(F.systems[i]) == startspecies, eachindex(F.systems))
println(io, "\n$(length(W.start)) starting systems of $startspecies species: $(length(found)) are valid systems of the ",
        "fresh search, which expanded $(count(i -> F.expanded[i], found)) of them, and $(count(i -> F.expanded[i], atstart)) ",
        "of its $(length(atstart)) valid systems of $startspecies species.")

# The fresh search's forms rejected above the warm start's first level for a reason merges inherit, as its own
# pruning holds them; the warm start's first level, valid and failed, tested against them.
pruned = AncestorSet()
for (v, r) in zip(F.failed.vmfs, F.failed.reasons)
    length(v.vertices) > below && r in (FailUnbounded, FailTooLarge, FailUndesignable, FailFreeFail) && push!(pruned, v)
end
symmetries = target_symmetries(F.systems[1], fully_addressable_layouts(targets))
wouldprune(v) = any(g -> hasancestor(pruned, apply_symmetry(g, v)), symmetries)
firstlevel = [(string(r), v) for (v, r) in zip(W.failed.vmfs, W.failed.reasons) if length(v.vertices) == below]
append!(firstlevel, ("valid", first(v)) for v in W.vmfs if length(first(v).vertices) == below)
println(io, "\nThe warm start's $(length(firstlevel)) records of $below species, by outcome: pruned by the fresh search's ",
        "rejections above / all")
wouldbe = Dict{String,Tuple{Int,Int}}()   # outcome => (would be pruned, all)
for o in sort!(unique(first.(firstlevel)))
    vs = [v for (r, v) in firstlevel if r == o]
    wouldbe[o] = (count(wouldprune, vs), length(vs))
    println(io, "  $o: $(wouldbe[o][1]) / $(wouldbe[o][2])")
end

# Each record below the start enumerated once more, alone, timed: the time by outcome.
seed = fully_addressable_designs(targets, UnitSquare)
function outcome_times(name, out)
    recs = Tuple{Int,String,BindingRules}[]
    for (i, v) in enumerate(out.vmfs)
        s = length(first(v).vertices)
        s <= below && push!(recs, (s, "valid", out.systems[i]))
    end
    for (v, r) in zip(out.failed.vmfs, out.failed.reasons)
        length(v.vertices) <= below && push!(recs, (length(v.vertices), string(r), rules_from_vmf(seed, v)))
    end
    times = zeros(length(recs))
    Threads.@threads :dynamic for i in eachindex(recs)
        times[i] = @elapsed enumerate_bounded(recs[i][3]; maxsize=caps(c).maxsize, maxpolys=caps(c).maxpolys)
    end
    println(io, "\n$name: enumeration time of each record of $below species or fewer, by outcome, summed over threads")
    @printf(io, "  %-8s %-24s %6s %10s %8s\n", "species", "outcome", "n", "total s", "share")
    for s in sort(unique(first.(recs)); rev=true), o in sort(unique(r[2] for r in recs))
        idx = findall(r -> r[1] == s && r[2] == o, recs)
        isempty(idx) || @printf(io, "  %-8d %-24s %6d %10.1f %7.0f%%\n", s, o, length(idx), sum(times[idx]),
                                100sum(times[idx]) / sum(times))
    end
    atcap = findall(r -> r[2] == "FailTooManyStructures", recs)
    return length(atcap), sum(times[atcap]) / sum(times)
end
outcome_times("fresh", F)
ncap, capshare = outcome_times("warm start", W)

# Each child's structures over its first parent's (the parent of lowest index), for the children of the warm
# start's first level whose structures were counted: the valid ones and those of bounded groups.
function growth(name, out, compact)
    ratios = Float64[]
    for v in eachindex(out.systems)
        ps = inneighbors(out.network, v)
        isempty(ps) || nspecies(out.systems[v]) != below || push!(ratios, out.nstructures[v] / out.nstructures[minimum(ps)])
    end
    for (i, p) in enumerate(compact.failedparents)
        n = out.failed.nstructures[i]
        p > 0 && n > 0 && length(out.failed.vmfs[i].vertices) == below && push!(ratios, n / out.nstructures[p])
    end
    q = quantile(ratios, (0.1, 0.5, 0.9))
    @printf(io, "  %-10s %4d children of %d species: structures over the first parent's, 10%%, median, 90%%: %.1f, %.1f, %.1f\n",
            name, length(ratios), below, q...)
    return q
end
println(io)
growthf = growth("fresh", F, compact_output(F))
growthw = growth("warm start", W, compact_warmstart(W))

### (2)
c = (4, 5)
total = [0, 0, 0]
for k in sort(collect(keys(saved(c...)["times"])))
    A, B = single(4, k[1]), single(5, k[2])
    nA = maximum(e.species for vx in first(A.vmfs[1]).vertices for e in vx)   # part A's species come first
    _, ws, _ = warmstart(c, k; merges=:all, witness=false, order=:breadth)
    for (i, v) in enumerate(ws.vmfs)
        i in eachindex(ws.start) && continue
        # The vertices holding a species of each part: its species after the merges.
        kA = count(vx -> any(e -> e.species <= nA, vx), first(v).vertices)
        kB = count(vx -> any(e -> e.species > nA, vx), first(v).vertices)
        total[kA == fewest(A) && kB == fewest(B) ? 1 : kA < fewest(A) || kB < fewest(B) ? 2 : 3] += 1
    end
end
println(io, "\n(2) 4-5, :all without a witness stop, valid systems below the start: both parts at their fewest species ",
        "$(total[1]), a part below its fewest $(total[2]), other $(total[3])")

### (3)
println(io, "\n(3) starting choices reaching maxpolys structures together")
capped = Dict{Any,Tuple{Int,Int}}()   # class => (choices reaching the cap, choices)
for c in ((4, 4), (4, 5), (5, 5), (4, 6), (5, 6), (6, 6))
    P = saved(c...)
    lows(n, k) = (o = single(n, k); sp = [length(first(v).vertices) for v in o.vmfs]; o.nstructures[sp .== minimum(sp)])
    sums = [[a + b for a in lows(c[1], k[1]) for b in lows(c[2], k[2])] for k in keys(P["results"])]
    m = caps(c).maxpolys
    capped[c] = (sum(s -> count(>=(m), s), sums), sum(length, sums))
    @printf(io, "  %s: %d pairs, %d choices; %d choices in %d pairs reach %d\n", c, length(sums), capped[c][2],
            capped[c][1], count(s -> any(>=(m), s), sums), m)
end

### (4)
println(io, "\n(4) saved full searches ending at the floor (fewest species at or below it), by saved time")
@printf(io, "  %-5s %6s | %-16s %-16s %-16s %-16s %-16s\n", "class", "pairs", "fastest 5%", "fastest 10%", "all",
        "slowest 10%", "slowest 5%")
atfloorby = Dict{Any,Vector{Tuple{Int,Int}}}()   # class => (at the floor, pairs) for each column
for c in ((4, 4), (4, 5), (5, 5), (4, 6), (5, 6), (6, 6))
    P = saved(c...)
    ks = sort(collect(keys(P["times"])); by=k -> P["times"][k])
    atfloor(k) = minimum(system_nspecies(P["results"][k])) <= floorof(c, k)
    n = length(ks)
    q(f) = max(1, round(Int, f * n))
    sels = [ks[1:q(0.05)], ks[1:q(0.10)], ks, ks[end-q(0.10)+1:end], ks[end-q(0.05)+1:end]]
    atfloorby[c] = [(count(atfloor, sel), length(sel)) for sel in sels]
    cells = [@sprintf("%4d/%-4d %4.0f%%", a, b, 100a / b) for (a, b) in atfloorby[c]]
    @printf(io, "  %-5s %6d | %-16s %-16s %-16s %-16s %-16s\n", "$(c[1])-$(c[2])", n, cells...)
end

### (0), printed first.
println("(0) The numbers quoted in DECISIONS.md and the README, computed by the checks below\n")
level(lv, s) = only(filter(l -> l[:species] == s, lv))
# A level's counts, 0 where it has none.
fw, ff = ((key -> Int(get(l, key, 0))) for l in (level(lvw, below), level(lvf, below)))
nfailed = sum(last(wouldbe[o]) for o in keys(wouldbe) if o != "valid")
nwould = sum(first(wouldbe[o]) for o in keys(wouldbe) if o != "valid")
part(o, name) = "$(allof(wouldbe[o]...)) $name"
println("- The breadth-first `:cross` warm start of 6-6 $k1 ", isnothing(W.witness) ? "misses" : "hits",
        ", in $(round(Int, tw)) s against the fresh search's $(round(tf; digits=1)) s.\n")
print(leveltable)
println("\n- Only $(length(found)) of the warm start's $(length(W.start)) starting systems are among the fresh search's ",
        "$(length(atstart)) valid systems of $startspecies species. Starting below the seed, the warm start has no rejected ",
        "forms above to prune with, and evaluates $(allof(fw(:merges) - fw(:pruned), fw(:merges))) of its ",
        "first merges, where the fresh search prunes ",
        "$(pct(ff(:pruned) / ff(:merges))) of its own. The fresh search's rejections above $below species would have ",
        "pruned $(thousands(nwould)) of the warm start's $(thousands(nfailed)) failed $below-species records: ",
        join((part(o, chopprefix(o, "Fail")) for o in sort!(collect(keys(wouldbe)); by=o -> -wouldbe[o][1])
              if o != "valid"), ", "), ", and ",
        first(wouldbe["valid"]) == 0 ? "none" : "$(first(wouldbe["valid"]))", " of its $(last(wouldbe["valid"])) valid ones. ",
        "Enumerating the $ncap records that reach the $(thousands(caps(c1).maxpolys))-structure cap takes ",
        "$(pct(capshare)) of the warm start's enumeration time. A child whose structures were counted allows a median ",
        "$(round(growthw[2]; digits=1))× its first parent's ($(round(Int, growthw[3]))× at the 90th percentile), against ",
        "$(round(growthf[2]; digits=1))× ($(round(Int, growthf[3]))×) in the fresh search.")
println("- ", total[2] + total[3] == 0 ? "All $(thousands(total[1]))" : "$(thousands(total[1])) of $(thousands(sum(total)))",
        " valid systems `:all` found on 4-5 keep both parts at their fewest species.")
smaller = [cc for cc in keys(capped) if cc != (6, 6)]
println("- Starting systems at the cap: $(thousands(capped[(6, 6)][1])) of $(thousands(capped[(6, 6)][2])) starting choices ",
        "in 6-6, ", all(cc -> capped[cc][1] == 0, smaller) ? "none in the smaller classes." :
        "and " * join(("$(capped[cc][1]) in $(cc[1])-$(cc[2])" for cc in smaller if capped[cc][1] > 0), ", ") * ".")
motivated = [(4, 5), (5, 5), (4, 6), (5, 6), (6, 6)]
share(c, j) = first(atfloorby[c][j]) / last(atfloorby[c][j])
function span(v)
    lo, hi = round.(Int, 100 .* extrema(v))
    return lo == hi ? "$lo%" : "$lo-$hi%"
end
println("- Over every saved pair search of 4-5 to 6-6, $(span([share(c, 4) for c in motivated])) of each class's ",
        "slowest 10% ended at their floor, against $(span([share(c, 2) for c in motivated])) of its fastest 10% and ",
        "$(span([share(c, 3) for c in motivated])) of all:\n")
cellof((a, b)) = "$a/$b ($(round(Int, 100a / b))%)"
println("| Class | Pairs | Fastest 10% | All | Slowest 10% | Slowest 5% |")
println("|---|---|---|---|---|---|")
for c in motivated
    println("| $(c[1])-$(c[2]) | $(last(atfloorby[c][3])) | ", join(cellof.(atfloorby[c][[2, 3, 4, 5]]), " | "), " |")
end
println()
print(String(take!(io)))
