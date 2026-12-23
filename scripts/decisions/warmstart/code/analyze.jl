### The warm-start benchmarks' analysis, from the CSV files measure.jl writes to ../data, needing nothing
### else. Prints what ../output/analysis.txt holds: (0) the sentences DECISIONS.md and the README quote,
### every number in them computed here; (1) how often :all finds a witness :cross misses; (2) each class's
### estimated total time with each warm start tried before the full search, against the full search alone;
### (3) a budget for the best-first warm start.
###   julia scripts/decisions/warmstart/code/analyze.jl > scripts/decisions/warmstart/output/analysis.txt
using Printf, Random, Statistics

function read_csv(file)
    header, lines... = readlines(joinpath(@__DIR__, "..", "data", file))
    value(x) = isempty(x) ? nothing : x == "true" ? true : x == "false" ? false :
               something(tryparse(Int, x), tryparse(Float64, x), x)
    return [Dict(zip(split(header, ","), value.(split(l, ",")))) for l in lines]
end
rows = read_csv("classes.csv")
fair = read_csv("fair66.csv")

# A sampled pair stands for its stratum: weight N / the pairs sampled from it; 1 for a whole class.
weight(r) = r["stratum"] == 0 ? 1.0 : r["N"] / count(x -> x["class"] == r["class"] && x["stratum"] == r["stratum"], rows)
# The 6-6 pairs at or above the 0.95 quantile without a fresh search: their saved time over the median ratio of
# saved to fresh time of the fair66 pairs as slow (saved time at least 0.9 of the stratum's least).
cut = minimum(r["saved_time"] for r in rows if r["class"] == "6-6" && r["stratum"] == 4)
ratios = [f["saved_time"] / f["fresh_time"] for f in fair if f["saved_time"] >= 0.9cut]
ratio = median(ratios)
fresh(r) = isnothing(r["fresh_time"]) ? r["saved_time"] / ratio : r["fresh_time"]
classes = sort(unique(r["class"] for r in rows))

# A warm start tried first costs its time, and on a miss the full search's too.
const MODES = [("cross_breadth", ":cross breadth, witness"), ("cross_best", ":cross best, witness"),
               ("cross_full", ":cross breadth, no stop"), ("all_breadth", ":all breadth, witness")]
total(rs, m) = sum(r -> weight(r) * (r["$(m)_time"] + (r["$(m)_hit"] ? 0.0 : fresh(r))), rs)
fullt(rs) = sum(r -> weight(r) * fresh(r), rs)
# A 90% interval by resampling each stratum's pairs.
function boot(rs, m; B=2000, rng=Xoshiro(1))
    groups = [filter(r -> r["stratum"] == h, rs) for h in unique(r["stratum"] for r in rs)]
    q = map(1:B) do _
        s = [g[rand(rng, 1:length(g), length(g))] for g in groups]
        sum(total(g, m) for g in s) / sum(fullt(g) for g in s)
    end
    return quantile(q, (0.05, 0.95))
end
# A best-first warm start cut off at a budget costs the share of its run before the cutoff, assuming steady
# progress, then the full search; a hit within the budget costs its time alone.
function share(rs, x, B)
    T = sum(rs) do r
        t, v, hit = r["cross_best_time"], x(r), r["cross_best_hit"]
        weight(r) * (hit && v <= B ? t : t * min(1.0, B / max(v, 1e-9)) + fresh(r))
    end
    return 100T / fullt(rs), count(r -> r["cross_best_hit"] && x(r) > B, rs)
end

### (0) The sentences quoted in DECISIONS.md and the README, with every number computed from the data.
classrows(c) = filter(r -> r["class"] == c, rows)
fmt(x, d) = d == 0 ? string(round(Int, x)) : string(round(x; digits=d))
function span(v, d)
    lo, hi = fmt.(extrema(v), d)
    return lo == hi ? lo : "$lo-$hi"
end
wsum(f, rs) = sum(r -> weight(r) * f(r), rs)
pct(x) = fmt(100x, 0) * "%"
println("(0) The numbers quoted in DECISIONS.md and the README, computed from the CSV files\n")

disagree = count(r -> r["all_breadth_hit"] != r["cross_breadth_hit"], rows)
belowall = count(r -> !isnothing(r["all_breadth_low"]) && r["all_breadth_low"] < r["floor"], rows)
tratio(c) = wsum(r -> r["all_breadth_time"], classrows(c)) / wsum(r -> r["cross_breadth_time"], classrows(c))
eratio(c) = wsum(r -> r["all_breadth_enum"], classrows(c)) / wsum(r -> r["cross_breadth_enum"], classrows(c))
rest = filter(!=("4-4"), classes)
println("- On the $(length(rows)) pairs, `:all` found a witness in ",
        disagree == 0 ? "exactly the pairs `:cross` did" : "$disagree pairs where `:cross` did not, or the reverse,",
        belowall == 0 ? " and never went below the floor" : " and went below the floor in $belowall",
        ", at $(span(tratio.(rest), 2))× the time on $(first(rest)) to $(last(rest)) ($(fmt(tratio("4-4"), 2))× on 4-4's ",
        "$(length(classrows("4-4"))) pairs), with $(span(100 .* (eratio.(classes) .- 1), 0))% more enumerations.")

freshhits = filter(r -> r["cross_breadth_hit"] && !isnothing(r["fresh_low"]), rows)
same = count(r -> r["cross_breadth_low"] == r["fresh_low"], freshhits)
println("- ", same == length(freshhits) ? "Every hit" : "$same of $(length(freshhits)) hits", " had the fresh search's fewest species ",
        "($(length(freshhits)) pairs with a fresh search).")

hitshare(rs) = wsum(r -> r["cross_best_hit"], rs) / wsum(r -> 1, rs)
best(c) = total(classrows(c), "cross_best") / fullt(classrows(c))
breadth(c) = total(classrows(c), "cross_breadth") / fullt(classrows(c))
budget500(c) = share(classrows(c), r -> r["cross_best_enum"], 500)
println("- Trying the warm start first, with the full search only where it misses, settles a whole class in ",
        "$(span(100 .* best.(classes), 0))% of the full search's time best-first, $(span(100 .* breadth.(classes), 0))% ",
        "breadth-first. As a share of the full search alone over each class:\n")
println("| Class | Full search alone | Hits | Best-first | Breadth-first | Best-first, 500-enumeration budget |")
println("|---|---|---|---|---|---|")
for c in classes
    println("| $c | $(@sprintf("%.2f", fullt(classrows(c)) / 3600)) h | $(pct(hitshare(classrows(c)))) | $(pct(best(c))) | ",
            "$(pct(breadth(c))) | $(fmt(budget500(c)[1], 0))% |")
end

r66 = classrows("6-6")
top = filter(r -> r["stratum"] in (3, 4), r66)
tophits = filter(r -> r["cross_best_hit"], top)
println("\n- ", length(tophits) == length(top) ? "Every" : "$(length(tophits)) of $(length(top))",
        " sampled 6-6 pair above the 0.8 quantile of saved time hit, best-first in at most ",
        "$(fmt(maximum(r["cross_best_time"] for r in tophits), 0)) s: about $(fmt(fullt(top) / 3600, 0)) h of full search ",
        "for the class's slowest fifth reduced to $(fmt(total(top, "cross_best") / 60, 0)) minutes.")
low = filter(r -> r["stratum"] == 1, r66)
miss = filter(r -> !r["cross_best_hit"], r66)
strata = sort(unique(r["stratum"] for r in miss))
println("- Below the median $(count(r -> r["cross_best_hit"], low)) of $(length(low)) hit. 6-6's $(length(miss)) sampled ",
        "misses, ", maximum(strata) <= 2 ? "all below the 0.8 quantile" : "in strata $strata", ", took ",
        "$(span([r["cross_best_time"] for r in miss], 0)) s best-first (median $(fmt(median(r["cross_best_time"] for r in miss), 0)) s), ",
        "against $(span(fresh.(miss), 0)) s (median $(fmt(median(fresh.(miss)), 0)) s) for the full search.")

prior = read_csv("prior66.csv")
println("- A miss passed on as the prior of the full search saves it only ",
        "$(span([100(1 - p["ext_enum_run"] / p["ext_enum"]) for p in prior], 1))% of its enumerations ($(length(prior)) pairs).")

hitmax(c) = maximum((r["cross_best_enum"] for r in classrows(c) if r["cross_best_hit"]); init=0)
missmax(c) = maximum((r["cross_best_enum"] for r in classrows(c) if !r["cross_best_hit"]); init=0)
lost500 = sum(c -> budget500(c)[2], classes)
println("- The largest best-first hit took ", join(("$(hitmax(c)) ($c)" for c in classes), ", "), " enumerations, the ",
        "largest miss ", join(("$(missmax(c)) ($c)" for c in classes), ", "), ". A budget of 500 enumerations loses ",
        lost500 == 0 ? "no hit in any class" : "$lost500 hits", ", and brings 6-6 to $(fmt(budget500("6-6")[1], 0))%.\n")
modeled = filter(r -> isnothing(r["fresh_time"]), rows)
@printf("6-6 stratum-4 fresh times modeled as saved / %.1f (median of %d measured, range %.1f-%.1f); %d of %d modeled, whose saved searches took %.1f-%.1f h\n",
        ratio, length(ratios), extrema(ratios)..., length(modeled), length(rows), (extrema(r["saved_time"] for r in modeled) ./ 3600)...)
s4(c) = wsum(fresh, filter(r -> r["stratum"] == 4, classrows(c))) / wsum(fresh, classrows(c))
sampled = filter(c -> any(r -> r["stratum"] == 4, classrows(c)), classes)
println("Stratum 4, the slowest 5% of a sampled class's pairs, takes ", join(("$(pct(s4(c))) ($c)" for c in sampled), ", "),
        " of the class's full search time\n")

println("(1) :all vs :cross, breadth, witness: pairs (weighted share of the class)")
@printf("%-7s %5s | %-14s %-14s %-14s %-14s | %-22s\n", "class", "pairs", "both hit", ":all only", ":cross only", "both miss", "time :all / :cross")
for c in classes
    rs = filter(r -> r["class"] == c, rows); W = sum(weight, rs)
    f(p) = (n = count(p, rs); s = sum(weight, filter(p, rs); init=0.0) / W; @sprintf("%3d (%5.1f%%)", n, 100s))
    a, x = (r -> r["all_breadth_hit"]), (r -> r["cross_breadth_hit"])
    tr = sum(r -> weight(r) * r["all_breadth_time"], rs) / sum(r -> weight(r) * r["cross_breadth_time"], rs)
    @printf("%-7s %5d | %-14s %-14s %-14s %-14s | %.2f\n", c, length(rs), f(r -> a(r) && x(r)), f(r -> a(r) && !x(r)),
            f(r -> !a(r) && x(r)), f(r -> !a(r) && !x(r)), tr)
end
below = filter(r -> !isnothing(r["all_breadth_low"]) && r["all_breadth_low"] < r["floor"], rows)
println(":all witness below the floor: ", isempty(below) ? "none" : [(r["class"], r["key"]) for r in below])

println("\n(2) estimated total time over the whole class, lone search on 8 threads")
for c in classes
    rs = filter(r -> r["class"] == c, rows); W = sum(weight, rs); F = fullt(rs)
    @printf("\n%s: %d pairs in the class, %d measured; full search alone %.2f h\n", c, round(Int, W), length(rs), F / 3600)
    @printf("  %-25s %8s %10s %18s %10s %10s %12s\n", "warm start first", "hit", "total h", "vs full (90%)", "saved h", "lost h", "worst miss")
    for (m, name) in MODES
        hit = r -> r["$(m)_hit"]
        T = total(rs, m); lo, hi = boot(rs, m)
        saved = sum(r -> weight(r) * (fresh(r) - r["$(m)_time"]), filter(hit, rs); init=0.0)
        lost = sum(r -> weight(r) * r["$(m)_time"], filter(!hit, rs); init=0.0)
        worst = maximum((r["$(m)_time"] for r in rs if !hit(r)); init=0.0)
        @printf("  %-25s %7.1f%% %10.2f %6.1f%% (%4.0f-%4.0f) %10.2f %10.2f %10.0f s\n", name, 100 * sum(weight, filter(hit, rs); init=0.0) / W,
                T / 3600, 100T / F, 100lo, 100hi, saved / 3600, lost / 3600, worst)
    end
    h = filter(r -> r["cross_breadth_hit"] && !isnothing(r["fresh_low"]), rs)
    @printf("  hits vs fresh low: floor better %d, equal %d, worse %d\n", count(r -> r["floor"] < r["fresh_low"], h),
            count(r -> r["floor"] == r["fresh_low"], h), count(r -> r["floor"] > r["fresh_low"], h))
end

println("\n(3) best-first (:cross, witness) hits and misses: max (and 90th percentile) time and enumerations")
for c in classes
    rs = filter(r -> r["class"] == c, rows)
    h, m = filter(r -> r["cross_best_hit"], rs), filter(r -> !r["cross_best_hit"], rs)
    q(v) = isempty(v) ? "-" : @sprintf("%7.1f (%6.1f)", maximum(v), quantile(v, 0.9))
    qe(v) = isempty(v) ? "-" : @sprintf("%6d (%5d)", maximum(v), round(Int, quantile(v, 0.9)))
    @printf("%s hits %2d: %s s, %s enum | misses %2d: %s s, %s enum | fresh median %.1f s\n", c, length(h),
            q([r["cross_best_time"] for r in h]), qe([r["cross_best_enum"] for r in h]), length(m),
            q([r["cross_best_time"] for r in m]), qe([r["cross_best_enum"] for r in m]), median(fresh.(rs)))
end
for (name, x, Bs) in (("seconds", r -> r["cross_best_time"], (Inf, 60, 30, 20, 10, 5, 2)),
                      ("enumerations", r -> r["cross_best_enum"], (Inf, 5000, 2000, 1000, 500, 200, 100)))
    println("\nclass total as % of the full search alone (hits lost), budget in $name")
    @printf("%-7s", "class"); foreach(B -> @printf("%14s", B == Inf ? "none" : string(B)), Bs); println()
    for c in classes
        rs = filter(r -> r["class"] == c, rows)
        @printf("%-7s", c); foreach(B -> (s = share(rs, x, B); @printf("%9.0f%% (%d)", s...)), Bs); println()
    end
end
