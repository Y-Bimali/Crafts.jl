### Figures of the polyomino searches of run/polyomino_searches.jl, from their class files, into
### figs/polyomino-searches:
### - `figure_computation`: per class, the outcomes of the attempted merges (pruned, known, records), the
###   verdicts on the records (not bounded, undesignable, valid but not kept, kept), and the calls to
###   polyenum and designable_hull, as shares, means per tree, and totals per class, in a 3x3 grid,
### - `figure_pair_grid`: for each pair class `a + b` of tetrominoes to hexominoes, the final species
###   count of each target alone against the other's, as pie charts split by the pair's own, in a 3x3 grid,
### - `figure_pair_vs_singles`: the pair's final species count against the sum, min and max of its
###   targets' alone, every pair class at once, and the distribution of the pair's per class,
### - `figure_species_tables`: one figure per pair class, its pairs drawn as a table by the pair's final
###   species count, each polyomino colored by its own, see `plot_species_table` of
###   lib/plotting/plotspeciestable.jl,
### - `figure_min_nspc_nstruct`: per class, each tree's lowest level, the fewest structures any of its systems
###   allows against its species count, see `plot_multiplicity_grid` of lib/plotting/plotmultiplicitygrid.jl.
### The "final" species count of a search is that of its lowest level, the fewest species of any valid
### rule set it found.
###
### Each function takes keywords for the choices still open, orderings, scales, spreading of the points,
### and writes to a file named after those that differ from the defaults unless given `filename`, so that
### the defaults get the bare name, e.g. computation.png, and variants sit beside it.
### `double = true` counts every target, each mirror image too; the default counts each target and its
### mirror image once, as the searches ran, only the targets in `results`, not those in `mirrors`.
###
### Reads the class files with JLD2 alone, without the search. Run from Crafts.jl, in the plotting
### environment, in the REPL:
###     julia --project=scripts/plotting
###     julia> include("scripts/plotting/polyomino_pair_figs.jl")
### or from the terminal: `julia --project=scripts/plotting scripts/plotting/polyomino_pair_figs.jl`, which makes
### the figures of `plot_polyomino_searches`. Defining `PLOT = false` before the include only defines
### everything; then e.g. `figure_computation(load_searches(); pairorder=:max)`.

using JLD2, CairoMakie, Random
include("../lib/paths.jl")
include("../lib/plotting/plotspeciestable.jl")
include("../lib/plotting/plotmultiplicitygrid.jl")

const SOURCE = ("search-trees", "polyominoes")
const OUTDIR = ("polyomino-searches",)

const SINGLE_SIZES = 4:8
const PAIR_CLASSES = [(4, 4), (4, 5), (5, 5), (4, 6), (5, 6), (6, 6)]

classfile(c) = datapath(SOURCE..., length(c) == 1 ? "singles-$(c[1]).jld2" : "pairs-$(c[1])-$(c[2]).jld2")
classlabel(c) = join(c, "+")

### Data

"""
    load_searches(classes=[singles; pairs]; file=classfile)

Return a `Dict` from each class, `(n,)` or `(n1, n2)`, to a named tuple of its file's `stats`, `times`
and `mirrors`, the keys it searched, `searched`, `final`, the final species count of every key,
`minstructures`, the fewest structures allowed by any system on the lowest level of every key, for a
pair class `separated`, whether every system on the lowest level of every key keeps its two targets apart,
see `_lowest_separated`, the mirror-linked ones given those of their image, and `params`, the search parameters of its searches, the
same for all of a class. `file` gives the path of a class's file, so that classes can come from different
runs.
"""
function load_searches(classes=[[(n,) for n in SINGLE_SIZES]; PAIR_CLASSES]; file=classfile)
    return Dict(map(classes) do c
        saved = load(file(c))
        results, mirrors = saved["results"], saved["mirrors"]
        final = Dict{Any,Int}(k => lowest_species(r) for (k, r) in results)
        minstructures = Dict{Any,Int}(k => _lowest_minstructures(r) for (k, r) in results)
        # A mirror image keeps its targets apart where its image does.
        separated = Dict{Any,Bool}(k => _lowest_separated(r, c[1]) for (k, r) in results if length(c) == 2)
        for (k, src) in mirrors
            final[k], minstructures[k] = final[src], minstructures[src]
            length(c) == 2 && (separated[k] = separated[src])
        end
        c => (; stats=saved["stats"], times=saved["times"], mirrors, searched=sort!(collect(keys(results))), final,
              minstructures, separated, params=first(values(saved["params"])))
    end)
end


# The fewest structures any system on the lowest level of a compact output allows, its `nstructures`.
function _lowest_minstructures(r)
    species = system_nspecies(r)
    return Int(minimum(r.nstructures[species .== minimum(species)]))
end

"""
    _lowest_separated(r, n1)

Whether every system on the lowest level of `r`, a pair's `compact_output`, keeps the pair's two targets
apart, its rule set two rule sets side by side, one per target: none of its species merges a species of
the first target, the seed's first `n1`, with one of the second. Each system's vertices, as sets of seed
species, are replayed from the seed's along first parents, as `stored_forms` rebuilds its form, each
merge `(i, j, Δψ)` putting vertex `j` into `i` and dropping it; only which target each vertex is of is kept.
A merge of a vertex of each target makes a system, and all made from it, mix the two. Reads the merges
directly, without `Crafts`, as `store.jl` packs them.
"""
function _lowest_separated(r, n1)
    0 < n1 < r.nseed || throw(ArgumentError("a first target of $n1 of $(r.nseed) seed species"))
    nsys = length(r.expanded)
    parents = stored_firstparents(r)
    # The target of each vertex of a system that keeps them apart, `nothing` for one that mixes them.
    sides = Vector{Union{Nothing,Vector{Int8}}}(nothing, nsys)
    sides[1] = Int8[s <= n1 ? 1 : 2 for s in 1:r.nseed]
    for v in 2:nsys  # every system after its parents
        side = sides[parents[v]]
        isnothing(side) && continue
        m = r.merges[v]
        i, j = Int(m >> 10) + 1, Int(m >> 4 & 0x3f) + 1
        side[i] == side[j] && (sides[v] = deleteat!(copy(side), j))
    end
    species = system_nspecies(r)
    return all(!isnothing, sides[species .== minimum(species)])
end

# The keys counted: those searched, or with `double`, every key, mirror images too.
countedkeys(d, double) = double ? sort!(collect(keys(d.final))) : d.searched
# A search's count of `name`, through its mirror link; 0 for a count it lacks.
stat(d, k, name) = float(get(d.stats[get(d.mirrors, k, k)], name, 0))

# The quantities of a search the figures use, derived from its stats as the identities of
# `_search_designs_target_vmf` give them: records = notbounded + exact + withvariants + undesignable, so
# that `notbounded` is the records that enumerated Unbounded, TooLarge or TooManyStructures.
function quantities(d, k)
    s(name) = stat(d, k, name)
    valid = s(:exact) + s(:withvariants)
    return (; pruned=s(:pruned), known=s(:known), records=s(:records),
            notbounded=s(:records) - valid - s(:undesignable), undesignable=s(:undesignable),
            notkept=valid - s(:kept), kept=s(:kept),
            enumerations=s(:enumerations), lps=s(:lps), time_enumerating=s(:time_enumerating),
            time_hull=s(:time_hull))
end

# The totals of each quantity over a class's counted keys, and their number.
function classtotals(d; double=false)
    ks = countedkeys(d, double)
    qs = [quantities(d, k) for k in ks]
    return (; n=length(ks), (name => sum(getfield(q, name) for q in qs) for name in keys(first(qs)))...)
end

### Ordering of the classes

"""
    class_order(classes; layout=:separate, pairorder=:sum, tiebreak=:smallfirst)

Order `classes` for the x axis. `layout = :separate` puts the singles, smallest first, left of the pairs;
`:interleaved` sorts singles and pairs together. The pairs, and with `:interleaved` the singles among
them, go by `pairorder`, `:sum` of their sizes or `:max`, ties broken by the other key, the `max` under
`:sum` and the `min` under `:max`, a single counting `n` as its max and 0 as its min, ascending with
`tiebreak = :smallfirst`, descending with `:largefirst`. So under `:max`, `:smallfirst` puts each single
before the pairs of its size, as 5, 4+5, 5+5, and `:largefirst` after them, as 5+5, 4+5, 5.
"""
function class_order(classes; layout=:separate, pairorder=:sum, tiebreak=:smallfirst)
    pairorder in (:sum, :max) || throw(ArgumentError("pairorder is :sum or :max"))
    tiebreak in (:smallfirst, :largefirst) || throw(ArgumentError("tiebreak is :smallfirst or :largefirst"))
    primary(c) = pairorder == :sum ? sum(c) : maximum(c)
    secondary(c) = pairorder == :sum ? maximum(c) : (length(c) == 1 ? 0 : minimum(c))
    key(c) = (primary(c), tiebreak == :smallfirst ? secondary(c) : -secondary(c))
    singles = sort([c for c in classes if length(c) == 1])
    pairs = sort([c for c in classes if length(c) == 2]; by=key)
    layout == :separate && return [singles; pairs]
    layout == :interleaved && return sort([singles; pairs]; by=key)
    throw(ArgumentError("layout is :separate or :interleaved"))
end

# `layout`, per row of figure 1, as a tuple of three, a single Symbol standing for all three.
_rowlayouts(layout::Symbol) = (layout, layout, layout)
_rowlayouts(layout) = Tuple(layout)
_layoutabbrev = Dict(:separate => "sep", :interleaved => "int")
function ordertag(; layout, pairorder, tiebreak, pairlines=:families)
    ls = _rowlayouts(layout)
    l = allequal(ls) ? string(ls[1]) : join((_layoutabbrev[x] for x in ls), "-")
    return "$(l)_$(pairorder)-$(tiebreak)" * (pairlines == :families ? "" : "_$pairlines")
end
# The suffix of a file name for `double`, nothing for the default.
doubletag(double) = double ? "_double" : ""
function ordertext(; layout, pairorder, tiebreak)
    ties = tiebreak == :smallfirst ? "smaller" : "larger"
    other = pairorder == :sum ? "max" : "min"
    word(l) = l == :separate ? "singles left of pairs" : "singles among the pairs"
    ls = _rowlayouts(layout)
    # Runs of rows with the same layout, as "rows 1–2: …".
    runs = Tuple{Int,Int,Symbol}[]
    for (i, l) in enumerate(ls)
        !isempty(runs) && runs[end][3] == l ? (runs[end] = (runs[end][1], i, l)) : push!(runs, (i, i, l))
    end
    where = length(runs) == 1 ? word(ls[1]) :
            join(((a == b ? "row $a" : "rows $(a)–$(b)") * ": $(word(l))" for (a, b, l) in runs), "; ")
    return uppercasefirst(where) * ". Pairs by the $pairorder of their sizes, ties by the $ties $other first"
end
counttext(double) = double ? "every target and its mirror image counted" : "a target and its mirror image counted once"

### Style

const INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
const PKR = (pruned="#7a3fc4", known="#2a78d6", records="#1baf7a")
const PKR_NAMES = (pruned="pruned", known="known", records="records")
const UUNK = (notbounded="#eb6834", undesignable="#e8b52a", notkept="#a8d98a", kept="#1f9e4a")
const UUNK_NAMES = (notbounded="not bounded", undesignable="undesignable", notkept="valid, not kept",
                    kept="valid, kept")
const CALLS = (enumerations="#0f7f8c", lps="#c2255c")
const CALL_NAMES = (enumerations="polyenum (enumerations)", lps="designable_hull (LPs)")
const CALL_TIMES = (enumerations=:time_enumerating, lps=:time_hull)

# Colors of the pair classes: `:ryb`, the equal-size pairs the primaries red, yellow, blue and each other
# pair the secondary between its two sizes' primaries, 4+5 orange, 5+6 green, 4+6 purple; or `:rgb`, the
# equal-size pairs red, green, blue and the others their additive mixes.
const PAIR_PALETTES = (
    ryb=Dict((4, 4) => "#d62d2d", (5, 5) => "#e0b81f", (6, 6) => "#2a5fd6",
             (4, 5) => "#f08a24", (4, 6) => "#8a3fc0", (5, 6) => "#2e9e44"),
    rgb=Dict((4, 4) => "#d62d2d", (5, 5) => "#2e9e44", (6, 6) => "#2a5fd6",
             (4, 5) => "#c9a227", (4, 6) => "#b8379f", (5, 6) => "#1c9fae"))
# The pair classes in the order of their hues around the color wheel, red, orange, yellow, green, blue,
# purple, in either palette: each mixed pair between the two equal-size pairs it mixes, 4+6 closing the
# wheel between 6+6 and 4+4. The order of the legend, the curves and the wedges of the pies.
const WHEEL_ORDER = [(4, 4), (4, 5), (5, 5), (5, 6), (6, 6), (4, 6)]

const AXSTYLE = (; xgridvisible=false, ygridcolor=GRID, leftspinevisible=false, rightspinevisible=false,
                 topspinevisible=false, bottomspinecolor=MUTED, ytickcolor=MUTED, xtickcolor=MUTED,
                 xticklabelcolor=MUTED, yticklabelcolor=MUTED, titlealign=:left, titlesize=15,
                 xlabelcolor=MUTED, ylabelcolor=MUTED)
const SQUARESTYLE = (; AXSTYLE..., xgridvisible=true, xgridcolor=GRID, leftspinevisible=true,
                     leftspinecolor=MUTED)

function _theme!()
    set_theme!(fontsize=14, textcolor=INK)
end

# Heading and subheading above a figure's grid.
function _heading!(fig, title, subtitle; span=:)
    Label(fig[-1, span], title; fontsize=21, font=:bold, halign=:left, tellwidth=false)
    Label(fig[0, span], subtitle; fontsize=13, color=MUTED, halign=:left, justification=:left, tellwidth=false)
end

_savefig(filename, fig) = (save(filename, fig; px_per_unit=1.5); println("saved ", filename); fig)

### Figure 1: computation

# Data values for a log axis: non-positive ones left out, as gaps.
_forscale(ys, scale) = scale === identity ? ys : [y > 0 ? y : NaN for y in ys]

# The groups of classes, as positions in `classes`, that `_classlines!` joins: the singles; and the pairs,
# all in one with `pairlines = :all`, or with `:families` one group per size, the pairs that have a
# target of that size, so 4+4, 4+5, 4+6, then 4+5, 5+5, 5+6, then 4+6, 5+6, 6+6.
function _linegroups(classes; pairlines=:families)
    groups = [findall(c -> length(c) == 1, classes)]
    pairs = findall(c -> length(c) == 2, classes)
    if pairlines == :all
        push!(groups, pairs)
    elseif pairlines == :families
        for n in sort!(unique(x for i in pairs for x in classes[i]))
            push!(groups, [i for i in pairs if n in classes[i]])
        end
    else
        throw(ArgumentError("pairlines is :families or :all"))
    end
    return filter(g -> !isempty(g), groups)
end

# Lines through the classes' values at `xs`, singles dashed and pairs solid, never joined to each other,
# the pairs in the groups of `_linegroups`.
function _classlines!(ax, classes, xs, ys; color, scale, pairlines=:families, markers=fill(:circle, length(xs)))
    ys = _forscale(ys, scale)
    for idx in _linegroups(classes; pairlines)
        single = length(classes[idx[1]]) == 1
        lines!(ax, xs[idx], ys[idx]; color, linewidth=2, linestyle=single ? :dash : :solid)
    end
    scatter!(ax, xs, ys; color, marker=markers, markersize=[m == :circle ? 9 : 12 for m in markers],
             strokecolor=:white, strokewidth=1.5)
end

# The markers of the classes sharing a column of the line plots, told apart by shape.
const SHARED_MARKERS = (:diamond, :rect, :utriangle)

# The x positions of `classes`, in order, for the line plots: one column each, or with `collapse`, under a
# layout of singles left of pairs, the pairs placed by their total number of cells, so that 5+5 and 4+6
# share a column and each line of pairs sharing a size, as `_linegroups` makes them, is evenly spaced.
function _linexs(classes; collapse=true)
    nsingles = count(c -> length(c) == 1, classes)
    separate = all(length(classes[i]) == 1 for i in 1:nsingles)
    (collapse && separate) || return collect(1:length(classes))
    lo = minimum(sum(c) for c in classes if length(c) == 2)
    return [length(c) == 1 ? i : nsingles + 1 + sum(c) - lo for (i, c) in enumerate(classes)]
end

# Ticks for a log axis over `ys`: 1, 2, 5 or 1, 3 or 1 per decade, as many decades as it spans.
function _logticks(ys)
    lo, hi = extrema(ys)
    a, b = floor(Int, log10(lo)), ceil(Int, log10(hi))
    mults = b - a <= 2 ? (1, 2, 5) : b - a <= 4 ? (1, 3) : (1,)
    vals = [m * 10.0^k for k in a:b for m in mults if lo / 1.6 <= m * 10.0^k <= hi * 1.6]
    return vals, _ticklabel.(vals)
end
const _SUPERSCRIPTS = Dict(zip("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
function _ticklabel(v)
    1e-3 <= v < 1e4 && return replace(string(round(v; sigdigits=2)), r"\.0$" => "")
    k = floor(Int, log10(v) + 1e-9)
    m = round(Int, v / 10.0^k)
    return (m == 1 ? "" : "$m×") * "10" * map(c -> _SUPERSCRIPTS[c], string(k))
end

# A 100% stacked bar per class of the `parts` of `rows`.
function _sharebars!(ax, rows, parts, colors)
    for (i, r) in enumerate(rows)
        total = sum(getfield(r, p) for p in parts)
        bottom = 0.0
        for p in parts
            h = total > 0 ? getfield(r, p) / total : 0.0
            h > 0 && barplot!(ax, [i], [bottom + h]; fillto=bottom, color=colors[p], width=0.72,
                              strokecolor=:white, strokewidth=1.5)
            h ≥ 0.08 && text!(ax, i, bottom + h / 2; text="$(round(Int, 100h))", align=(:center, :center),
                              color=:white, fontsize=11, font=:bold)
            bottom += h
        end
    end
end

const FIG1_YSCALES = (pkr_mean=log10, pkr_total=log10, uunk_mean=log10, uunk_total=log10, percall=log10,
                      calls_mean=log10, calls_total=log10)

"""
    figure_computation(data=load_searches(); layout=:separate, pairorder=:max,
                       tiebreak=:smallfirst, pairlines=:families, collapse=true, double=false,
                       yscales=(;), classes=keys(data), tag="", filename=…)

The computation of the searches, per class, in a 3x3 grid: rows the merge outcomes (pruned, known,
records), the verdicts on the records (not bounded, undesignable, valid but not kept, kept), and the calls
to polyenum and designable_hull; columns the shares of each class as a 100% stacked bar, the means per tree,
and the totals per class, except that the calls' first column is the mean time per call. The classes go
as `class_order` orders them, see it for `layout`, `pairorder` and `tiebreak`, `layout` given per row as a
tuple of three or for all rows as one Symbol; the default orders the pairs 4+4, 4+5, 5+5, 4+6, 5+6, 6+6,
the singles left of them in every row. The lines join the pairs as `_linegroups` groups them by
`pairlines`; with `collapse`, the line plots place the pairs by their total number of cells, as `_linexs`
does, 5+5 and 4+6 in one column, each with its own marker, the stacked bars keeping a column per class.
`yscales` overrides the `FIG1_YSCALES` of the line plots, `identity` or `log10`, by their names there.
Returns the figure.
"""
function figure_computation(data=load_searches(); layout=:separate, pairorder=:max,
                            tiebreak=:smallfirst, pairlines=:families, collapse=true, double=false,
                            yscales=(;), classes=collect(keys(data)), tag="",
                            filename=figspath(OUTDIR..., "computation" *
                                              ((layout, pairorder, tiebreak, pairlines) == (:separate, :max, :smallfirst, :families) ?
                                               "" : "_" * ordertag(; layout, pairorder, tiebreak, pairlines)) *
                                              "$(collapse ? "" : "_uncollapsed")$(doubletag(double))$tag.png"))
    _theme!()
    scales = merge(FIG1_YSCALES, yscales)
    totals = Dict(c => classtotals(data[c]; double) for c in classes)

    fig = Figure(size=(1600, 1250), backgroundcolor=:white)
    _heading!(fig, "Computation of the polyomino searches, by class",
              "$(ordertext(; layout, pairorder, tiebreak)); $(counttext(double)).\nUnder each class, its number of trees. Singles dashed; each solid line joins the pairs that share a size.";
              span=1:3)

    # Each row: its classes in order, and its three plots.
    ticklabels(cs, rs) = (join(classlabel.(cs), "/") * "\n" * join((x.n for x in rs), "/"))
    function row!(r, rowlayout, share, plots)
        order = class_order(classes; layout=rowlayout, pairorder, tiebreak)
        rows = [totals[c] for c in order]
        ns = [x.n for x in rows]
        n = length(order)
        xticks = (1:n, ["$(classlabel(c))\n$(x.n)" for (c, x) in zip(order, rows)])
        ax(pos, title, ylabel; scale=identity) =
            Axis(pos; AXSTYLE..., title, ylabel, xticks, xticklabelsize=12, yscale=scale, limits=((0.4, n + 0.6), nothing))
        total(p) = [getfield(x, p) for x in rows]
        if !isnothing(share)
            title, ylabel, parts, colors = share
            a = ax(fig[r, 1], title, ylabel)
            ylims!(a, 0, 1)
            a.ytickformat = v -> string.(round.(Int, 100v)) .* "%"
            _sharebars!(a, rows, parts, colors)
        end
        # The line plots, their classes at `_linexs`, the classes sharing a column told apart by marker.
        xs = _linexs(order; collapse)
        cols = sort!(unique(xs))
        shared = [i for i in eachindex(xs) if count(==(xs[i]), xs) > 1]
        markers = fill(:circle, length(xs))
        foreach(((k, i),) -> markers[i] = SHARED_MARKERS[k], enumerate(shared))
        foreach(i -> markerclasses[order[i]] = markers[i], shared)
        lineticks = (cols, [ticklabels(order[xs .== x], rows[xs .== x]) for x in cols])
        for (col, title, ylabel, scale, series) in plots
            a = ax(fig[r, col], title, ylabel; scale)
            a.xticks = lineticks
            xlims!(a, 0.4, maximum(xs) + 0.6)
            ys = [f(total, ns) for (f, _) in series]
            foreach(((y, (_, color)),) -> _classlines!(a, order, xs, y; color, scale, pairlines, markers), zip(ys, series))
            scale === log10 && (a.yticks = _logticks(filter(y -> y > 0, reduce(vcat, ys))))
        end
    end
    markerclasses = Dict{Any,Symbol}()
    mean(p) = (total, ns) -> total(p) ./ ns
    sum_(p) = (total, ns) -> total(p)
    ls = _rowlayouts(layout)

    # Row 1: merge outcomes.
    row!(1, ls[1], ("Merge outcomes, share", "share of merges", keys(PKR), PKR),
         [(2, "Merge outcomes, mean per tree", "merges per tree", scales.pkr_mean, [(mean(p), PKR[p]) for p in keys(PKR)]),
          (3, "Merge outcomes, total per class", "merges", scales.pkr_total, [(sum_(p), PKR[p]) for p in keys(PKR)])])
    # Row 2: verdicts on the records.
    row!(2, ls[2], ("Record verdicts, share", "share of records", keys(UUNK), UUNK),
         [(2, "Record verdicts, mean per tree", "records per tree", scales.uunk_mean, [(mean(p), UUNK[p]) for p in keys(UUNK)]),
          (3, "Record verdicts, total per class", "records", scales.uunk_total, [(sum_(p), UUNK[p]) for p in keys(UUNK)])])
    # Row 3: calls. For the pairs nearly every enumeration goes on to an LP, so their lines of calls overlap.
    percall(p) = (total, ns) -> total(CALL_TIMES[p]) ./ max.(total(p), 1)
    row!(3, ls[3], nothing,
         [(1, "Time per call, mean", "seconds per call (thread time)", scales.percall, [(percall(p), CALLS[p]) for p in keys(CALLS)]),
          (2, "Calls, mean per tree", "calls per tree", scales.calls_mean, [(mean(p), CALLS[p]) for p in keys(CALLS)]),
          (3, "Calls, total per class", "calls", scales.calls_total, [(sum_(p), CALLS[p]) for p in keys(CALLS)])])

    shapes = sort!(collect(markerclasses); by=first)
    kinds = [LineElement(color=MUTED, linestyle=:dash, linewidth=2); LineElement(color=MUTED, linewidth=2);
             [MarkerElement(marker=m, color=MUTED, markersize=11) for (_, m) in shapes]]
    kindnames = ["singles"; "pairs sharing a size"; [classlabel(c) for (c, _) in shapes]]
    for (row, colors, names, title) in ((1, PKR, PKR_NAMES, "Merges"), (2, UUNK, UUNK_NAMES, "Records"),
                                        (3, CALLS, CALL_NAMES, "Calls"))
        ps = collect(keys(colors))
        Legend(fig[row, 4], [[PolyElement(color=colors[p]) for p in ps], kinds],
               [[names[p] for p in ps], kindnames], [title, "Class"];
               framevisible=false, valign=:center, halign=:left, titlehalign=:left, titlefont=:bold,
               labelsize=12, titlesize=13, gridshalign=:left)
    end
    colgap!(fig.layout, 30)
    rowgap!(fig.layout, 1, 4)
    isnothing(filename) || _savefig(filename, fig)
    return fig
end

### Shared by figures 2 and 3

# Offsets that spread points sharing an integer `(x, y)` so that each shows: `:jitter`, uniform within
# `±width/2`, the same each time; `:grid`, a square lattice filling a `width` square, the points in order
# of `by` row by row from the bottom, so that each cell reads as a small histogram of `by`; `:none`.
function _spread(xs, ys, by; mode=:grid, width=0.8, seed=1)
    n = length(xs)
    mode == :none && return zeros(n), zeros(n)
    if mode == :jitter
        rng = MersenneTwister(seed)
        return width .* (rand(rng, n) .- 0.5), width .* (rand(rng, n) .- 0.5)
    end
    mode == :grid || throw(ArgumentError("spread is :grid, :jitter or :none"))
    dx, dy = zeros(n), zeros(n)
    cells = Dict{Tuple{Int,Int},Vector{Int}}()
    foreach(i -> push!(get!(cells, (xs[i], ys[i]), Int[]), i), 1:n)
    for idx in values(cells)
        sort!(idx; by=i -> (by[i], i))
        k = ceil(Int, sqrt(length(idx)))
        step = k == 1 ? 0.0 : width / (k - 1)
        for (m, i) in enumerate(idx)
            r, c = divrem(m - 1, k)
            dx[i] = k == 1 ? 0.0 : -width / 2 + c * step
            dy[i] = k == 1 ? 0.0 : -width / 2 + r * step
        end
    end
    return dx, dy
end

# Each counted pair of a pair class with the final species counts of its two targets alone and its own:
# `(; key, a, b, pair)`, `a` that of the target of the first size.
function pairpoints(data, class; double=false)
    d = data[class]
    sa, sb = data[(class[1],)].final, data[(class[2],)].final
    return [(; key=k, a=sa[k[1]], b=sb[k[2]], pair=d.final[k]) for k in countedkeys(d, double)]
end

### Figure 2: pair grid

# The number of points at the most crowded integer position.
_largestcell(xs, ys) = maximum(values(_countmap(zip(xs, ys))))
function _countmap(itr)
    counts = Dict{eltype(itr),Int}()
    foreach(k -> counts[k] = get(counts, k, 0) + 1, itr)
    return counts
end

"""
    _pies!(ax, xs, ys, cs, colorof; weights=ones(length(xs)), rmax=0.4, rmin=0.06, nseg=64)

Draw a pie chart at each integer position `(x, y)` of the points `xs`, `ys`, its wedges the shares of the
values `cs` there, each point counting its `weights`, smallest value first, clockwise from the top,
colored by `colorof`. Its area is in proportion to its points' summed weight, the largest pie in the plot
of radius `rmax`, every pie at least `rmin`, so that a single point still shows. The axis needs equal
scales on x and y for round pies.
"""
function _pies!(ax, xs, ys, cs, colorof; weights=ones(length(xs)), rmax=0.4, rmin=0.06, nseg=64)
    cells = Dict{Tuple{Int,Int},Dict{eltype(cs),Float64}}()
    for i in eachindex(xs)
        cell = get!(cells, (xs[i], ys[i]), Dict{eltype(cs),Float64}())
        cell[cs[i]] = get(cell, cs[i], 0.0) + weights[i]
    end
    wmax = maximum(sum ∘ values, values(cells))
    for ((x, y), counts) in cells
        total = sum(values(counts))
        r = max(rmin, rmax * sqrt(total / wmax))
        start = 0.0
        for v in sort!(collect(keys(counts)))
            sweep = 2π * counts[v] / total
            k = max(2, ceil(Int, nseg * sweep / 2π))
            arc = [Point2f(x + r * sin(start + t), y + r * cos(start + t)) for t in range(0, sweep; length=k + 1)]
            poly!(ax, length(counts) == 1 ? arc : [[Point2f(x, y)]; arc]; color=colorof(v), strokecolor=:white,
                  strokewidth=length(counts) == 1 ? 0 : 0.6)
            start += sweep
        end
        # A thin outline, so that the pies of light colors keep their edge.
        lines!(ax, [Point2f(x + r * sin(t), y + r * cos(t)) for t in range(0, 2π; length=nseg + 1)];
               color=(MUTED, 0.5), linewidth=0.6)
    end
end

"""
    figure_pair_grid(data=load_searches(); double=false, width=0.8, rmin=0.06, colormap=:batlow, tag="",
                     filename=…)

For each pair of sizes `a` and `b` of 4 to 6 cells, a square plot in a 3x3 grid, its column `a`, left to
right, and its row `b`, bottom to top, of the pairs of its class, at x the final species count of
its size-`a` target alone, y that of its size-`b` target, as one pie chart per position, split by the pair's own count. So each pair class of
unequal sizes appears twice, mirrored across x = y, and in those of equal sizes, on the diagonal, x is the
larger of the two, all points on or below x = y. All plots share their axes and the discrete colormap.
The pies are as `_pies!` draws them: each one's area in proportion to its number of pairs, scaled per plot
so that its largest pie has radius `width / 2`, each at least `rmin` in radius. Returns the figure.
"""
function figure_pair_grid(data=load_searches(); double=false, width=0.8, rmin=0.06, colormap=:batlow, tag="",
                          filename=figspath(OUTDIR..., "pair-grid$(doubletag(double))$tag.png"))
    _theme!()
    sizes = 4:6
    pts = Dict(c => pairpoints(data, c; double) for c in PAIR_CLASSES)
    allpts = reduce(vcat, values(pts))
    lo, hi = extrema(p -> min(p.a, p.b), allpts)[1], extrema(p -> max(p.a, p.b), allpts)[2]
    clo, chi = extrema(p -> p.pair, allpts)
    lims = (lo - 0.6, hi + 0.6)
    cmap = cgrad(colormap, chi - clo + 1; categorical=true)

    fig = Figure(size=(1150, 1080), backgroundcolor=:white)
    _heading!(fig, "Final species of each pair against its targets' alone",
              "Column: x-target size, row: y-target size. On the diagonal x ≥ y. Color: the pair's final species. $(uppercasefirst(counttext(double))).";
              span=1:4)
    axes = Matrix{Axis}(undef, 3, 3)
    for (ci, nx) in enumerate(sizes), (ri, ny) in enumerate(reverse(sizes))
        c = (min(nx, ny), max(nx, ny))
        ps = pts[c]
        xs, ys = if nx == ny
            [max(p.a, p.b) for p in ps], [min(p.a, p.b) for p in ps]
        elseif nx == c[1]
            [p.a for p in ps], [p.b for p in ps]
        else
            [p.b for p in ps], [p.a for p in ps]
        end
        cs = [p.pair for p in ps]
        a = Axis(fig[ri, ci]; SQUARESTYLE..., aspect=1, limits=(lims, lims),
                 title="$(classlabel(c))$(nx == ny ? ", x ≥ y" : "")   ($(length(ps)) pairs, largest pie $(_largestcell(xs, ys)))",
                 xlabel=ri == 3 ? "final species, $nx-cell target alone" : "",
                 ylabel=ci == 1 ? "final species, $ny-cell target alone" : "",
                 xticks=lo:hi, yticks=lo:hi)
        ablines!(a, 0, 1; color=MUTED, linestyle=:dash, linewidth=1)
        _pies!(a, xs, ys, cs, v -> cmap[v - clo + 1]; rmax=width / 2, rmin)
        ri == 3 || hidexdecorations!(a; grid=false, ticks=false)
        ci == 1 || hideydecorations!(a; grid=false, ticks=false)
        axes[ri, ci] = a
    end
    linkaxes!(axes...)
    Colorbar(fig[1:3, 4]; colormap=cmap, limits=(clo - 0.5, chi + 0.5), ticks=clo:chi,
             label="final species of the pair", labelcolor=MUTED, ticklabelcolor=MUTED)
    rowgap!(fig.layout, 1, 4)
    resize_to_layout!(fig)
    isnothing(filename) || _savefig(filename, fig)
    return fig
end

### Figure 3: pair against singles

# A smooth-ish line through `(xs, ys)`: a Catmull-Rom spline, `k` points per segment, clamped at 0.
function _smoothline(xs, ys; k=12)
    n = length(xs)
    n < 3 && return float.(xs), float.(ys)
    px, py = Float64[], Float64[]
    P(i) = (xs[clamp(i, 1, n)], ys[clamp(i, 1, n)])
    for i in 1:n-1
        (x0, y0), (x1, y1), (x2, y2), (x3, y3) = P(i - 1), P(i), P(i + 1), P(i + 2)
        for t in range(0, 1; length=k + 1)[1:end-(i < n - 1)]
            t2, t3 = t^2, t^3
            push!(px, 0.5 * (2x1 + (-x0 + x2)t + (2x0 - 5x1 + 4x2 - x3)t2 + (-x0 + 3x1 - 3x2 + x3)t3))
            push!(py, max(0.0, 0.5 * (2y1 + (-y0 + y2)t + (2y0 - 5y1 + 4y2 - y3)t2 + (-y0 + 3y1 - 3y2 + y3)t3)))
        end
    end
    return px, py
end

"""
    figure_pair_vs_singles(data=load_searches(); classes=WHEEL_ORDER, double=false, palette=:ryb, spread=:pie,
                           pieweights=:class, width=0.8, rmin=0.06, bottom=:wide, smooth=true, unit=34,
                           tag="", filename=…)

Every pair of every pair class of `classes`, in their order, colored by class, as `palette` in
`PAIR_PALETTES` colors them, or as `palette`, a `Dict` from class to color. Top row:
the pair's final species count, y, against the sum, the min and the max of its targets' alone, x; with
`spread = :pie`, one pie chart per position, split by class, as `_pies!` draws them, the largest in each
plot of radius `width / 2`: with `pieweights = :class`, each pair weighing one over its class's number of
pairs, so that the wedges are each class's share of its own pairs and the area their sum, every class
counting equally however many pairs it has; with `:count`, each pair weighing 1; otherwise the points spread as
`_spread` does with `spread` and `width`, a `:grid` in order of class. Bottom: for each class, the
fraction of its pairs ending at each final species count, joined by a Catmull-Rom curve with `smooth`,
straight lines otherwise, the legend beside it. Every plot has (0, 0) as its lower left corner; each top
plot's x axis ends just past its data. The species axes of the top row have `unit` pixels per species; `bottom = :wide` stretches
the bottom plot under the whole top row, less the legend, and `bottom = :equal` gives its x axis the top
row's scale. Returns the figure.
"""
function figure_pair_vs_singles(data=load_searches(); classes=WHEEL_ORDER, double=false, palette=:ryb, spread=:pie,
                                pieweights=:class, width=0.8, rmin=0.06, bottom=:wide, smooth=true, unit=34,
                                markersize=nothing, tag="",
                                filename=figspath(OUTDIR..., "pair-vs-singles" * (palette isa Symbol && palette != :ryb ? "_$palette" : "") *
                                                  (spread == :pie ? (pieweights == :class ? "" : "_pie-$pieweights") : "_$spread") *
                                                  "$(bottom == :wide ? "" : "_$bottom")$(doubletag(double))$tag.png"))
    _theme!()
    bottom in (:equal, :wide) || throw(ArgumentError("bottom is :equal or :wide"))
    colors = palette isa Symbol ? PAIR_PALETTES[palette] : palette
    pts = Dict(c => pairpoints(data, c; double) for c in classes)
    allpts = reduce(vcat, values(pts))
    hi = maximum(p -> p.pair, allpts)
    # The axes start at 0, (0, 0) the lower left corner, and end just past the data.
    lim(m) = (0, m + 0.6)
    ms = something(markersize, spread == :grid ? 4 : 5)
    h = unit * (hi + 1.2)

    fig = Figure(backgroundcolor=:white)
    pieweights in (:class, :count) || throw(ArgumentError("pieweights is :class or :count"))
    byclass = spread == :pie && pieweights == :class
    how = byclass ? "Each pie: every class's share of its own pairs, its area their sum, so each class counts equally." :
          spread == :pie ? "Each pie: the pairs there, split by class, its area in proportion to their number (at least a minimum size)." :
          "Every pair of every class, colored by class."
    _heading!(fig, "Final species of each pair against its targets' alone",
              "$how\nAxes in species share one scale; dashed: x = y. $(uppercasefirst(counttext(double))).";
              span=1)
    # One column, the rows nested layouts, since content spanning columns does not size them.
    top = fig[1, 1] = GridLayout()
    xfuns = ((p -> p.a + p.b, "sum"), (p -> min(p.a, p.b), "min"), (p -> max(p.a, p.b), "max"))
    classidx = Dict(c => i for (i, c) in enumerate(classes))
    cps = [(c, p) for c in classes for p in pts[c]]
    ys = [p.pair for (_, p) in cps]
    cs = [classidx[c] for (c, _) in cps]
    for (col, (f, name)) in enumerate(xfuns)
        xs = [f(p) for (_, p) in cps]
        xl = lim(maximum(xs))
        a = Axis(top[1, col]; SQUARESTYLE..., width=unit * (xl[2] - xl[1]), height=h, limits=(xl, lim(hi)),
                 title="against the $name", subtitlecolor=MUTED,
                 subtitle=spread == :pie && !byclass ? "largest pie: $(_largestcell(xs, ys)) pairs" : "",
                 xlabel="$name of the targets' final species", ylabel=col == 1 ? "final species of the pair" : "",
                 xticks=0:maximum(xs), yticks=0:hi)
        ablines!(a, 0, 1; color=MUTED, linestyle=:dash, linewidth=1)
        if spread == :pie
            weights = byclass ? [1 / length(pts[c]) for (c, _) in cps] : ones(length(cps))
            _pies!(a, xs, ys, cs, i -> colors[classes[i]]; weights, rmax=width / 2, rmin)
        else
            dx, dy = _spread(xs, ys, cs; mode=spread, width)
            scatter!(a, xs .+ dx, ys .+ dy; color=[colors[c] for (c, _) in cps], markersize=ms, strokewidth=0)
        end
    end
    colgap!(top, 24)

    # The distributions, the legend right of them.
    bl = fig[2, 1] = GridLayout()
    a = Axis(bl[1, 1]; AXSTYLE..., xgridvisible=true, xgridcolor=GRID, height=h,
             (bottom == :equal ? (; width=unit * (hi + 1.2)) : (;))..., limits=(lim(hi), (0, nothing)),
             title="Distribution of the pairs' final species, per class", xlabel="final species of the pair",
             ylabel="fraction of the class", xticks=0:hi)
    for c in classes
        counts = _countmap(p.pair for p in pts[c])
        xs = collect(minimum(keys(counts)):maximum(keys(counts)))
        fs = [get(counts, x, 0) / length(pts[c]) for x in xs]
        lx, ly = smooth ? _smoothline(xs, fs) : (xs, fs)
        lines!(a, lx, ly; color=colors[c], linewidth=2)
        scatter!(a, xs, fs; color=colors[c], markersize=8, strokecolor=:white, strokewidth=1.5)
    end
    elems = [[MarkerElement(marker=:circle, color=colors[c], markersize=10),
              LineElement(color=colors[c], linewidth=2)] for c in classes]
    labels = ["$(classlabel(c))  ($(length(pts[c])))" for c in classes]
    Legend(bl[1, 2], elems, labels, "Pair class (pairs)"; framevisible=false, titlefont=:bold, titlehalign=:left,
           halign=:left, valign=:center, nbanks=bottom == :equal ? 2 : 1, labelsize=13, tellwidth=true)
    colgap!(bl, 30)
    rowgap!(fig.layout, 1, 4)
    resize_to_layout!(fig)
    isnothing(filename) || _savefig(filename, fig)
    return fig
end

### Figure 3b: distributions of the pair's species given its targets'

# The caps of a class's searches, as "maxsize 50, maxpolys 8000, no greed", and ", warm-started" if they were.
function captext(params)
    greed = isnothing(params.greed) ? "no greed" : "greed $(params.greed) $(params.greedmode)"
    warm = hasproperty(params, :warmstart) ? ", warm-started" : ""
    return "maxsize $(params.maxsize), maxpolys $(params.maxpolys), $greed$warm"
end

# The classes of `classes` grouped by the caps of their searches, as "singles 4, 5; 4+4: maxpolys 8000, no greed",
# the groups joined by `sep`.
function sourcetext(data, classes; sep="; ")
    groups = Pair{String,Vector}[]
    for c in classes
        cap = captext(data[c].params)
        i = findfirst(g -> g.first == cap, groups)
        isnothing(i) ? push!(groups, cap => Any[c]) : push!(groups[i].second, c)
    end
    function labels(cs)
        singles = [c[1] for c in cs if length(c) == 1]
        pairs = [classlabel(c) for c in cs if length(c) == 2]
        return join([isempty(singles) ? String[] : ["singles $(join(singles, ", "))"]; pairs], ", ")
    end
    return join(("$(labels(cs)): $cap" for (cap, cs) in groups), sep)
end

"""
    figure_pair_densities(data=load_searches(); classes=WHEEL_ORDER, double=false, palette=:ryb,
                          mincolormap=:batlow, mincolorrange=(0.0, 0.84), smooth=true, panelwidth=240,
                          panelheight=100, tag="", filename=…)

The distribution of the final species count of the pairs, `n_spc`, given those of their targets alone,
`n¹` and `n²`, every pair class of `classes` at once, in their order, in four columns of plots: a plot per value of `n¹ + n²` in columns
1 and 3, and of `max(n¹, n²)` in columns 2 and 4. In columns 1 and 2, a curve per pair class, colored as
`palette` in `PAIR_PALETTES` colors them, or as `palette`, a `Dict` from class to color; in columns 3 and 4, a curve per `min(n¹, n²)`, colored on the
discrete `mincolormap` over its part `mincolorrange`. A curve gives the fraction of its pairs, those of its
plot and its class or min, ending at each `n_spc`, joined by a Catmull-Rom curve with `smooth`, straight
lines otherwise; the number of its pairs is in its color under the plot's title. All plots share their
axes, the dashed line at the plot's own value. The subtitle gives the parameters of the searches of each
class. Returns the figure.
"""
function figure_pair_densities(data=load_searches(); classes=WHEEL_ORDER, double=false, palette=:ryb,
                               mincolormap=:batlow, mincolorrange=(0.0, 0.84), smooth=true, panelwidth=240,
                               panelheight=100, tag="",
                               filename=figspath(OUTDIR..., "pair-densities" *
                                                 (palette isa Symbol && palette != :ryb ? "_$palette" : "") *
                                                 "$(doubletag(double))$tag.png"))
    _theme!()
    colors = palette isa Symbol ? PAIR_PALETTES[palette] : palette
    cps = [(c, p) for c in classes for p in pairpoints(data, c; double)]
    lo, hi = extrema(p.pair for (_, p) in cps)
    nmin(p) = min(p.a, p.b)
    mins = sort!(unique(nmin(p) for (_, p) in cps))
    grad = cgrad(mincolormap)
    at(m) = length(mins) == 1 ? sum(mincolorrange) / 2 :
            mincolorrange[1] + (m - mins[1]) / (mins[end] - mins[1]) * (mincolorrange[2] - mincolorrange[1])
    mincolors = Dict(m => grad[at(m)] for m in mins)

    # n_spc, and n^i_spc of target i, in rich text.
    nspc(i=nothing; kw...) = isnothing(i) ? rich("n", subscript("spc"); kw...) : rich("n", subsup("spc", "$i"); kw...)
    bysum = (f=p -> p.a + p.b, title=v -> rich(nspc(1), " + ", nspc(2), " = $v"), name="sum")
    bymax = (f=p -> max(p.a, p.b), title=v -> rich("max(", nspc(1), ", ", nspc(2), ") = $v"), name="max")
    byclass = (f=((c, p),) -> c, keys=classes, color=c -> colors[c], name="pair class")
    bymin = (f=((c, p),) -> nmin(p), keys=mins, color=m -> mincolors[m], name="min")
    columns = [(bysum, byclass), (bymax, byclass), (bysum, bymin), (bymax, bymin)]

    fig = Figure(backgroundcolor=:white)
    _heading!(fig, "Final species of each pair, given its targets' alone",
              rich("Each curve: the fraction of its pairs ending at each final species count of the pair, ", nspc(),
                   ", where ", nspc("i"), " is that of target i searched alone. Dashed: the plot's own value.\n",
                   "$(uppercasefirst(counttext(double))). Searches:\n",
                   sourcetext(data, [[(n,) for n in sort!(unique(n for c in classes for n in c))]; classes]; sep=";\n"), "."))
    legend(curve) = ([[MarkerElement(marker=:circle, color=curve.color(k), markersize=9),
                       LineElement(color=curve.color(k), linewidth=2)] for k in curve.keys],
                     ["$(curve === byclass ? classlabel(k) : k)  ($(count(cp -> curve.f(cp) == k, cps)))" for k in curve.keys])
    for (span, curve, title) in ((1:2, byclass, rich("Curves: pair class (pairs)")),
                                 (3:4, bymin, rich("Curves: min(", nspc(1), ", ", nspc(2), ") (pairs)")))
        Legend(fig[1, span], legend(curve)..., title; orientation=:horizontal, framevisible=false, titlefont=:bold,
               titleposition=:left, labelsize=13, nbanks=curve === byclass && length(classes) > 6 ? 4 : 2,
               tellwidth=false, halign=:left)
    end

    for (j, (row, curve)) in enumerate(columns)
        col = fig[2, j] = GridLayout(; valign=:top)
        Label(col[1, 1], "a plot per $(row.name), a curve per $(curve.name)"; font=:bold, fontsize=14,
              halign=:left, tellwidth=false)
        vals = sort!(unique(row.f(p) for (_, p) in cps))
        for (r, v) in enumerate(vals)
            sets = [(k, [p.pair for cp in cps if row.f(cp[2]) == v && curve.f(cp) == k for p in (cp[2],)])
                    for k in curve.keys]
            filter!(s -> !isempty(s[2]), sets)
            ns = Any["pairs "]
            for (i, (k, s)) in enumerate(sets)
                i > 1 && push!(ns, "  ")
                push!(ns, rich(string(length(s)); color=curve.color(k), font=:bold))
            end
            a = Axis(col[r + 1, 1]; AXSTYLE..., xgridvisible=true, xgridcolor=GRID, width=panelwidth,
                     height=panelheight, limits=((lo - 0.5, hi + 0.5), (0, 1.08)), xticks=lo:hi,
                     yticks=([0, 0.5, 1], ["0", "0.5", "1"]), title=row.title(v), titlesize=14,
                     subtitle=rich(ns...), subtitlesize=11, subtitlecolor=MUTED,
                     xlabel=r == length(vals) ? rich(nspc(), " of the pair") : "")
            lo - 0.5 <= v <= hi + 0.5 && vlines!(a, v; color=MUTED, linestyle=:dash, linewidth=1)
            for (k, s) in sets
                counts = _countmap(s)
                xs = collect(minimum(s):maximum(s))
                fs = [get(counts, x, 0) / length(s) for x in xs]
                lx, ly = smooth ? _smoothline(xs, fs) : (xs, fs)
                lines!(a, lx, ly; color=curve.color(k), linewidth=1.8)
                scatter!(a, xs, fs; color=curve.color(k), markersize=6, strokecolor=:white, strokewidth=1)
            end
        end
        rowgap!(col, 10)
    end
    colgap!(fig.layout, 28)
    rowgap!(fig.layout, 1, 4)
    resize_to_layout!(fig)
    isnothing(filename) || _savefig(filename, fig)
    return fig
end

### Figures 4: tables of the pairs by species count

# The matrices of the polyominoes, by size, numbered as the class files number them. The numbering is that
# of `one_sided_polyominoes`, the same in every run.
const POLY_MATRICES = load(datapath(SOURCE..., "polyominoes.jld2"), "matrices")

"""
    figure_species_tables(data=load_searches(); double=false, nogain=false, classes=PAIR_CLASSES, kwargs...)

For each pair class of `classes`, a figure of its pairs as `plot_species_table` draws them, in a band per
final species count of the pair, each polyomino colored by the final species count of its search alone,
saved as species-table_<a>-<b>[_double][_nogain].png. All share one colormap, over the counts of the
polyominoes of every class of `classes`, unless `colorlimits` is given. With `nogain`, the pairs that
gained nothing from being searched together, see `isnogain`, are tinted lavender. The other `kwargs` go
to `plot_species_table`. Returns the figures, by class.
"""
function figure_species_tables(data=load_searches(); double=false, nogain=false, classes=PAIR_CLASSES,
                               colorlimits=nothing, kwargs...)
    tables = map(classes) do c
        d = data[c]
        sets = Dict(((c[1], k[1]), (c[2], k[2])) => d.final[k] for k in countedkeys(d, double))
        singles = Dict((n, i) => f for n in unique(c) for (i, f) in data[(n,)].final)
        c, sets, singles
    end
    # The polyominoes drawn are those in the sets; a class's singles of no counted pair are left out.
    isnothing(colorlimits) &&
        (colorlimits = extrema(singles[s] for (_, sets, singles) in tables for k in keys(sets) for s in k))
    return Dict(map(tables) do (c, sets, singles)
        tint = nogain ? (; tinted=((s1, s2),) -> isnogain(data, c, (s1[2], s2[2])), tintlabel="gained nothing") : (;)
        nogaintext = nogain ? "\nLavender: the pairs that gained nothing, ending at the sum of their polyominoes' species alone, every rule set on their lowest level being one per polyomino side by side." : ""
        fig = plot_species_table(sets, singles; shape=s -> POLY_MATRICES[s[1]][s[2]], setname="pairs", colorlimits,
                                 title="$(classlabel(c)) pairs by their final species",
                                 subtitle="Each band: the pairs whose search ends at that many species, ordered by the final species of their polyominoes searched alone, largest first.\nEach polyomino colored by its own final species, as in the bar. $(uppercasefirst(counttext(double))).$nogaintext",
                                 filename=figspath(OUTDIR..., "species-table_$(c[1])-$(c[2])$(doubletag(double))$(nogain ? "_nogain" : "").png"),
                                 tint..., kwargs...)
        c => fig
    end)
end

"""
    isnogain(data, c, k)

Whether pair `k` of pair class `c` gained nothing from being searched together: its final species count
is the sum of its two polyominoes' searched alone, and every system on its lowest level keeps the two apart,
its rule set one per polyomino side by side, see `_lowest_separated`.
"""
isnogain(data, c, k) = data[c].separated[k] &&
                       data[c].final[k] == data[(c[1],)].final[k[1]] + data[(c[2],)].final[k[2]]

### Figure 5: the lowest level, species against structures

"""
    figure_min_nspc_nstruct(data=load_searches(); double=false, classes=[singles; pairs], tag="", filename=…,
                            kwargs...)

For each class of `classes`, a scatter plot of its trees, each at the species count of its lowest level
and the fewest structures any system there allows, colored by the number of trees at the point, as
`plot_multiplicity_grid` draws them, the singles first. The other `kwargs` go to `plot_multiplicity_grid`.
Returns the figure.
"""
function figure_min_nspc_nstruct(data=load_searches(); double=false,
                                 classes=[[(n,) for n in SINGLE_SIZES]; PAIR_CLASSES], tag="",
                                 filename=figspath(OUTDIR..., "min-nspc-nstruct$(doubletag(double))$tag.png"), kwargs...)
    panels = map(classes) do c
        d = data[c]
        classlabel(c) => [(d.final[k], d.minstructures[k]) for k in countedkeys(d, double)]
    end
    return plot_multiplicity_grid(panels; ncols=4, xlabel="species, lowest level",
                                  ylabel="fewest structures, lowest level", yscale=log10, xticks=1:10,
                                  yticks=[3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 4000],
                                  title="Fewest structures on the lowest level against its species count, per tree",
                                  subtitle="$(uppercasefirst(counttext(double))).", colorlabel="trees at the point",
                                  filename, kwargs...)
end

### All

"""
    plot_polyomino_searches(data=load_searches())

Make the figures, each with its default keywords: three of all the classes, and one per pair class.
"""
function plot_polyomino_searches(data=load_searches())
    figure_computation(data)
    figure_pair_grid(data)
    figure_pair_vs_singles(data)
    figure_species_tables(data)
    figure_min_nspc_nstruct(data)
    return nothing
end

(@isdefined(PLOT) && !PLOT) || plot_polyomino_searches()
