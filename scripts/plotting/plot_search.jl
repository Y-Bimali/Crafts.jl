### Plots of one saved polyomino search, into figs/search-trees: its tree, of every system or of those kept
### for expansion, colored as `plot_target_tree` colors it, and its targets.
###
### Run from Crafts.jl, in the plotting environment:
###     julia --project=scripts/plotting -t auto scripts/plotting/plot_search.jl 5-6 2,2 [bonds|maxsize|multiplicity]
### or include it with `PLOT = false` for `plot_search` and `plot_targets`.

include("../lib/classes/polyominoes.jl")
include("../lib/plotting/plottargettree.jl")

_stem(class, key) = join(class, "-") * "_" * join(key, "-")

"""
    plot_search(class, key; colorby=:bonds, kept=false, filename)

Plot the tree of the search for `key` of `class`, as `plot_target_tree` does, each system joined to its
first parent: every system, or with `kept` only those greed kept for expansion. Returns the figure, after
saving it to `filename`, by default in figs/search-trees.
"""
function plot_search(class, key; colorby=:bonds, kept=false,
                     filename=figspath("search-trees", _stem(class, key) * (kept ? "_kept" : "") * "_$colorby.png"))
    out = result(load_class(class...), class, key)
    keep = kept ? findall(out.expanded) : collect(eachindex(out.systems))
    network = kept ? first(induced_subgraph(out.network, keep)) : out.network
    systems = out.systems[keep]
    nlevels = maximum(nspecies, systems) - minimum(nspecies, systems) + 1
    title = "$(classlabel(class)) $key: $(kept ? "the $(length(keep)) rule sets kept" : "all $(length(keep)) rule sets")"
    return plot_target_tree(systems, network_to_tree(network); colorby, counts=out.nstructures[keep],
                            maxsizes=any(>(0), out.maxsizes) ? out.maxsizes[keep] : nothing,
                            figsize=(1400, 160 + 50nlevels), title, filename)
end

"""
    plot_targets(class, key; filename)

Draw the targets of `key` of `class` side by side, each as its cells. Returns the figure, after saving it
to `filename`, by default in figs/search-trees.
"""
function plot_targets(class, key; filename=figspath("search-trees", _stem(class, key) * "_targets.png"))
    sizes = length(class) == 1 ? [class[1]] : collect(class)
    fig = Figure(size=(300 * length(sizes), 300))
    for (col, (n, i)) in enumerate(zip(sizes, key))
        m = POLYS[n][i]
        ax = Axis(fig[1, col]; title="$n-omino $i", aspect=DataAspect())
        hidedecorations!(ax)
        hidespines!(ax)
        for r in axes(m, 1), q in axes(m, 2)
            m[r, q] == 1 && poly!(ax, Rect2f(q - 1, size(m, 1) - r, 1, 1); color=(:steelblue, 0.85),
                                  strokecolor=:black, strokewidth=1.5)
        end
        limits!(ax, -0.5, max(5.5, size(m, 2) + 0.5), -0.5, max(4.5, size(m, 1) + 0.5))
    end
    save(filename, fig)
    return fig
end

if !(@isdefined(PLOT) && !PLOT) && length(ARGS) >= 2
    class = parseclass(ARGS[1])
    v = parse.(Int, split(ARGS[2], ","))
    key = length(v) == 1 ? only(v) : Tuple(v)
    colorby = length(ARGS) >= 3 ? Symbol(ARGS[3]) : :bonds
    plot_search(class, key; colorby)
    all(result(load_class(class...), class, key).expanded) || plot_search(class, key; colorby, kept=true)
    plot_targets(class, key)
end
