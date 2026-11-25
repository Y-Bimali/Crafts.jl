### The plots of figs/legacy, the trees of the legacy search, remade from the searches of
### regenerate_vmf_searches.jl in data/search-trees, into figs/search-trees under the same names:
### - all-tetros-by-<color>.png: the seven single tetrominoes, side by side, each with its target,
### - OS-by-<color>.png: the pair of the O and S tetrominoes, its axis cut at 100 structures,
### - eightshape-by-<color>.png: the eight shape, under maxpolys 3000,
### each colored by the number of bonds, the size of the largest structure, and the multiplicity, the
### number of rule sets at the same point, as `plot_target_tree` colors them.
###
### The new searches keep every designable rule set they find, also those greed did not expand, and
### link each to every parent that generated it. Each network is made a tree by `network_to_tree`,
### which keeps a rule set's first parent only, so every rule set found is a point with one line up.
###
### Run from Crafts.jl, in the REPL:
###     julia --project=scripts -t auto
###     julia> include("scripts/plotting/plot_search_trees.jl")
### Defining `PLOT = false` before the include only defines everything, without plotting.

using Roly, Crafts, Graphs
import JLD2
include("../lib/paths.jl")
include("../lib/targetmatrices.jl")
include("../lib/polyformfrommatrix.jl")
include("../explore/designabletargettree_vmf.jl")
include("../lib/plotting/plottargettree.jl")

const COLORINGS = (:bonds => "bond", :maxsize => "maxsize", :multiplicity => "multiplicity")

# Qualified, as Makie, which plottargettree.jl loads, exports names of its own.
_results(file) = JLD2.load(datapath("search-trees", file), "results")

# The search's output as the `(rules, tree)` pair the plotting functions take.
_ruletree(out) = (out.systems, network_to_tree(out.network))

function plot_search_trees()
    tetrominoes = sort!(collect(keys(TargetInstantiators.SQMATS["tetrominoes"])))
    singles = _results("tetrominoes.jld2")
    pair = _results("tetro-pairs.jld2")[("O", "S")]
    eightshape = _results("eightshape.jld2")["ms100mp3k"]
    targets = [polyform_from_matrix(TargetInstantiators.SQMATS["tetrominoes"][name], UnitSquare) for name in tetrominoes]

    for (colorby, word) in COLORINGS
        title = "Designable Search Tree, $word colored"
        file = figspath("search-trees", "all-tetros-by-$colorby.png")
        plot_target_trees([_ruletree(singles[name]) for name in tetrominoes], 2; sharex=false, colorby, title,
                          targets, filename=file)
        println("saved ", file)
        file = figspath("search-trees", "OS-by-$colorby.png")
        plot_target_tree(_ruletree(pair); colorby, maxpolys=100, title, filename=file)
        println("saved ", file)
        file = figspath("search-trees", "eightshape-by-$colorby.png")
        plot_target_tree(_ruletree(eightshape); colorby, title, filename=file)
        println("saved ", file)
    end
end

(@isdefined(PLOT) && !PLOT) || plot_search_trees()
