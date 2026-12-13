### Figures of the triples' searches of run/sets/triples-c1loops-le6.jl, into figs/polyomino-searches:
### - `figure_triple_species_table`: the triples drawn as a table by the triple's final species count, each
###   polyomino colored by its own, see `plot_species_table` of lib/plotting/plotspeciestable.jl, the triples
###   ending above every one of their pairs tinted.
### The "final" species count of a search is that of its lowest level, the fewest species of any valid rule
### set it found. Each triple and its mirror image are counted once, as the searches ran.
###
### Reads the class files with JLD2 alone, without the search, from results folders beside data/, as they
### were copied from the cluster; the keywords give others. Run from Crafts.jl, in the plotting environment:
###     julia --project=scripts/plotting scripts/plotting/polyomino_triple_figs.jl
### or, defining `PLOT = false` before including it, call the function with other keywords.

using JLD2, CairoMakie
include("../lib/paths.jl")
include("../lib/plotting/plotspeciestable.jl")

# The results folders beside data/, by default.
const RUNS_DIR = normpath(joinpath(DATA_DIR, ".."))
_polyfile(dir, name) = joinpath(dir, "search-trees", "polyominoes", "$name.jld2")

# The final species count of every key of a class file, the mirror-linked ones given their image's.
function _finals(path)
    saved = load(path)
    final = Dict{Any,Int}(k => lowest_species(r) for (k, r) in saved["results"])
    foreach(((k, src),) -> haskey(final, src) && (final[k] = final[src]), saved["mirrors"])
    return final
end

"""
    figure_triple_species_table(; label="c1loops-le6", triples=…, singles=…, pairs=…, filename=…, kwargs...)

A figure of the triples of the class file `triples-<label>.jld2` in the results folder `triples`, as
`plot_species_table` draws them, in a band per final species count of the triple, each polyomino colored by
the final species count of its search alone, from the singles' class files in `singles`. The triples whose
final count is above that of every pair of their polyominoes, from the first of the results folders
`pairs` with the pair, are tinted lavender. The other `kwargs` go to `plot_species_table`. Returns the
figure.
"""
function figure_triple_species_table(; label="c1loops-le6", triples=joinpath(RUNS_DIR, "data-triples-pilot"),
                                     singles=joinpath(RUNS_DIR, "data-singles-ext"),
                                     pairs=joinpath.(RUNS_DIR, ["data-pairs-greed5-keep-8k", "data-pairs-nogreed-8k", "data-pairs-ws-8k"]),
                                     filename=figspath("polyomino-searches", "species-table_triples-$label.png"), kwargs...)
    tfinal = _finals(_polyfile(triples, "triples-$label"))
    searched = keys(load(_polyfile(triples, "triples-$label"), "results"))
    matrices = load(_polyfile(triples, "polyominoes"), "matrices")
    sets = Dict(k => tfinal[k] for k in searched)
    sizes = unique(n for k in keys(sets) for (n, _) in k)
    single = Dict((n, i) => f for n in sizes for (i, f) in _finals(_polyfile(singles, "singles-$n")))
    # A pair's final count, from the first folder whose class file has it; pieces sorted, as class keys are.
    pairfiles = Dict{String,Any}()
    function pairfinal(p, q)
        (p, q) = minmax(p, q)
        for dir in pairs
            path = _polyfile(dir, "pairs-$(p[1])-$(q[1])")
            isfile(path) || continue
            f = get!(() -> _finals(path), pairfiles, path)
            haskey(f, (p[2], q[2])) && return f[(p[2], q[2])]
        end
        error("no search of the pair $p, $q in $pairs")
    end
    above(k) = tfinal[k] > maximum(pairfinal(k[x], k[y]) for (x, y) in ((1, 2), (1, 3), (2, 3)))
    nabove = count(above, keys(sets))
    return plot_species_table(sets, single; shape=s -> matrices[s[1]][s[2]], setname="triples",
                              tinted=above, tintlabel="above all its pairs",
                              title="Triples of polyominoes with no symmetry and a loop, by their final species",
                              subtitle="Each band: the triples whose search ends at that many species, ordered by the final species of their polyominoes searched alone, largest first.\nEach polyomino colored by its own final species, as in the bar. Each triple and its mirror image counted once.\nLavender: the $nabove triples ending above the final species of every pair of their polyominoes.",
                              filename, kwargs...)
end

(@isdefined(PLOT) && !PLOT) || figure_triple_species_table()
