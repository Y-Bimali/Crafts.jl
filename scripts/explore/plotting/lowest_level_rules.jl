# Plots, for each pair of distinct tetrominoes the search of explore/designabletargettree_vmf.jl ran in
# run/regenerate_vmf_searches.jl, the binding rules on the lowest level of its tree, the level of the rule
# sets with the fewest species, in a grid, into figs/lowest-level-rules/<pair>.png. The pairs derived as
# mirror images of others are left out.
#
# The rule sets go in order of the number of structures they allow, fewest first, ties in the search's
# order, which under the `:legacy` greed of the pairs is not that order. Each is titled by the first of its
# vertex merged forms, numbered in its lower right corner, and labeled in its upper left with its numbers
# of structures and bonds, the bonds in bold for the rule sets with the fewest on the level. Boxes, red
# outside green outside blue, mark:
# - red: some other rule set of the level is isomorphic to a subgraph of this one, its species relabeled
#   and turned but not mirrored, the others listed in red in the lower left, in bold those isomorphic to
#   the whole of it;
# - green: some other rule set of the level is isomorphic to this one's mirror image, listed in green in
#   the lower left after the red ones;
# - blue: the designable hull of the exact targets this rule set's form implies is not just those, so its
#   verdict is `WithVariants`.
# A legend for the boxes takes the grid's last cell, which the grid's shape leaves empty.
#
# `plot_summary` then sums up the lowest levels of all the tetromino pairs and single tetrominoes in one
# grid, into figs/lowest-level-rules/summary.png, see its docstring.
#
# Run from Crafts.jl, in the REPL:
#     julia --project=scripts
#     julia> include("scripts/explore/plotting/lowest_level_rules.jl")

using Roly, Crafts
using Crafts: texstring
import JLD2
include("../../lib/paths.jl")
include("../../lib/targetmatrices.jl")
include("../../lib/polyformfrommatrix.jl")
include("../designabletargettree_vmf.jl")
include("../../lib/plotting/plotbindingrules.jl")

const BOX_COLORS = (red=:red, green=RGBf(0.0, 0.6, 0.0), blue=:blue)
# The insets of the boxes, as fractions of a plot's width and height, red outermost.
const BOX_INSETS = (red=0.006, green=0.022, blue=0.038)
const BOX_WIDTH = 2.5
const NOTE_SIZE = 11
# The scale, in pixels to a unit of length, and the room, in units of length, added above and below each
# drawing for the notes, so that they keep clear of it. The notes sit `NOTE_INSET` of a plot's width and
# height in from its edges, inside the innermost box.
const UNITSIZE = 60
const NOTE_ROOM = 0.4
const NOTE_INSET = 0.06

# The bonds of `rules` as pairs of (species, site), each pair in order.
_bondpairs(rules::BindingRules) =
    unique([minmax((Int(a), Int(k)), (Int(b), Int(l))) for (a, k, b, l) in Roly.todict(rules)["bonds"]])

"""
    embeds(small, big)

Return whether `small` is isomorphic to a subgraph of `big`: whether its species can be sent to distinct
species of `big`, each turned, so that every bond of `small` lands on a bond of `big`. No mirroring, as
compare_vmf_searches.jl allows.
"""
function embeds(small::BindingRules, big::BindingRules)
    m, M = nspecies(small), nspecies(big)
    m <= M || return false
    n = nsites(species(small, 1))
    bonds, targetbonds = _bondpairs(small), Set(_bondpairs(big))
    length(bonds) <= length(targetbonds) || return false
    bylast = [Tuple{NTuple{2,Int},NTuple{2,Int}}[] for _ in 1:m]
    foreach(((p, q),) -> push!(bylast[max(p[1], q[1])], (p, q)), bonds)
    return _extend!(1, zeros(Int, m), zeros(Int, m), falses(M), bylast, targetbonds, n)
end

function _extend!(a, image, turn, used, bylast, targetbonds, n)
    a > length(image) && return true
    place((b, k)) = (image[b], mod1(k + turn[b], n))
    for t in eachindex(used), r in 0:(n - 1)
        used[t] && continue
        image[a], turn[a] = t, r
        all(((p, q),) -> minmax(place(p), place(q)) in targetbonds, bylast[a]) || continue
        used[t] = true
        _extend!(a + 1, image, turn, used, bylast, targetbonds, n) && return true
        used[t] = false
    end
    return false
end

# The outline of the rectangle inset by `d` in the relative space of an axis.
_frame(d) = Point2f[(d, d), (1 - d, d), (1 - d, 1 - d), (d, 1 - d), (d, d)]

# The grid for `m` plots and the legend: as square as can be, with the legend's cell, the last, empty.
function _arrangement(m)
    ncols = ceil(Int, sqrt(m + 1))
    nrows = cld(m + 1, ncols)
    return reshape([k <= m for k in 1:(nrows * ncols)], ncols, nrows) |> permutedims
end

"""
    lowest_level(out)

Return the lowest level of `out`, a search's output, as a named tuple:
- `lowest`: its number of species,
- `level`: the positions in `out` of its rule sets, ordered by number of structures, ties in the search's,
- `rules`: those rule sets, and `forms`, their `Crafts._canonicalforms`, the graph and its mirror's,
- `contained[i]`: the other rule sets isomorphic to a subgraph of rule set `i`, without mirroring,
- `exact[i]`: the other rule sets isomorphic to rule set `i`,
- `mirrored[i]`: the other rule sets isomorphic to the mirror image of rule set `i`,
- `variants[i]`: whether the designable hull of rule set `i`'s exact targets holds variants besides.
"""
function lowest_level(out)
    lowest = minimum(nspecies, out.systems)
    level = findall(r -> nspecies(r) == lowest, out.systems)
    level = level[sortperm(out.nstructures[level]; alg=MergeSort)]
    rules = out.systems[level]
    m = length(rules)
    forms = [Crafts._canonicalforms(r) for r in rules]
    contained = [[j for j in 1:m if j != i && embeds(rules[j], rules[i])] for i in 1:m]
    exact = [[j for j in 1:m if j != i && forms[j][1] == forms[i][1]] for i in 1:m]
    mirrored = [[j for j in 1:m if j != i && forms[j][2] == forms[i][1]] for i in 1:m]
    variants = [out.verdicts[k] == WithVariants for k in level]
    return (; lowest, level, rules, forms, contained, exact, mirrored, variants)
end

"""
    plot_lowest_level(pair, out; filename)

Plot the lowest level of `out`, the search's output for the tetromino pair `pair`, as this file's header
says, saving it to `filename`. Returns the figure.
"""
function plot_lowest_level(pair, out; filename)
    (; lowest, level, rules, contained, exact, mirrored, variants) = lowest_level(out)
    m = length(rules)
    fewest = minimum(nbonds, rules)

    arrangement = _arrangement(m)
    titles = [Makie.latexstring(texstring(first(out.vmfs[k]))) for k in level]
    fig = plot_polygonrules(rules; titles, titlesize=11, arrangement, unitsize=UNITSIZE)
    axes_ = filter(c -> c isa Axis, fig.content)

    # The room for the notes, every row grown by as much as its plots, so that the scale stays the same.
    for ax in axes_
        (x0, x1), (y0, y1) = ax.limits[]
        limits!(ax, x0, x1, y0 - NOTE_ROOM, y1 + NOTE_ROOM)
    end
    for i in 1:size(arrangement, 1)
        rowsize!(fig.layout, i, Fixed(fig.layout.rowsizes[i].x + round(Int, 2NOTE_ROOM * UNITSIZE)))
    end

    for (i, ax) in enumerate(axes_)
        k = level[i]
        bonds = rich("bonds = $(nbonds(rules[i]))"; font=nbonds(rules[i]) == fewest ? :bold : :regular)
        text!(ax, Point2f(NOTE_INSET, 1 - NOTE_INSET); text=rich("structures = $(out.nstructures[k]), ", bonds), space=:relative,
              align=(:left, :top), fontsize=NOTE_SIZE)
        text!(ax, Point2f(1 - NOTE_INSET, NOTE_INSET); text=string(i), space=:relative, align=(:right, :bottom), fontsize=NOTE_SIZE + 2,
              color=:black)

        notes = Any[]
        for j in contained[i]
            push!(notes, rich(string(j); color=BOX_COLORS.red, font=j in exact[i] ? :bold : :regular))
        end
        for j in mirrored[i]
            push!(notes, rich(string(j); color=BOX_COLORS.green))
        end
        isempty(notes) || text!(ax, Point2f(NOTE_INSET, NOTE_INSET); text=rich(reduce(vcat, [[x, ", "] for x in notes])[1:end-1]...),
                                space=:relative, align=(:left, :bottom), fontsize=NOTE_SIZE + 1)

        isempty(contained[i]) || lines!(ax, _frame(BOX_INSETS.red); space=:relative, color=BOX_COLORS.red, linewidth=BOX_WIDTH)
        isempty(mirrored[i]) || lines!(ax, _frame(BOX_INSETS.green); space=:relative, color=BOX_COLORS.green, linewidth=BOX_WIDTH)
        variants[i] && lines!(ax, _frame(BOX_INSETS.blue); space=:relative, color=BOX_COLORS.blue, linewidth=BOX_WIDTH)
    end

    box(color) = PolyElement(color=:transparent, strokecolor=color, strokewidth=BOX_WIDTH)
    Legend(fig[size(arrangement)...],
           [box(BOX_COLORS.red), box(BOX_COLORS.green), box(BOX_COLORS.blue)],
           ["contains another rule set\nof the level as a subgraph,\nlisted in red, bold if the\nwhole rule set",
            "isomorphic to the mirror\nimage of another, listed\nin green",
            "designable hull of the\nexact targets holds\nvariants besides"];
           tellwidth=false, tellheight=false, labelsize=10, framevisible=false, patchsize=(18, 18), rowgap=6)

    # On two lines when the grid is too narrow for one.
    title = "Lowest species count (n=$lowest) Binding Rules" * (size(arrangement, 2) <= 2 ? "\n" : " ") *
            "to design $(pair[1])+$(pair[2]) tetrominoes"
    Label(fig[0, :], title; fontsize=18, font=:bold, padding=(0, 0, 10, 0))
    resize_to_layout!(fig)
    save(filename, fig; backend=CairoMakie)
    return fig
end

function plot_all_lowest_levels()
    saved = JLD2.load(datapath("search-trees", "tetro-pairs.jld2"))
    results, params = saved["results"], saved["params"]
    for pair in sort!([key for key in keys(results) if !haskey(params[key], :mirrored_from)])
        filename = figspath("lowest-level-rules", join(pair) * ".png")
        plot_lowest_level(pair, results[pair]; filename)
        println("saved ", filename)
    end
end

# ------ Summary of all pairs and singles

const TETROMINO_NAMES = ["I", "J", "L", "O", "S", "T", "Z"]
# Each tetromino's mirror image, and the singles that are the second of a mirror pair, as the derived
# pairs are, see run/regenerate_vmf_searches.jl.
const TETROMINO_MIRROR = Dict("I" => "I", "J" => "L", "L" => "J", "O" => "O", "S" => "Z", "T" => "T", "Z" => "S")
const SECOND_MIRROR_SINGLES = ("L", "Z")

# Backgrounds: the lower triangle, which repeats the upper, a little grayer than white yet paler than an
# inert site, and the second of a mirror pair in the upper triangle, a pale cream.
const SUMMARY_LOWER_BG = RGBf(0.92, 0.92, 0.92)
const SUMMARY_MIRROR_BG = RGBf(0.98, 0.95, 0.86)

# The two versions of the summary: with the minimal rule set of each cell drawn, or without, its text large
# enough for the whole grid to read at once. Sizes in pixels: the side of a cell, the height of the headers
# along the top, and the text of the cells, the headers' letters, the title and the key below.
const SUMMARY_STYLES = Dict(
    :rules => (; rules=true, cell=250, header=150, textsize=12, lettersize=48, titlesize=30, keysize=15,
               file="summary.png"),
    :text => (; rules=false, cell=250, header=130, textsize=24, lettersize=48, titlesize=34, keysize=19,
              file="summary-text.png"))

"""
    summarize(out)

Return the summary of `out`'s lowest level that a cell of `plot_summary` shows, as a named tuple:
- `nspecies`: the number of species of the level, the fewest of the tree,
- `nbonds`: the fewest bonds of a rule set there,
- `rules`, `vmf`, `nstructures`: of those with that many bonds, the one allowing the fewest structures,
  ties to the first in `lowest_level`'s order, its first form, and that number of structures,
- `strict`: the rule sets of the level with a strict subgraph, fewer bonds, isomorphic to another of it,
- `multi`, `classes`: the classes of isomorphic rule sets of the level with more than one rule set, and
  all of them,
- `mirrorpairs`: the pairs of those classes that are each other's mirror images,
- `variants`: the rule sets whose exact targets' designable hull holds variants besides,
- `size`: the number of rule sets of the level.
"""
function summarize(out)
    L = lowest_level(out)
    m = length(L.rules)
    fewest = minimum(nbonds, L.rules)
    best = first(i for i in 1:m if nbonds(L.rules[i]) == fewest)   # the first is the one with fewest structures
    strict = count(i -> any(j -> nbonds(L.rules[j]) < nbonds(L.rules[i]), L.contained[i]), 1:m)
    graphs = [first(f) for f in L.forms]
    classes = unique(graphs)
    multi = count(g -> count(==(g), graphs) > 1, classes)
    mirrorof = Dict(first(f) => last(f) for f in L.forms)
    mirrorpairs = count(g -> mirrorof[g] != g && mirrorof[g] in keys(mirrorof), classes) ÷ 2
    return (; nspecies=L.lowest, nbonds=fewest, rules=L.rules[best], vmf=first(out.vmfs[L.level[best]]),
            nstructures=out.nstructures[L.level[best]], strict, multi, classes=length(classes), mirrorpairs,
            variants=count(L.variants), size=m)
end

_tetrokey(a, b) = a == b ? a : Tuple(sort([a, b]))
_tetrolabel(k) = k isa String ? k : join(k, "+")
_tetromirror(k) = k isa String ? TETROMINO_MIRROR[k] : _tetrokey(TETROMINO_MIRROR[k[1]], TETROMINO_MIRROR[k[2]])

"""
    summary_data()

Return what both versions of `plot_summary` show: a named tuple of `summaries`, the `summarize` of every
single and pair, by its key, a tetromino's name or a sorted pair of names, `second`, whether a key is the
second of a mirror pair, the pairs derived from their mirror images and the singles L and Z, and
`structures`, each tetromino as the exact target of its single's minimal rule set.

Warns of any single or pair whose summary differs from its mirror image's, which would be a mistake, since
mirroring changes none of what is summed up.
"""
function summary_data()
    singles = JLD2.load(datapath("search-trees", "tetrominoes.jld2"), "results")
    saved = JLD2.load(datapath("search-trees", "tetro-pairs.jld2"))
    pairs, params = saved["results"], saved["params"]
    output(k) = k isa String ? singles[k] : pairs[k]
    summaries = Dict(_tetrokey(a, b) => summarize(output(_tetrokey(a, b))) for a in TETROMINO_NAMES for b in TETROMINO_NAMES)

    numbers(s) = (s.nspecies, s.nbonds, s.nstructures, s.strict, s.multi, s.classes, s.mirrorpairs, s.variants, s.size)
    for k in keys(summaries)
        mk = _tetromirror(k)
        numbers(summaries[k]) == numbers(summaries[mk]) ||
            @warn "$(_tetrolabel(k)) and its mirror image $(_tetrolabel(mk)) differ: $(summaries[k]), $(summaries[mk])"
    end

    second = Dict(k => (k isa String ? k in SECOND_MIRROR_SINGLES : haskey(params[k], :mirrored_from)) for k in keys(summaries))
    structures = Dict(map(TETROMINO_NAMES) do name
        target = polyform_from_matrix(TargetInstantiators.SQMATS["tetrominoes"][name], UnitSquare)
        s = summaries[name]
        name => implied_structure(s.rules, s.vmf, only(fully_addressable_layouts([target])))
    end)
    return (; summaries, second, structures)
end

# The lines of text of a cell: the summary `s`, with `mirror`, the label of the pair or single that is its
# mirror image, or `nothing`. With `rules`, the minimal rule set is drawn after the first line, the lines
# are few and long; without, they are short, for large text.
function _summary_lines(s, mirror; rules)
    num(x) = rich(string(x); font=:bold)
    speciesbonds = rich("species ", num(s.nspecies), "   bonds ", num(s.nbonds))
    structures = rich("structures ", num(s.nstructures))
    subgraphs = rich("subgraphs $(s.strict)"; color=BOX_COLORS.red)
    isomorphs = rich(rich("isomorphs $(s.multi)/$(s.classes)"; color=BOX_COLORS.red), "  of $(s.size)")
    mirrors = rich("mirror isomorphs $(s.mirrorpairs)"; color=BOX_COLORS.green)
    variants = rich("variants $(s.variants)"; color=BOX_COLORS.blue)
    shared = isnothing(mirror) ? " " : "mirror image of $mirror"
    rules && return [rich(speciesbonds, "   ", structures)], [rich(subgraphs, "   ", isomorphs), rich(mirrors, "   ", variants), shared]
    return [speciesbonds, structures, subgraphs, isomorphs, mirrors, variants, shared], []
end

# A header: the tetromino's letter, large, beside the tetromino as the exact target of the single's
# minimal rule set, its particles colored by species.
function _summary_header!(pos, name, structure, style)
    gl = GridLayout(pos)
    Label(gl[1, 1], name; fontsize=style.lettersize, font=:bold, tellheight=false)
    ax = Axis(gl[1, 2]; aspect=DataAspect(), backgroundcolor=:transparent)
    hidedecorations!(ax)
    hidespines!(ax)
    _ROLY_MAKIE.plot_polyform!(ax, structure; strokewidth=1)
    colsize!(gl, 1, Fixed(round(Int, 1.1style.lettersize)))
    return gl
end

# A cell: the summary `s` of a pair or single on the background `bg`, with the mirror pair or single it
# shares its results with, `mirror`, or `nothing`, in `style`.
function _summary_cell!(pos, s, bg, mirror, style)
    Box(pos; color=bg, strokecolor=:gray60, strokewidth=1)
    gl = GridLayout(pos; alignmode=Outside(8))
    above, below = _summary_lines(s, mirror; rules=style.rules)
    row = 0
    line(text) = Label(gl[row += 1, 1], text; fontsize=style.textsize, halign=:left, tellwidth=false)
    foreach(line, above)
    if style.rules
        ax = Axis(gl[row += 1, 1]; aspect=DataAspect(), backgroundcolor=:transparent)
        hidedecorations!(ax)
        hidespines!(ax)
        plot_polygonrules!(ax, s.rules; edgewidth=3, linewidth=2)
        rowsize!(gl, row, Auto(1))
    end
    foreach(line, below)
    rowgap!(gl, style.rules ? 2 : 4)
    return gl
end

"""
    plot_summary(style=:rules; data=summary_data(), filename=figspath("lowest-level-rules", …))

Plot one grid summing up the lowest levels of the trees of all the tetromino pairs and single tetrominoes
the search ran, in data/search-trees, saving it to `filename`, by default summary.png for the `:rules` style
and summary-text.png for the `:text` one, see `SUMMARY_STYLES`. Returns the figure. `data`, from
`summary_data`, can be passed to make both styles from one analysis.

The seven tetrominoes head the columns, across the top, and the rows, down the right, each its letter beside
the tetromino as the exact target of its single's minimal rule set: the fewest species, then the fewest
bonds, then the fewest structures. The cell of two tetrominoes sums up their pair, and that of one with
itself, on the diagonal, the single. Each holds, for the lowest level of the tree:
- the number of species, the fewest bonds of a rule set there, and the number of structures of the rule
  set with those that allows the fewest, which the `:rules` style draws, the `:text` style not, to make
  room for larger text,
- in red, the rule sets with a strict subgraph isomorphic to another of the level, and the classes of
  isomorphic rule sets with more than one, over all of them, with the size of the level,
- in green, the pairs of classes that are each other's mirror images,
- in blue, the rule sets whose exact targets' designable hull holds variants besides,
- the pair or single that is its mirror image, if another, with which it shares its results.
The lower triangle repeats the upper, on a grayer background, and in the upper, the second of each mirror
pair, the pairs derived from their mirror images and the singles L and Z, is on a cream one.
"""
function plot_summary(style::Symbol=:rules; data=summary_data(),
                      filename=figspath("lowest-level-rules", SUMMARY_STYLES[style].file))
    st = SUMMARY_STYLES[style]
    (; summaries, second, structures) = data
    n = length(TETROMINO_NAMES)

    fig = Figure()
    Label(fig[1, 1:(n + 1)], "Tetromino pair minimal rule sets"; fontsize=st.titlesize, font=:bold,
          padding=(0, 0, 10, 0))
    for (i, name) in enumerate(TETROMINO_NAMES)
        _summary_header!(fig[2, i], name, structures[name], st)
        _summary_header!(fig[2 + i, n + 1], name, structures[name], st)
    end
    for (r, a) in enumerate(TETROMINO_NAMES), (c, b) in enumerate(TETROMINO_NAMES)
        k = _tetrokey(a, b)
        bg = r > c ? SUMMARY_LOWER_BG : second[k] ? SUMMARY_MIRROR_BG : RGBf(1, 1, 1)
        mk = _tetromirror(k)
        _summary_cell!(fig[2 + r, c], summaries[k], bg, mk == k ? nothing : _tetrolabel(mk), st)
    end
    # Broken by hand, since Makie does not wrap text of several colors.
    drawn = st.rules ? "of the rule set drawn, " : "of the rule set "
    Label(fig[3 + n, 1:(n + 1)],
          rich("Each cell: the lowest level of the tree of the pair, or of the single on the diagonal.   ",
               "species, bonds: the fewest there.   structures: $(drawn)with those, the fewest.\n",
               rich("subgraphs"; color=BOX_COLORS.red), ": rule sets with a strict subgraph isomorphic to another.   ",
               rich("isomorphs X/Y"; color=BOX_COLORS.red), ": X of the Y classes of isomorphic rule sets have more than one.   ",
               "of: rule sets on the level.\n",
               rich("mirror isomorphs"; color=BOX_COLORS.green), ": pairs of classes, mirror images of each other.   ",
               rich("variants"; color=BOX_COLORS.blue), ": rule sets whose exact targets' designable hull holds variants.   ",
               "Gray: repeats the upper triangle.   Cream: the mirror image of another cell.");
          fontsize=st.keysize, justification=:left, halign=:left, tellwidth=false, padding=(20, 0, 0, 10))

    foreach(c -> colsize!(fig.layout, c, Fixed(st.cell)), 1:(n + 1))
    rowsize!(fig.layout, 2, Fixed(st.header))
    foreach(r -> rowsize!(fig.layout, 2 + r, Fixed(st.cell)), 1:n)
    colgap!(fig.layout, 6)
    rowgap!(fig.layout, 6)
    resize_to_layout!(fig)
    save(filename, fig; backend=CairoMakie)
    return fig
end

plot_all_lowest_levels()
let data = summary_data()
    for style in (:rules, :text)
        plot_summary(style; data)
        println("saved ", figspath("lowest-level-rules", SUMMARY_STYLES[style].file))
    end
end
