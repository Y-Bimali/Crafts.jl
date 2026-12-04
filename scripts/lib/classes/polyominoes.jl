### The polyomino searches: every one-sided polyomino of 4 to 8 cells as a single target, and every pair of
### two distinct ones, a class being the singles of one size, `(n,)`, or the pairs of two, `(n1, n2)`.
### Polyominoes of 9 cells are there too, for classes named on purpose, as the singles `(9,)`, but are left out
### of `CLASSES`, which a run goes through by default.
### The polyominoes of a size are numbered as `one_sided_polyominoes` gives them, a single keyed by its
### number and a pair by `(i, j)`, `i < j` for equal sizes. The files are in data/search-trees/polyominoes,
### see lib/store.jl for what they hold; a run with warm starts saves those of the pairs of `n1` and `n2` in
### pairs-n1-n2-warmstart.jld2 and its full searches, of the targets the warm start found no witness for, in
### pairs-n1-n2.jld2, see `run_warmstarted!`.
###
### Loads everything needed to read them, the search included:
###     include("scripts/lib/classes/polyominoes.jl")
###     saved = load_class(5, 6); out = result(saved, (5, 6), (2, 2))

include("../paths.jl")
include("../targets.jl")
include("../search.jl")
include("../store.jl")

const POLY_SIZES = 4:9
# The sizes of the classes run by default: 9 only when named.
const CLASS_SIZES = 4:8

polypath(parts...) = datapath("search-trees", "polyominoes", parts...)
classfile(n::Integer) = polypath("singles-$n.jld2")
classfile(n1::Integer, n2::Integer) = polypath("pairs-$n1-$n2.jld2")
# The warm starts of a class of pairs, beside its full searches, see `run_warmstarted!`.
warmstartfile(n1::Integer, n2::Integer) = polypath("pairs-$n1-$n2-warmstart.jld2")
# The file of a class in the results folder `dir`, as CRAFTS_DATA names one, rather than in DATA_DIR.
classfile_in(dir, class) = joinpath(dir, relpath(classfile(class...), DATA_DIR))

# The polyominoes of each size and their chiral partners, made once.
const POLYS = Dict(n => one_sided_polyominoes(n) for n in POLY_SIZES)
const PARTNERS = Dict(n => chiral_partners(POLYS[n]) for n in POLY_SIZES)
polyform(n, i) = polyform_from_matrix(POLYS[n][i], UnitSquare)

# The classes run by default, in the order they run: the singles, the pairs of equal sizes, then the others.
const CLASSES = [[(n,) for n in CLASS_SIZES]; [(n, n) for n in CLASS_SIZES];
                 sort!([(a, b) for a in CLASS_SIZES for b in CLASS_SIZES if a < b]; by=c -> (sum(c), c[1]))]

# Every key of a class, in order, and the key of each one's mirror image.
classkeys(n::Integer) = collect(eachindex(POLYS[n]))
classkeys(n1::Integer, n2::Integer) =
    [(i, j) for i in eachindex(POLYS[n1]) for j in eachindex(POLYS[n2]) if n1 != n2 || i < j]
mirrorkey(n::Integer, i) = PARTNERS[n][i]
function mirrorkey(n1::Integer, n2::Integer, (i, j))
    a, b = PARTNERS[n1][i], PARTNERS[n2][j]
    return n1 == n2 ? minmax(a, b) : (a, b)
end
classtargets(n::Integer, i) = [polyform(n, i)]
classtargets(n1::Integer, n2::Integer, (i, j)) = [polyform(n1, i), polyform(n2, j)]

# A class's name, like "pairs 5-6", and as named on the command line, like `5` or `5-6`.
classlabel(class) = length(class) == 1 ? "singles $(class[1])" : "pairs $(class[1])-$(class[2])"
parseclass(arg) = Tuple(parse.(Int, split(arg, "-")))

"""
    polyomino_family(params)

Return the polyominoes as a family of `run_class!` of lib/runclasses.jl, its searches run with
`params(class)`.
"""
polyomino_family(params) =
    (; file=class -> classfile(class...), keys=class -> classkeys(class...),
       mirrorkey=(class, key) -> mirrorkey(class..., key), targets=(class, key) -> classtargets(class..., key),
       params, label=classlabel, stopfile=polypath("STOP"),
       describe=(class, key) -> join((repr(POLYS[length(class) == 1 ? class[1] : class[t]][i]) for (t, i) in enumerate(key)), " and "))

"""
    load_class(class...)

Return the file of a class, the singles of `n` cells as `load_class(n)` or the pairs of `n1` and `n2` cells
as `load_class(n1, n2)`, as `load_classfile` reads it.
"""
load_class(class::Integer...) = load_classfile(classfile(class...))

"""
    result(saved, class, key)
    hull_contents(saved, class, key, i)

The output of the search for target `key` of `class` from `saved`, its file as `load_class` reads it, see
`search_result`, and the designable hull of its system `i`, see `search_hull`.
"""
result(saved, class, key) = search_result(saved, key, k -> classtargets(class..., k))
hull_contents(saved, class, key, i) = search_hull(saved, key, k -> classtargets(class..., k), i)
