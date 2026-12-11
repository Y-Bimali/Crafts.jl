### The polyomino searches: every one-sided polyomino of 4 to 9 cells as a single target, and every pair of
### two distinct ones, a class being the singles of one size, `(n,)`, or the pairs of two, `(n1, n2)`.
### The polyominoes of a size are numbered as `one_sided_polyominoes` gives them, a single keyed by its
### number and a pair by `(i, j)`, `i < j` for equal sizes. The files are in data/search-trees/polyominoes,
### see lib/store.jl for what they hold; the warm starts of the pairs of `n1` and `n2` are in
### pairs-n1-n2-warmstart.jld2 and the full searches, of the pairs the warm start found no witness for, in
### pairs-n1-n2.jld2. The entries of a run's stages are made here, see lib/stages.jl and the run/A_*.jl files.
###
### Loads everything needed to read them, lib/core.jl:
###     include("scripts/lib/classes/polyominoes.jl")
###     saved = load_class(5, 6); out = result(saved, (5, 6), (2, 2))

include("../core.jl")

const POLY_SIZES = 4:9

polypath(parts...) = datapath("search-trees", "polyominoes", parts...)
classfile(n::Integer) = polypath("singles-$n.jld2")
classfile(n1::Integer, n2::Integer) = polypath("pairs-$n1-$n2.jld2")
# The warm starts of a class of pairs, beside its full searches.
warmstartfile(n1::Integer, n2::Integer) = polypath("pairs-$n1-$n2-warmstart.jld2")
# The file of a class in the results folder `dir`, as CRAFTS_DATA names one, rather than in DATA_DIR.
classfile_in(dir, class) = joinpath(dir, relpath(classfile(class...), DATA_DIR))

# The polyominoes of each size and their chiral partners, made once.
const POLYS = Dict(n => one_sided_polyominoes(n) for n in POLY_SIZES)
const PARTNERS = Dict(n => chiral_partners(POLYS[n]) for n in POLY_SIZES)
polyform(n, i) = polyform_from_matrix(POLYS[n][i], UnitSquare)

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

# A class's name, like "pairs 5-6", and as written in a run's settings, like `5` or `5-6`.
classlabel(class) = length(class) == 1 ? "singles $(class[1])" : "pairs $(class[1])-$(class[2])"
parseclass(arg) = Tuple(parse.(Int, split(arg, "-")))

# The keywords of the searches by default, of the singles and of the pairs: a run's A changes them with
# `search_params`, as the run's settings say.
const SINGLES_PARAMS = (; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level, enable_rotations=true)
const PAIRS_PARAMS = (; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent, enable_rotations=true, ties=:keep)
class_params(class) = length(class) == 1 ? SINGLES_PARAMS : PAIRS_PARAMS

# The keywords of the warm starts of pairs searched with `params`, stopping at a witness or after `budget`
# enumerations, `nothing` for no limit, see `warmstart_entry`.
warm_params(params, budget) = (; params..., warmstart=(; merges=:cross, witness=true, order=:best, budget))

# Where the search of the single `i` of `n` cells is, in the singles' file of the results folder `dir`, as an
# entry's `parts` and `prior` give a search, see `load_search`: the file, the key, and the targets of it and
# of its mirror image.
singleref(dir, n, i) = (; file=classfile_in(dir, (n,)), key=i, targetsof=Dict(k => [POLYS[n][k]] for k in (i, mirrorkey(n, i))))

# The class's keys linked to their mirror images, the key of each linked to the one it is linked to: of a
# target and its mirror image, the one whose key comes first is searched.
classmirrors(class) = Dict{Any,Any}(key => mirrorkey(class..., key) for key in classkeys(class...)
                                    if mirrorkey(class..., key) < key)

"""
    single_entries(n)

Return the entries of the searches of the singles of `n` cells, one per polyomino not linked to its mirror
image, see `classmirrors`, and those links, for `write_targets`.
"""
function single_entries(n)
    mirrors = classmirrors((n,))
    return [(; key=i, targets=[POLYS[n][i]]) for i in classkeys(n) if !haskey(mirrors, i)], mirrors
end

"""
    pair_entries(n1, n2; singles=nothing)

Return the entries of the searches of the pairs of `n1` and `n2` cells, one per pair not linked to its
mirror image, see `classmirrors`, and those links, for `write_targets`. With `singles`, a results folder,
each entry also has the `parts` of its warm start, see `warmstart_entry`, the searches of its two
polyominoes in the singles' files there, which must have them all, and the predicted `cost` of its full
search, the enumerations of those two searches added, summed over their levels: over the full searches of
6-6, 5-6 and the misses of 4-7, its rank correlates with their time's at 0.61 to 0.67, and the fifth it
ranks costliest holds about 45% of their time, the costliest fifth by time 49-54%.
"""
function pair_entries(n1, n2; singles=nothing)
    class = (n1, n2)
    mirrors = classmirrors(class)
    sources = [key for key in classkeys(class...) if !haskey(mirrors, key)]
    targets(key) = [POLYS[n1][key[1]], POLYS[n2][key[2]]]
    isnothing(singles) && return [(; key, targets=targets(key)) for key in sources], mirrors
    enumerations = Dict(map(unique(class)) do n
        path = classfile_in(singles, (n,))
        isfile(path) || error("$singles has no $(relpath(path, singles))")
        saved = load_classfile(path)
        lacking = [i for i in classkeys(n) if !haskey(saved["results"], get(saved["mirrors"], i, i))]
        isempty(lacking) || error("$path has no search of $(length(lacking)) singles, $(first(lacking)) first")
        row = findfirst(==("enumerations"), saved["levelkeys"])
        n => Dict(i => sum(saved["levels"][get(saved["mirrors"], i, i)][row, :]) for i in classkeys(n))
    end)
    part(t, key) = (; positions=[t], singleref(singles, class[t], key[t])...)
    entries = [(; key, targets=targets(key), parts=[part(1, key), part(2, key)],
                  cost=enumerations[n1][key[1]] + enumerations[n2][key[2]]) for key in sources]
    return entries, mirrors
end

# ------ Triples

# The keywords of the searches of triples by default, changed as the run's settings say, see `search_params`:
# :parent 5, as the pairs ran, widens a level up to fivefold per level, too much at a triple's depth, while
# :level 100 found the fewest species of every greedy pair search it was replayed on.
const TRIPLES_PARAMS = (; maxsize=100, maxpolys=8000, greed=100, greedmode=:level, enable_rotations=true, ties=:keep)
triplesfile(label) = polypath("triples-$label.jld2")

# A set of pieces, `(n, i)` each, as a key: sorted, as a tuple; and its mirror image's.
piecekey(s) = Tuple(sort!(collect(s)))
mirrorpieces(s) = piecekey((n, mirrorkey(n, i)) for (n, i) in s)

"""
    triple_entries(pieces; singles=nothing, pairs=String[])

Return the entries of the searches of every set of three of `pieces`, polyominoes as `(n, i)`, the `i`th of
`n` cells, one per set not linked to its mirror image's, keyed by the set's pieces sorted and the costliest,
by most cells, first, and those links, for `write_targets`. With `singles`, a results folder, and `pairs`,
results folders, each entry has the `lifts` of its search, see `search_entry`: for each of its pieces and of
its pairs of pieces, the search of it, or of its mirror image, in the class file of `singles` or of the
first folder of `pairs` that has one. A piece or pair with none has no lift; the third value is the number
of entries, of those searched, lacking each: a `Dict` of `"single n"` and `"pair n1-n2"` to counts.
"""
function triple_entries(pieces; singles=nothing, pairs=String[])
    sets = Set(piecekey((a, b, c)) for (x, a) in enumerate(pieces) for (y, b) in enumerate(pieces) if y > x
               for (z, c) in enumerate(pieces) if z > y)
    mirrors = Dict{Any,Any}(s => mirrorpieces(s) for s in sets if mirrorpieces(s) < s)
    keys = sort!([s for s in sets if !haskey(mirrors, s)]; by=s -> (-sum(first, s), s))
    files = Dict{String,Any}()   # each class file's keys searched and mirror links, read once
    function searched(path)
        get!(files, path) do
            isfile(path) || return nothing
            saved = load_classfile(path)
            return (; keys=Set(Base.keys(saved["results"])), mirrors=saved["mirrors"])
        end
    end
    # The lift of the pieces `ps`, in their class's key order, at the positions `pos` among the entry's
    # targets, from the first of `dirs` searching them or their mirror image, or `nothing`.
    function lift(dirs, ps, pos)
        class = Tuple(first.(ps))
        key = length(ps) == 1 ? ps[1][2] : (ps[1][2], ps[2][2])
        for dir in dirs
            path = classfile_in(dir, class)
            f = searched(path)
            isnothing(f) && continue
            source = get(f.mirrors, key, key)
            source in f.keys || continue
            source == key && return (; file=path, key, stored=[POLYS[n][i] for (n, i) in ps], positions=pos, mirror=false)
            # The source's pieces, and the positions of their mirror images, in the source's order.
            sp = [(n, s) for (n, s) in zip(class, source isa Tuple ? source : (source,))]
            mpos = [pos[findfirst(==((n, mirrorkey(n, s))), ps)] for (n, s) in sp]
            return (; file=path, key=source, stored=[POLYS[n][s] for (n, s) in sp], positions=mpos, mirror=true)
        end
        return nothing
    end
    lacking = Dict{String,Int}()
    entries = map(keys) do s
        lifts = Any[]
        for (t, p) in enumerate(s)
            isnothing(singles) && break
            l = lift([singles], [p], [t])
            isnothing(l) ? (lacking["single $(p[1])"] = get(lacking, "single $(p[1])", 0) + 1) : push!(lifts, l)
        end
        for (x, y) in ((1, 2), (1, 3), (2, 3))
            isempty(pairs) && break
            l = lift(pairs, [s[x], s[y]], [x, y])
            name = "pair $(s[x][1])-$(s[y][1])"
            isnothing(l) ? (lacking[name] = get(lacking, name, 0) + 1) : push!(lifts, l)
        end
        (; key=s, targets=[POLYS[n][i] for (n, i) in s], lifts)
    end
    return entries, mirrors, lacking
end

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
