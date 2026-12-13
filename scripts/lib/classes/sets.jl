### The searches of sets of three to five distinct polyominoes, each set one search of all its pieces as
### targets: a set keyed by its pieces, `(n, i)` each, the `i`th polyomino of `n` cells, sorted, and a set
### and its mirror image's searched once. A run's set file is triples-<label>.jld2, quads-<label>.jld2 or
### quints-<label>.jld2 in data/search-trees/polyominoes, a class file as lib/store.jl has them, and each
### run has its A in run/sets/, picking its sets and calling `write_sets`; slurm/sets-run.sh submits it with
### E, F and G.
###
### Loads lib/classes/polyominoes.jl, lib/analysis/geometry.jl and lib/stages.jl.

include("polyominoes.jl")
include("../analysis/geometry.jl")
include("../stages.jl")

# The keywords of the searches of sets by default, changed as the run's settings say, see `search_params`:
# :parent 5, as the pairs ran, widens a level up to fivefold per level, too much at a triple's depth, while
# :level 100 found the fewest species of every greedy pair search it was replayed on.
const SETS_PARAMS = (; maxsize=100, maxpolys=8000, greed=100, greedmode=:level, enable_rotations=true, ties=:keep)
const SET_NAMES = Dict(3 => "triples", 4 => "quads", 5 => "quints")
setsfile(k, label) = polypath("$(SET_NAMES[k])-$label.jld2")

# A set of pieces, `(n, i)` each, as a key: sorted, as a tuple; and its mirror image's.
piecekey(s) = Tuple(sort!(collect(s)))
mirrorpieces(s) = piecekey((n, mirrorkey(n, i)) for (n, i) in s)

# Every subset of `k` of `v`, each in `v`'s order.
subsets(v, k) = k == 0 ? [eltype(v)[]] : [[v[i]; s] for i in eachindex(v) for s in subsets(v[i+1:end], k - 1)]

"""
    c1loop_pieces(maxcells)

The polyominoes of up to `maxcells` cells with no symmetry and a loop, as `(n, i)`.
"""
function c1loop_pieces(maxcells)
    c1loop(n, i) = (g = polyomino_geometry(POLYS[n][i]); g.symmetry == :C1 && g.loops > 0)
    return [(n, i) for n in first(POLY_SIZES):maxcells for i in classkeys(n) if c1loop(n, i)]
end

const _PART_NAMES = ("single", "pair", "triple")

"""
    set_entries(pieces, k; select=s -> true, singles=nothing, pairs=String[], triples=String[])

Return the entries of the searches of every set of `k` of `pieces` that `select` takes, polyominoes as
`(n, i)`, `select` given a set's sorted tuple of them and taking a set's mirror image with it, one per set not
linked to its mirror image's, keyed by the set's pieces sorted and the costliest, by most cells, first, and
those links, for `write_targets`. With `singles`, a results folder, `pairs`, results folders, or `triples`,
set files, each entry has the `lifts` of its search, see `search_entry`: for each of its pieces, pairs and
triples of pieces, the search of it, or of its mirror image, in the class file of `singles`, in that of the
first folder of `pairs` that has one, or in the first file of `triples` that has one. A part with none has
no lift; the third value is the number of entries lacking each kind of part: a `Dict` of `"single n"`,
`"pair n1-n2"` and `"triple n1-n2-n3"` to counts.
"""
function set_entries(pieces, k; select=s -> true, singles=nothing, pairs=String[], triples=String[])
    sets = Set(filter(select, [piecekey(s) for s in subsets(pieces, k)]))
    mirrors = Dict{Any,Any}(s => mirrorpieces(s) for s in sets if mirrorpieces(s) < s)
    keys = sort!([s for s in sets if !haskey(mirrors, s)]; by=s -> (-sum(first, s), s))
    files = Dict{String,Any}()   # each file's keys searched and mirror links, read once
    function searched(path)
        get!(files, path) do
            isfile(path) || return nothing
            saved = load_classfile(path)
            return (; keys=Set(Base.keys(saved["results"])), mirrors=saved["mirrors"])
        end
    end
    # The files a part of the pieces `ps` may be in, in order, its key there, and the pieces of a key there.
    function locate(ps)
        length(ps) == 3 && return triples, Tuple(ps), collect
        class = Tuple(first.(ps))
        dirs = length(ps) == 1 ? (isnothing(singles) ? String[] : [singles]) : pairs
        key = length(ps) == 1 ? ps[1][2] : (ps[1][2], ps[2][2])
        return [classfile_in(d, class) for d in dirs], key, key -> collect(zip(class, key isa Tuple ? key : (key,)))
    end
    # The lift of the pieces `ps`, in the entry's key order, at the positions `pos` among its targets, from the
    # first file searching them or their mirror image, or `nothing`.
    function lift(ps, pos)
        paths, key, piecesof = locate(ps)
        for path in paths
            f = searched(path)
            isnothing(f) && continue
            source = get(f.mirrors, key, key)
            source in f.keys || continue
            source == key && return (; file=path, key, stored=[POLYS[n][i] for (n, i) in ps], positions=pos, mirror=false)
            # The source's pieces, and the positions of their mirror images, in the source's order.
            sp = piecesof(source)
            mpos = [pos[findfirst(==((n, mirrorkey(n, i))), ps)] for (n, i) in sp]
            return (; file=path, key=source, stored=[POLYS[n][i] for (n, i) in sp], positions=mpos, mirror=true)
        end
        return nothing
    end
    given = (!isnothing(singles), !isempty(pairs), !isempty(triples))
    lacking = Dict{String,Int}()
    entries = map(keys) do s
        targets = [POLYS[n][i] for (n, i) in s]
        any(given) || return (; key=s, targets)
        lifts = Any[]
        for m in 1:min(k - 1, 3), pos in subsets(collect(1:k), m)
            given[m] || continue
            l = lift(collect(s[pos]), pos)
            name = "$(_PART_NAMES[m]) $(join((s[p][1] for p in pos), '-'))"
            isnothing(l) ? (lacking[name] = get(lacking, name, 0) + 1) : push!(lifts, l)
        end
        (; key=s, targets, lifts)
    end
    return entries, mirrors, lacking
end

"""
    write_sets(k, label, pieces, what; select=s -> true, lifts=true)

Stage A of a run of sets, as a file of run/sets/ calls it: write the run's targets.jld2, the search of every
set of `k` of `pieces` that `select` takes, see `set_entries`, into the set file of `label`, see `setsfile`,
and polyominoes.jld2, the polyominoes the keys number, describing the sets as `what` in the log. From the
environment, as slurm/sets-run.sh sets it: MAXSIZE, MAXPOLYS, GREED and TIES, for the searches, see
`search_params` and `SETS_PARAMS`; unless `lifts` is false, SINGLES, a results folder, PAIRS, results
folders, and TRIPLES, set files, each list separated by `:`, holding the searches to lift statuses from,
each optional; and NF, the number of chunks, which, if given, is checked against the number of sets.
"""
function write_sets(k, label, pieces, what; select=s -> true, lifts=true)
    lift(name) = lifts ? get(ENV, name, "") : ""
    singles = lift("SINGLES")
    pairs, triples = (filter(!isempty, split(lift(name), ':')) for name in ("PAIRS", "TRIPLES"))
    for f in triples
        isfile(f) || error("no set file $f")
    end
    entries, mirrors, lacking = set_entries(pieces, k; select, singles=isempty(singles) ? nothing : singles, pairs,
                                            triples)
    println("=== $(length(entries)) $(SET_NAMES[k]) of $(length(pieces)) polyominoes, $what: ",
            join(("$n#$i" for (n, i) in pieces), " "))
    lifts || println("    no lifts, whatever SINGLES, PAIRS and TRIPLES say")
    lifts && println("    lifts from singles in ", isempty(singles) ? "none" : singles, "; pairs in ",
            isempty(pairs) ? "none" : join(pairs, ", "), "; triples in ", isempty(triples) ? "none" : join(triples, ", "),
            isempty(lacking) ? "; none lacking" :
            "; lacking, of the sets searched: " * join(("$k for $v" for (k, v) in sort!(collect(lacking))), ", "))
    nf = parse(Int, get(ENV, "NF", "0"))
    nf in (0, length(entries)) ||
        println("    NF is $nf, for $(length(entries)) sets: ", nf > length(entries) ? "some chunks will be empty" :
                "chunks of up to $(cld(length(entries), nf))")
    write_targets(workdir(), entries, mirrors; params=Dict("full" => search_params(SETS_PARAMS)),
                  outfiles=Dict("full" => setsfile(k, label)), label="$(SET_NAMES[k]) $label")
    save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
end
