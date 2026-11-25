### Runs the search of explore/designabletargettree_vmf.jl for every one-sided polyomino of 4 to 8 cells as a
### single target, and for every pair of two distinct ones, with the bounded check capped at maxsize 50 and
### maxpolys 4000: the singles without greed, the pairs with greed 5 under `:parent` greed, each parent
### keeping its 5 best children, since `:legacy` greed 10, as in regenerate_vmf_searches.jl, grows a level
### up to tenfold from the one above and takes minutes for a single pair of pentominoes.
###
### The polyominoes of each size are those of `TargetInstantiators.one_sided_polyominoes`, numbered as it
### numbers them, and saved, with their `chiral_partners`, to data/search-trees/polyominoes/polyominoes.jld2.
### The results go to one file per size of single or pair of sizes, in data/search-trees/polyominoes:
### - singles-<n>.jld2: keyed by the polyomino's number among those of `n` cells,
### - pairs-<n1>-<n2>.jld2, n1 <= n2: keyed by `(i, j)`, polyomino `i` of `n1` cells and `j` of `n2`, its
###   targets in that order, with `i < j` when the sizes are equal.
### Each file holds:
### - `results`: the search's output for each target searched, in the compact form of `compact_output`,
###   each form kept as the merge that makes it from its first parent's, which `result` expands,
### - `mirrors`: for each target not searched, the key of its mirror image, which was, see `result`,
### - `times`: the wall time of each search, and `stats`, its counts and phase times, see below,
### - `levels`: the same counts and times for each level of the search, a matrix, a row per name of
###   `LEVEL_KEYS`, saved as `levelkeys`, and a column per level, most species first; `level_stats` reads
###   them. Searches run before these were added have none.
### - `params`: the search parameters, every keyword it was run with, defaults included,
### - `run`: the run each search was made in, its position in `runs`, which holds each run's context, see
###   `run_context`: when it started, the machine, Julia and its threads, the Crafts.jl commit and whether
###   its tree had uncommitted changes, the Roly version, and SHA-1 hashes of the files of the search, so
###   that a search made with changed code can be told apart even without a commit.
### So the singles of a size, or the pairs of two sizes, are one file, and `load_class` reads one.
###
### Of a target and its mirror image, only the one whose key comes first is searched, the other linked to
### it in `mirrors`, its output rebuilt from the first's when asked for, see `result`. A target that is its
### own mirror image is searched. The tetromino and pentomino results of data/search-trees are not reused,
### since they were made under other caps and greed.
###
### The stats of each search hold its counts, see `_search_designs_target_vmf`, and these times, in
### seconds: `time_merging`, making and filing the forms, and `time_evaluating`, the bounded checks and
### verdicts, both wall times, and, within the latter, `time_enumerating`, the enumerations, `isbounded`
### included, and `time_hull`, the verdicts, mostly designable hull LPs, both summed over the threads that
### ran them. The seed's level is left out of both `stats` and `levels`, and is in `times` alone. The
### counts of records by status, `unbounded`, `toolarge` and `toomanystructures`, came with `levels`.
###
### An LP anomaly, a designable hull LP leaving a slack off 0 and 1, which cannot happen in exact
### arithmetic, or not ending OPTIMAL, points to a bug or a failed solve. Each is
### printed in full to the log as it happens, in a block starting `!!!`, with the targets, the form, the
### rules and the structures whose slacks are off; its search's line ends `!!! … LP ANOMALIES`, and its
### class's summary lists them. So `grep '!!!' run.log` finds every one. `stats` counts them, as
### `lpanomalies`. The hull LPs are solved with HiGHS's simplex, see `hull_lp`.
###
### The classes run in order: the singles, smallest first, the pairs of equal sizes, smallest first, and
### the pairs of unequal sizes, by their total number of cells, then by the smaller size. The searches of a
### class run side by side on the threads Julia has, so that small ones keep them all busy; each class is
### saved every `SAVE_SECONDS` and when it ends. A target already in its file is skipped, so a run stopped
### picks up where it left off. To stop: Ctrl-C, after which the searches under way finish and the class is
### saved, or create the file data/search-trees/polyominoes/STOP, which does the same between searches.
###
### Run from Crafts.jl, in the REPL:
###     julia --project=scripts -t auto
###     julia> include("scripts/run/polyomino_searches.jl")
### or from the terminal: `julia --project=scripts -t auto scripts/run/polyomino_searches.jl`. Naming classes
### after the file runs only those, in that order: `... polyomino_searches.jl 4-5 4-6 5-6`. Defining
### `RUN = false` before the include only defines everything, for `load_class` and `result`.

using Roly, Crafts, HiGHS, Convex, JLD2, Graphs, Dates, SHA, Pkg
include("../lib/paths.jl")
include("../lib/targetmatrices.jl")
include("../lib/polyformfrommatrix.jl")
include("../explore/designabletargettree_vmf.jl")
using .TargetInstantiators

using Logging # Prevents warnings from optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

const POLY_SIZES = 4:8
const POLY_SINGLES = (; maxsize=50, maxpolys=4000, greed=nothing, greedmode=:level)
const POLY_PAIRS = (; maxsize=50, maxpolys=4000, greed=5, greedmode=:parent)
const SAVE_SECONDS = 300
const DATA_NAMES = ("results", "mirrors", "times", "stats", "levels", "params", "run")
# The keywords every search runs with besides those of `POLY_SINGLES` or `POLY_PAIRS`, saved with them.
const SEARCH_DEFAULTS = (; enable_rotations=true, isbounded_check=true, prune=true)
# The files of the search, relative to Crafts.jl, hashed into each run's context, with src as one hash.
const CONTEXT_FILES = ["src", "ext/CraftsConvexExt.jl", "scripts/explore/designabletargettree_vmf.jl",
                       "scripts/lib/designabletargettree.jl", "scripts/lib/targetmatrices.jl",
                       "scripts/lib/polyformfrommatrix.jl", "scripts/run/polyomino_searches.jl", "scripts/Manifest.toml"]
const LEVEL_KEYS = [:species, :merges, :pruned, :known, :records, :groups, :enumerations, :mirrorpairs, :lps,
                    :freefails, :unbounded, :toolarge, :toomanystructures, :exact, :withvariants, :undesignable,
                    :output, :kept, :lpanomalies, :time_merging, :time_evaluating, :time_enumerating,
                    :time_hull]

polypath(parts...) = datapath("search-trees", "polyominoes", parts...)
classfile(n::Integer) = polypath("singles-$n.jld2")
classfile(n1::Integer, n2::Integer) = polypath("pairs-$n1-$n2.jld2")

# The polyominoes of each size and their chiral partners, made once.
const POLYS = Dict(n => one_sided_polyominoes(n) for n in POLY_SIZES)
const PARTNERS = Dict(n => chiral_partners(POLYS[n]) for n in POLY_SIZES)
polyform(n, i) = polyform_from_matrix(POLYS[n][i], UnitSquare)

# The classes, in the order they run: the singles, the pairs of equal sizes, then the others.
const CLASSES = [[(n,) for n in POLY_SIZES]; [(n, n) for n in POLY_SIZES];
                 sort!([(a, b) for a in POLY_SIZES for b in POLY_SIZES if a < b]; by=c -> (sum(c), c[1]))]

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

# A merge `(i, j, Δψ)` of `merge_vertices`, `i < j <= 64` and `0 <= Δψ < 16`, as one integer, and back. No
# merge is 0, which stands for none.
_packmerge(i, j, Δψ) = UInt16((i - 1) << 10 | (j - 1) << 4 | Δψ)
_unpackmerge(c) = (Int(c >> 10) + 1, Int(c >> 4 & 0x3f) + 1, Int(c & 0x0f))

# Integers as Int16 if they fit, else Int32, and, if not negative, as UInt8 if they fit.
_narrow(x) = all(v -> typemin(Int16) <= v <= typemax(Int16), x) ? Int16.(x) : Int32.(x)
_narrowsize(x) = all(v -> 0 <= v <= typemax(UInt8), x) ? UInt8.(x) : _narrow(x)

# The verdict of a valid system from its number of variants, as the search gives it.
_verdict(nvariants) = nvariants > 0 ? WithVariants : nvariants == 0 ? Exact : nothing

# The form `x` came from, among the forms `byform` maps to their nodes, `x` having one vertex fewer: the one
# of lowest node from which a merge makes `x`, and that merge, packed, or `(0, 0x0000)` if none. A form's
# vertices are in order of their smallest species, each species in order, the first at rotation 0, which
# `merge_vertices` keeps, merging `j` into `i < j` and turning `j` by `Δψ`. So each split of a vertex of `x`
# in two, the part with its first species staying, the other turned back to its own first species' rotation
# 0, makes the one form from which a merge makes `x` that way.
function _firstmaker(x::VertexMergedForm, byform::AbstractDict)
    n = x.nsites
    best = (0, 0x0000)
    for (k, V) in enumerate(x.vertices), mask in 1:(1 << (length(V) - 1)) - 1
        moved = [isodd(mask >> (t - 2)) for t in 2:length(V)]
        A, B = [V[1]; V[2:end][.!moved]], V[2:end][moved]
        Δψ = first(B).rotation
        B = [Crafts.SpeciesAtRotation((e.species, mod(e.rotation - Δψ, n))) for e in B]
        vertices = sort!([x.vertices[1:k-1]; [A]; x.vertices[k+1:end]; [B]]; by=v -> first(v).species)
        node = get(byform, VertexMergedForm(vertices, n), 0)
        (node == 0 || best[1] != 0 && best[1] < node) && continue
        best = (node, _packmerge(findfirst(==(A), vertices), findfirst(==(B), vertices), Δψ))
    end
    return best
end

# Each system's first parent in the network of a compact output, 0 for the seed.
function _firstparents(c)
    parents = zeros(Int, length(c.expanded))
    for (s, d) in eachcol(c.edges)
        parents[d] = parents[d] == 0 ? s : min(parents[d], s)
    end
    return parents
end

"""
    compact_output(out)

Return the search's output `out` in a compact form for storage, as a named tuple of plain arrays:
- `nseed`: the number of seed species, the first system's,
- `merges`: for each system but the seed, 0, the merge, `(i, j, Δψ)` of `merge_vertices` packed in one
  integer, that makes its first form from that of its first parent, the parent of lowest node,
- `edges`: the network's edges, a column each, source above destination,
- `expanded`, `nvariants`: as in `out`, and `nstructures`, as Int16 if it fits,
- `verdicts`: each `VariantVerdict` as its integer, -1 for `nothing`, only if any differs from the one
  its number of variants gives, `WithVariants` if more than 0, `Exact` if 0, `nothing` if -1,
- `lpanomalies`, `lpknown`: the systems whose LP was an anomaly, 1, see `_lp_outcome`, every other
  having ended `OPTIMAL`, 0, but, if some outcome is not known, -2, as are most of those of the searches
  given their failed records after the fact, those not in `lpknown`, which is kept only then; neither if
  none is known, and, should any other outcome turn up, `lpoutcomes` instead, as in `out`,
- `maxsizes`: as in `out`, as UInt8 if they fit, only if any is known, not 0, as none of the searches
  saved before 2026-11-24 are,
- `failedparents`, `failedmerges`, `failedreasons`: for each record of `out.failed`, if it has them, the
  system whose form one merge made its own, of lowest node, 0 for the seed's, that merge, as in `merges`,
  and its `FailReason` as an integer,
- `failednstructures`, `failedmaxsizes`: the numbers of structures and largest structures of the failed
  records of a `Bounded` group, `FailUndesignable` and `FailFreeFail`, in order, as Int16 and UInt8 if
  they fit, the others' being 0; `failedmaxsizes` only if any is known, as `maxsizes`,
- `failedlpanomalies`: the failed records whose LP was an anomaly, every other `FailUndesignable` one's
  having ended `OPTIMAL`, the others having had none, -1; or, should any other outcome turn up,
  `failedlpoutcomes`, the outcomes of the `FailUndesignable` records, as below.
A field of the failed records that only some of them have a value for keeps theirs alone, in order, so
that a record's entry is found by counting the records before it that have one, see `stored_failed`. Should
a record without one have had another value after all, its field is kept for every record.
The search makes each form by merging two vertices of its first parent's and keeps it, so that the forms,
and with them the rule sets, see `rules_from_vmf`, and the rest of the orbits, from the symmetries of the
targets, are rebuilt merge by merge from the seed's; see `stored_forms` and `expand_output`. The search's
`params` are saved apart, in the file's.

Searches saved before 2026-11-20 were kept with the forms themselves, `placements` and
`failedplacements`, a column per form, rows `2a - 1` and `2a` the vertex and the rotation of seed species
`a`, as `placements` gives them, besides `verdicts`, and `nstructures` as Int32, those of
2026-11-20 to 2026-11-23 with `failednstructures` and `failedlpoutcomes` for every failed record, and those
before 2026-11-24 with every LP outcome, `lpoutcomes` and `failedlpoutcomes`, rather than the anomalies;
`stored_forms`, `stored_lpoutcomes`, `stored_failed` and `expand_output` read them all.
"""
function compact_output(out)
    firsts = first.(out.vmfs)
    seedform = firsts[1]
    n, nseed = seedform.nsites, length(seedform.vertices)
    sum(length, seedform.vertices) == nseed || throw(ArgumentError("the first system is not the seed"))
    nseed <= 64 && n <= 16 || throw(ArgumentError("merges are packed for at most 64 species of 16 sites"))
    edges = reshape(Int32[x for e in Graphs.edges(out.network) for x in (Graphs.src(e), Graphs.dst(e))], 2, :)
    # The expanded systems by their number of vertices, each form mapped to its node.
    byform = Dict{Int,Dict{VertexMergedForm,Int}}()
    for (v, x) in enumerate(firsts)
        out.expanded[v] && (get!(Dict{VertexMergedForm,Int}, byform, length(x.vertices))[x] = v)
    end
    maker(x) = _firstmaker(x, get(byform, length(x.vertices) + 1, Dict{VertexMergedForm,Int}()))
    merges = zeros(UInt16, length(firsts))
    parents = _firstparents((; expanded=out.expanded, edges))
    for v in 2:length(firsts)
        p, merges[v] = maker(firsts[v])
        p == parents[v] || error("system $v: its first parent is $(parents[v]), but its form is made from $p's")
    end
    c = (; nseed=Int8(nseed), merges, edges, expanded=BitVector(out.expanded), nstructures=_narrow(out.nstructures),
         nvariants=Int16.(out.nvariants))
    all(_verdict.(out.nvariants) .=== out.verdicts) ||
        (c = (; c..., verdicts=Int8[isnothing(v) ? -1 : Integer(v) for v in out.verdicts]))
    if hasproperty(out, :lpoutcomes)
        lp = out.lpoutcomes
        if !all(x -> x in (-2, 0, 1), lp)
            c = (; c..., lpoutcomes=Int8.(lp))
        elseif any(!=(-2), lp)
            c = (; c..., lpanomalies=Int32.(findall(==(1), lp)))
            any(==(-2), lp) && (c = (; c..., lpknown=Int32.(findall(!=(-2), lp))))
        end
    end
    hasproperty(out, :maxsizes) && any(>(0), out.maxsizes) && (c = (; c..., maxsizes=_narrowsize(out.maxsizes)))
    hasproperty(out, :failed) || return c
    f = out.failed
    made = [x == seedform ? (0, 0x0000) : maker(x) for x in f.vmfs]
    for (r, (p, _)) in enumerate(made)
        p == 0 && f.vmfs[r] != seedform && error("failed record $r: no expanded system's form makes its own")
    end
    reasons = Int8.(Integer.(f.reasons))
    c = (; c..., failedparents=Int32.(first.(made)), failedmerges=last.(made), failedreasons=reasons,
         failednstructures=_narrow(_sparse(f.nstructures, _hasnstructures.(reasons), 0)))
    haslp = _haslpoutcome.(reasons)
    c = all(i -> haslp[i] ? f.lpoutcomes[i] in (0, 1) : f.lpoutcomes[i] == -1, eachindex(haslp)) ?
        (; c..., failedlpanomalies=Int32.(findall(==(1), f.lpoutcomes))) :
        (; c..., failedlpoutcomes=Int8.(_sparse(f.lpoutcomes, haslp, -1)))
    hasproperty(f, :maxsizes) && any(>(0), f.maxsizes) &&
        (c = (; c..., failedmaxsizes=_narrowsize(_sparse(f.maxsizes, _hasnstructures.(reasons), 0))))
    return c
end

# Which failed records, by their `FailReason` as an integer, have a number of structures, those of a
# `Bounded` group, and an LP outcome, those an LP found undesignable; see `compact_output`.
_hasnstructures(reason) = reason == Integer(FailUndesignable) || reason == Integer(FailFreeFail)
_haslpoutcome(reason) = reason == Integer(FailUndesignable)

# The entries `x` of the records `has` marks, if every other is `none`, else all of `x`, and back, to an
# entry for every record, `none` for those without one.
_sparse(x, has, none) = all(==(none), x[.!has]) ? x[has] : x
function _unsparse(x, has, none)
    length(x) == length(has) && return x
    length(x) == count(has) || error("$(length(x)) entries for $(count(has)) records with one")
    full = fill(convert(eltype(x), none), length(has))
    full[has] = x
    return full
end

"""
    stored_failed(c; vmfs=stored_forms(c).failed)

Return the failed records of `c`, a search's `compact_output`, as its output's `failed`: a named tuple of
their first forms, `vmfs`, `reasons`, `nstructures`, 0 for those of a group not `Bounded`, and
`lpoutcomes`, -1 for those without an LP, and, if it has them, `maxsizes`, 0 as `nstructures`; `nothing`
if it has none. The forms can be passed if decoded already.
"""
function stored_failed(c; vmfs=nothing)
    hasproperty(c, :failedreasons) || return nothing
    reasons = c.failedreasons
    haslp = _haslpoutcome.(reasons)
    if hasproperty(c, :failedlpanomalies)
        lpoutcomes = Int8[h ? 0 : -1 for h in haslp]
        lpoutcomes[c.failedlpanomalies] .= 1
    else
        lpoutcomes = Int8.(_unsparse(c.failedlpoutcomes, haslp, -1))
    end
    f = (; vmfs=something(vmfs, stored_forms(c).failed), reasons=FailReason.(reasons),
         nstructures=Int.(_unsparse(c.failednstructures, _hasnstructures.(reasons), 0)), lpoutcomes)
    hasproperty(c, :failedmaxsizes) &&
        (f = (; f..., maxsizes=Int.(_unsparse(c.failedmaxsizes, _hasnstructures.(reasons), 0))))
    return f
end

"""
    stored_forms(c)

Return the first form of each system of `c`, a search's `compact_output`, and of each of its failed
records, `nothing` if it has none, as a named tuple of `systems` and `failed`.
"""
function stored_forms(c)
    n = nsites(UnitSquare)
    if hasproperty(c, :placements)
        forms(placements) = map(eachcol(placements)) do col
            vertex, rotation = col[1:2:end], col[2:2:end]
            VertexMergedForm([[(Int(a), Int(rotation[a])) for a in findall(==(k), vertex)] for k in 1:maximum(vertex)], n)
        end
        return (; systems=forms(c.placements),
                failed=hasproperty(c, :failedplacements) ? forms(c.failedplacements) : nothing)
    end
    seedform = VertexMergedForm([[(a, 0)] for a in 1:c.nseed], n)
    systems = Vector{VertexMergedForm}(undef, length(c.merges))
    systems[1] = seedform
    for (v, p) in enumerate(_firstparents(c))
        v == 1 && continue
        0 < p < v || error("system $v has first parent $p")
        systems[v] = merge_vertices(systems[p], _unpackmerge(c.merges[v])...)
    end
    hasproperty(c, :failedparents) || return (; systems, failed=nothing)
    failed = [p == 0 ? seedform : merge_vertices(systems[p], _unpackmerge(m)...)
              for (p, m) in zip(c.failedparents, c.failedmerges)]
    return (; systems, failed)
end

# The verdicts of the systems of a compact output, and their LP outcomes, `nothing` if it has none, see
# `compact_output`.
stored_verdicts(c) = hasproperty(c, :verdicts) ? [v < 0 ? nothing : VariantVerdict(v) for v in c.verdicts] :
                     _verdict.(c.nvariants)
function stored_lpoutcomes(c)
    if hasproperty(c, :lpanomalies)
        lp = fill(Int8(hasproperty(c, :lpknown) ? -2 : 0), length(c.expanded))
        hasproperty(c, :lpknown) && (lp[c.lpknown] .= 0)
        lp[c.lpanomalies] .= 1
        return lp
    end
    hasproperty(c, :lpoutcomes) && return Int8.(c.lpoutcomes)
    return hasproperty(c, :failedreasons) ? fill(Int8(-2), length(c.expanded)) : nothing
end

"""
    expand_output(c, targets)

Return the search's output, as `create_designs_target_vmf` returns it, from `c`, its `compact_output`, the
search having been for `targets`, and `params`, its parameters, if given, as the file's `params` holds
them. Each system is rebuilt from its first form by `rules_from_vmf`, so its species are numbered as the
search numbered them, though its bond colors may be numbered otherwise. A search saved before a field was
kept has none: `nvariants` comes back as -1 each, and `lpoutcomes` and `failed` are left out.
"""
function expand_output(c, targets; params=nothing)
    seed = fully_addressable_designs(targets, UnitSquare)
    symmetries = target_symmetries(seed, fully_addressable_layouts(targets))
    forms = stored_forms(c)
    firsts = forms.systems
    network = SimpleDiGraph(length(firsts))
    foreach(e -> add_edge!(network, e[1], e[2]), eachcol(c.edges))
    out = (; systems=[rules_from_vmf(seed, v) for v in firsts], network, vmfs=[orbit(v, symmetries) for v in firsts],
           verdicts=stored_verdicts(c), nstructures=Int.(c.nstructures), expanded=Vector{Bool}(c.expanded),
           nvariants=hasproperty(c, :nvariants) ? Int.(c.nvariants) : fill(-1, length(firsts)))
    lps = stored_lpoutcomes(c)
    isnothing(lps) || (out = (; out..., lpoutcomes=lps))
    hasproperty(c, :maxsizes) && (out = (; out..., maxsizes=Int.(c.maxsizes)))
    failed = stored_failed(c; vmfs=forms.failed)
    isnothing(failed) || (out = (; out..., failed))
    isnothing(params) || (out = (; out..., params))
    return out
end

"""
    hull_contents(saved, class, key, i)

Return the designable hull of system `i` of the search for target `key` of `class`, from `saved`, its file
as `load_class` reads it, rebuilt: the system's rules enumerated again under its search's caps, as a named
tuple of `rules`, the `structures` they allow, the positions of the `targets` among them, the `hull`, and
the `variants`, the hull's structures besides the targets. Their number is the system's `nvariants`, which
the search keeps, unlike the positions, which hold only for one enumeration.
"""
function hull_contents(saved, class, key, i)
    out = result(saved, class, key)
    rules = out.systems[i]
    ps = saved["params"][get(saved["mirrors"], key, key)]
    status, _, strs = enumerate_bounded(rules; ps.maxsize, ps.maxpolys)
    status == Bounded || error("system $i of $key enumerated as $status this time")
    n = nsites(UnitSquare)
    place = Crafts.placements(first(out.vmfs[i]))
    targets = [_findone(implied_structure(rules, place, n, l), strs) for l in fully_addressable_layouts(classtargets(class..., key))]
    hull = first(hull_lp(_compositionmatrix(strs), targets))
    variants = setdiff(hull, targets)
    out.nvariants[i] < 0 || length(variants) == out.nvariants[i] ||
        @error "system $i of $key: $(length(variants)) variants in the hull now, $(out.nvariants[i]) in the search"
    return (; rules, structures=strs, targets, hull, variants)
end

"""
    load_class(class...)

Return the saved file of a class, the singles of `n` cells as `load_class(n)` or the pairs of `n1` and `n2`
cells as `load_class(n1, n2)`, as a `Dict` of `results`, `mirrors`, `times`, `stats`, `levels` and `params`,
empty for a class not begun, and `levelkeys`, the row names of `levels`.
"""
function load_class(class::Integer...)
    path = classfile(class...)
    saved = isfile(path) ? load(path) : Dict{String,Any}()
    data = Dict{String,Any}(name => get(saved, name, Dict{Any,Any}()) for name in DATA_NAMES)
    data["levelkeys"] = get(saved, "levelkeys", string.(LEVEL_KEYS))
    data["runs"] = get(saved, "runs", Dict{String,Any}[])
    return data
end

# Run a command, its output, or `nothing` if it fails.
_tryread(cmd) = try readchomp(pipeline(cmd; stderr=devnull)) catch; nothing end

# The SHA-1 of a file, or of a directory's .jl files, names and contents, in sorted order.
function _filehash(path)
    isfile(path) && return bytes2hex(open(sha1, path))
    isdir(path) || return nothing
    ctx = SHA.SHA1_CTX()
    for (root, _, files) in walkdir(path), f in sort(files)
        endswith(f, ".jl") || continue
        SHA.update!(ctx, codeunits(relpath(joinpath(root, f), path)))
        SHA.update!(ctx, read(joinpath(root, f)))
    end
    return bytes2hex(SHA.digest!(ctx))
end

"""
    run_context()

The context of a run, as a `Dict` saved in a class's `runs`: `started`, `host`, `julia`, `threads`, `args`,
the command line's, `crafts_commit` and `crafts_dirty`, whether Crafts.jl had uncommitted changes, `roly`,
its version and tree hash, `slack_tol`, see `SLACK_TOL`, and `files`, the SHA-1 of each of `CONTEXT_FILES`.
"""
function run_context()
    root = pkgdir(Crafts)
    roly = only(d for d in values(Pkg.dependencies()) if d.name == "Roly")
    dirty = _tryread(`git -C $root status --porcelain`)
    return Dict{String,Any}("started" => string(now()), "host" => gethostname(), "julia" => string(VERSION),
                            "threads" => Threads.nthreads(), "args" => copy(ARGS),
                            "crafts_commit" => _tryread(`git -C $root rev-parse HEAD`),
                            "crafts_dirty" => isnothing(dirty) ? nothing : !isempty(dirty),
                            "roly" => "$(roly.version) $(something(roly.tree_hash, roly.git_revision, "?"))",
                            "slack_tol" => SLACK_TOL,
                            "files" => Dict(f => _filehash(joinpath(root, f)) for f in CONTEXT_FILES))
end

# A search's per-level counts as a matrix, rows in the order of `LEVEL_KEYS`, a count it lacks 0.
level_matrix(levels) = Float64[get(lv, key, 0) for key in LEVEL_KEYS, lv in levels]

"""
    level_stats(saved, key)

Return the counts and times of each level of the search for target `key` from `saved`, its class's file
as `load_class` reads it, as a named tuple of vectors, one entry per level, most species first, named as
`LEVEL_KEYS`; for a target linked to its mirror image, those of that image, which are the same. `nothing`
if the search has none, having run before they were added.
"""
function level_stats(saved, key)
    key = get(saved["mirrors"], key, key)
    haskey(saved["levels"], key) || return nothing
    M = saved["levels"][key]
    return NamedTuple{Tuple(Symbol.(saved["levelkeys"]))}(Tuple(M[i, :] for i in axes(M, 1)))
end

"""
    result(saved, class, key)

Return the search's output for target `key` of `class`, `(n,)` or `(n1, n2)`, from `saved`, its file as
`load_class` reads it, as `create_designs_target_vmf` returns it: the output saved, expanded, see
`expand_output`, or, for a target linked to its mirror image, that image's output carried onto it, see
`carry_search`, with the search's `params`, so that it can be extended, see `extend_designs_target_vmf`.
`nothing` if the class has not reached it.
"""
function result(saved, class, key)
    source = get(saved["mirrors"], key, key)
    haskey(saved["results"], source) || return nothing
    out = expand_output(saved["results"][source], classtargets(class..., source); params=get(saved["params"], source, nothing))
    source == key && return out
    return carry_search(out, classtargets(class..., source), classtargets(class..., key); flip=true)
end

_seconds(t) = t < 120 ? "$(round(t; digits=1)) s" : t < 7200 ? "$(round(t / 60; digits=1)) min" : "$(round(t / 3600; digits=2)) h"

"""
    run_class!(class)

Search every target of `class`, `(n,)` or `(n1, n2)`, not yet in its file, as this file's header says, and
return the class's file as `load_class` reads it.
"""
function run_class!(class)
    saved = load_class(class...)
    results, mirrors, times, stats, levels, params, run = (saved[k] for k in DATA_NAMES)
    runs = saved["runs"]
    ps = (; (length(class) == 1 ? POLY_SINGLES : POLY_PAIRS)..., SEARCH_DEFAULTS...)
    path = classfile(class...)
    label = length(class) == 1 ? "singles $(class[1])" : "pairs $(class[1])-$(class[2])"

    # Links to the mirror images that come first, before searching.
    for key in classkeys(class...)
        mk = mirrorkey(class..., key)
        mk < key && (mirrors[key] = mk)
    end
    todo = [key for key in classkeys(class...) if !haskey(mirrors, key) && !haskey(results, key)]
    total = length(classkeys(class...))
    println("\n=== $label: $total targets, $(length(mirrors)) linked to their mirror images, ",
            "$(length(results)) done before, $(length(todo)) to search; saving to $path")
    flush(stdout)

    isempty(todo) || push!(runs, run_context())
    runindex = length(runs)
    save() = jldsave(path; results, mirrors, times, stats, levels, params, run, runs, levelkeys=string.(LEVEL_KEYS))
    lk = ReentrantLock()
    stop = Threads.Atomic{Bool}(false)
    jobs = Channel{Any}(length(todo))
    foreach(key -> put!(jobs, key), todo)
    close(jobs)
    done, elapsed, lastsave, start = Threads.Atomic{Int}(0), Threads.Atomic{Float64}(0.0), Ref(time()), time()

    # An LP anomaly points to a bug, so each is printed in full as it happens, and the class's are listed
    # at its end. See `print_lp_anomaly`.
    anomalies = Any[]
    report(key) = a -> lock(lk) do
        println("\n!!! [$label] $key, targets ", join((repr(POLYS[length(class) == 1 ? class[1] : class[t]][i])
                                                     for (t, i) in enumerate(key)), " and "))
        print_lp_anomaly(stdout, a)
        push!(anomalies, key)
    end

    function worker()
        for key in jobs
            (stop[] || isfile(polypath("STOP"))) && (stop[] = true; break)
            st, lv = Dict{Symbol,Real}(), Dict{Symbol,Real}[]
            t = @elapsed out = create_designs_target_vmf(classtargets(class..., key), UnitSquare; ps..., stats=st,
                                                         levels=lv, report=report(key))
            Threads.atomic_add!(elapsed, t)
            k = Threads.atomic_add!(done, 1) + 1
            lock(lk) do
                results[key], times[key], stats[key], levels[key], params[key] = compact_output(out), t, st, level_matrix(lv), ps
                run[key] = runindex
                lowest = minimum(nspecies, out.systems)
                remaining = (time() - start) / k * (length(todo) - k)
                println("[$label $k/$(length(todo))] $key: $(_seconds(t)), $(length(out.systems)) systems, ",
                        "lowest $lowest species; enumerating $(_seconds(get(st, :time_enumerating, 0.0))), ",
                        "hull $(_seconds(get(st, :time_hull, 0.0))); class done in ~$(_seconds(remaining))",
                        get(st, :lpanomalies, 0) > 0 ? "; !!! $(st[:lpanomalies]) LP ANOMALIES" : "")
                flush(stdout)
                if time() - lastsave[] > SAVE_SECONDS
                    save()
                    lastsave[] = time()
                end
            end
        end
    end

    tasks = [Threads.@spawn(worker()) for _ in 1:Threads.nthreads()]
    try
        foreach(wait, tasks)
    catch e
        e isa InterruptException || rethrow()
        stop[] = true
        println("\nStopping: the searches under way finish, then $label is saved.")
        flush(stdout)
        foreach(t -> try wait(t) catch end, tasks)
    finally
        lock(save, lk)
    end
    println("=== $label: $(done[]) searched in $(_seconds(time() - start)) ($(_seconds(elapsed[])) of searching), ",
            "$(length(results)) of $total in the file, the other $(length(mirrors)) linked")
    isempty(anomalies) || println("!!! $label: $(length(anomalies)) LP anomalies, in ", join(unique(anomalies), ", "),
                                  "; see the !!! reports above")
    flush(stdout)
    stop[] && throw(InterruptException())
    return Dict{String,Any}("results" => results, "mirrors" => mirrors, "times" => times, "stats" => stats,
                            "levels" => levels, "params" => params, "run" => run, "runs" => runs,
                            "levelkeys" => string.(LEVEL_KEYS))
end

# Classes named on the command line, like `5` for the singles of size 5 or `4-6` for those pairs.
parseclass(arg) = Tuple(parse.(Int, split(arg, "-")))

function run_all(classes=isempty(ARGS) ? CLASSES : parseclass.(ARGS))
    # Run from the terminal, Julia would otherwise quit at Ctrl-C rather than let the class be saved.
    isinteractive() || Base.exit_on_sigint(false)
    jldsave(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
    start = time()
    try
        for class in classes
            run_class!(class)
        end
    catch e
        e isa InterruptException || rethrow()
        println("Stopped after $(_seconds(time() - start)).")
        return
    end
    println("\nAll classes finished in $(_seconds(time() - start)).")
end

(@isdefined(RUN) && !RUN) || run_all()
