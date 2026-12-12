### Saving and reading searches: one search's output in a compact form, `compact_output`, and the files of
### classes of searches. A class file holds, each a `Dict` by the key of a target:
### - `results`: the compact output of each target searched,
### - `mirrors`: for each target not searched, the key of its mirror image, which was, see `search_result`,
### - `times`: the wall time of each search, and `stats`, its counts and times, see
###   `_search_designs_target_vmf`,
### - `levels`: the same per level, a matrix with a row per name of `LEVEL_KEYS`, saved as `levelkeys`, and a
###   column per level, most species first, see `level_stats`,
### - `params`: the keywords each search ran with, and `run`, the run it was made in, its position in `runs`,
###   which holds each run's context, see `run_context`.

using JLD2

const DATA_NAMES = ("results", "mirrors", "times", "stats", "levels", "params", "run")

const LEVEL_KEYS = [:species, :merges, :pruned, :known, :records, :groups, :enumerations, :mirrorpairs, :lps,
                    :freefails, :unbounded, :toolarge, :toomanystructures, :exact, :withvariants, :undesignable,
                    :output, :kept, :lpanomalies, :time_merging, :time_evaluating, :time_enumerating,
                    :time_hull]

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

# Counts and positions, none negative, as UInt8, UInt16 or UInt32, the narrowest they fit.
_narrowcount(x) = (m = maximum(x; init=0); m <= typemax(UInt8) ? UInt8.(x) : m <= typemax(UInt16) ? UInt16.(x) : UInt32.(x))

"""
    _packparents(edges, expanded)

The network of a search's systems, `edges` its `(parent, child)` pairs and `expanded` which systems were
expanded, as each system's parents, all of them expanded systems, each by its number among those, the
first 1: `firstparent`, the parent of lowest node, the one its first form is made from, 0 for a system with
none, and the edges from its other parents, `altchild` and `altparent`, in order of child, then of parent.
So a child is its place in `firstparent` rather than stored, and a parent fits in fewer bytes than a node.
"""
function _packparents(edges, expanded)
    number = cumsum(expanded)
    fp = zeros(Int, length(expanded))
    for (s, d) in edges
        expanded[s] || error("an edge from system $s, which was not expanded")
        fp[d] = fp[d] == 0 ? s : min(fp[d], s)
    end
    alt = sort!([(d, number[s]) for (s, d) in edges if s != fp[d]])
    return (; firstparent=_narrowcount([p == 0 ? 0 : number[p] for p in fp]), altchild=_narrowcount(first.(alt)),
            altparent=_narrowcount(last.(alt)))
end

# Each system's first parent in the network of a compact output, by node, 0 for the seed.
function _firstparents(c)
    nodes = findall(c.expanded)
    return [p == 0 ? 0 : nodes[p] for p in c.firstparent]
end

"""
    stored_edges(c)

The network of `c`, a search's `compact_output` or `compact_warmstart`, as a vector of its edges
`(parent, child)`, by node: each system's from its first parent, in order of child, then those from its
other parents, see `_packparents`.
"""
function stored_edges(c)
    nodes = findall(c.expanded)
    edges = [(nodes[p], v) for (v, p) in enumerate(c.firstparent) if p != 0]
    append!(edges, (nodes[p], Int(v)) for (v, p) in zip(c.altchild, c.altparent))
    return edges
end

"""
    compact_output(out)

Return the search's output `out` in a compact form for storage, as a named tuple of plain arrays:
- `nseed`: the number of seed species,
- `merges`: for each system, the merge `(i, j, Δψ)` of `merge_vertices`, packed, that makes its first form
  from its first parent's, the parent of lowest node; 0 for the seed,
- `firstparent`, `altchild`, `altparent`: the network, as each system's parents, see `_packparents` and
  `stored_edges`,
- `expanded`, `nvariants`, `nstructures`: as in `out`, the verdicts following from `nvariants`,
- `lpanomalies`: the systems whose LP was an anomaly, every other having ended `OPTIMAL`; with `lpknown`,
  the systems whose outcome is known, when some are not, -2; neither when none is known,
- `maxsizes`: as in `out`, only if any is known,
- `failedparents`, `failedmerges`, `failedreasons`: for each failed record, the system whose form one merge
  makes its own, 0 for the seed, that merge, and its `FailReason`,
- `failednstructures`, `failedmaxsizes`: those of the failed records of a `Bounded` group, in order,
  `failedmaxsizes` only if any is known,
- `failedlpanomalies`: the failed records whose LP was an anomaly, every other `FailUndesignable` one's
  having ended `OPTIMAL`,
- `failedsources`: where each failed record's status came from, see `IsomorphGroup`, only if any was lifted.
Integers are kept in the narrowest type they fit. The forms, and with them the rule sets, are rebuilt
merge by merge from the seed's, see `stored_forms` and `expand_output`. The `params` are saved apart.
Files written before 2026-12-11 hold the network as `edges`, a column per edge, and `nvariants` as Int16;
run/convert_parents.jl converts them.
"""
function compact_output(out)
    firsts = first.(out.vmfs)
    seedform = firsts[1]
    n, nseed = seedform.nsites, length(seedform.vertices)
    sum(length, seedform.vertices) == nseed || throw(ArgumentError("the first system is not the seed"))
    nseed <= 64 && n <= 16 || throw(ArgumentError("merges are packed for at most 64 species of 16 sites"))
    network = _packparents(((Graphs.src(e), Graphs.dst(e)) for e in Graphs.edges(out.network)), out.expanded)
    # The expanded systems by their number of vertices, each form mapped to its node.
    byform = Dict{Int,Dict{VertexMergedForm,Int}}()
    for (v, x) in enumerate(firsts)
        out.expanded[v] && (get!(Dict{VertexMergedForm,Int}, byform, length(x.vertices))[x] = v)
    end
    maker(x) = _firstmaker(x, get(byform, length(x.vertices) + 1, Dict{VertexMergedForm,Int}()))
    merges = zeros(UInt16, length(firsts))
    parents = _firstparents((; expanded=out.expanded, network.firstparent))
    for v in 2:length(firsts)
        p, merges[v] = maker(firsts[v])
        p == parents[v] || error("system $v: its first parent is $(parents[v]), but its form is made from $p's")
    end
    c = (; nseed=Int8(nseed), merges, network..., expanded=BitVector(out.expanded), nstructures=_narrow(out.nstructures),
         nvariants=_narrowsize(out.nvariants))
    all(_verdict.(out.nvariants) .=== out.verdicts) || error("a verdict does not follow from its number of variants")
    lp = out.lpoutcomes
    all(x -> x in (-2, 0, 1), lp) || error("a system's LP outcome is $(first(filter(x -> !(x in (-2, 0, 1)), lp)))")
    if any(!=(-2), lp)
        c = (; c..., lpanomalies=Int32.(findall(==(1), lp)))
        any(==(-2), lp) && (c = (; c..., lpknown=Int32.(findall(!=(-2), lp))))
    end
    any(>(0), out.maxsizes) && (c = (; c..., maxsizes=_narrowsize(out.maxsizes)))
    f = out.failed
    made = [x == seedform ? (0, 0x0000) : maker(x) for x in f.vmfs]
    for (r, (p, _)) in enumerate(made)
        p == 0 && f.vmfs[r] != seedform && error("failed record $r: no expanded system's form makes its own")
    end
    reasons = Int8.(Integer.(f.reasons))
    c = (; c..., failedparents=Int32.(first.(made)), failedmerges=last.(made), failedreasons=reasons,
         failednstructures=_narrow(_sparse(f.nstructures, _hasnstructures.(reasons), 0)))
    haslp = _haslpoutcome.(reasons)
    all(i -> haslp[i] ? f.lpoutcomes[i] in (0, 1) : f.lpoutcomes[i] == -1, eachindex(haslp)) ||
        error("a failed record's LP outcome does not fit its reason")
    c = (; c..., failedlpanomalies=Int32.(findall(==(1), f.lpoutcomes)))
    any(>(0), f.maxsizes) &&
        (c = (; c..., failedmaxsizes=_narrowsize(_sparse(f.maxsizes, _hasnstructures.(reasons), 0))))
    hasproperty(f, :sources) && any(>(0), f.sources) && (c = (; c..., failedsources=UInt8.(f.sources)))
    return c
end

# Which failed records, by their `FailReason` as an integer, have a number of structures, those of a
# `Bounded` group, and an LP outcome, those an LP found undesignable; see `compact_output`.
_hasnstructures(reason) = reason == Integer(FailUndesignable) || reason == Integer(FailFreeFail)
_haslpoutcome(reason) = reason == Integer(FailUndesignable)

# The entries `x` of the records `has` marks, every other being `none`, and back, to an entry for every
# record, `none` for those without one.
function _sparse(x, has, none)
    all(==(none), x[.!has]) || error("a record without an entry has one")
    return x[has]
end
function _unsparse(x, has, none)
    length(x) == count(has) || error("$(length(x)) entries for $(count(has)) records with one")
    full = fill(convert(eltype(x), none), length(has))
    full[has] = x
    return full
end

"""
    stored_failed(c; vmfs=stored_forms(c).failed)

Return the failed records of `c`, a search's `compact_output`, as its output's `failed`: a named tuple of
their first forms, `vmfs`, `reasons`, `nstructures` and `maxsizes`, 0 for those of a group not `Bounded`
or not known, `lpoutcomes`, -1 for those without an LP, and `sources`, 0 for those not lifted. The forms can be passed if decoded already.
"""
function stored_failed(c; vmfs=nothing)
    reasons = c.failedreasons
    lpoutcomes = Int8[h ? 0 : -1 for h in _haslpoutcome.(reasons)]
    lpoutcomes[c.failedlpanomalies] .= 1
    bounded = _hasnstructures.(reasons)
    return (; vmfs=isnothing(vmfs) ? stored_forms(c).failed : vmfs, reasons=FailReason.(reasons),
            nstructures=Int.(_unsparse(c.failednstructures, bounded, 0)),
            maxsizes=hasproperty(c, :failedmaxsizes) ? Int.(_unsparse(c.failedmaxsizes, bounded, 0)) : zeros(Int, length(reasons)),
            lpoutcomes, sources=hasproperty(c, :failedsources) ? c.failedsources : zeros(UInt8, length(reasons)))
end

"""
    stored_forms(c)

Return the first form of each system of `c`, a search's `compact_output`, and of each of its failed
records, as a named tuple of `systems` and `failed`.
"""
function stored_forms(c)
    n = nsites(UnitSquare)
    seedform = VertexMergedForm([[(a, 0)] for a in 1:c.nseed], n)
    systems = Vector{VertexMergedForm}(undef, length(c.merges))
    systems[1] = seedform
    for (v, p) in enumerate(_firstparents(c))
        v == 1 && continue
        0 < p < v || error("system $v has first parent $p")
        systems[v] = merge_vertices(systems[p], _unpackmerge(c.merges[v])...)
    end
    failed = [p == 0 ? seedform : merge_vertices(systems[p], _unpackmerge(m)...)
              for (p, m) in zip(c.failedparents, c.failedmerges)]
    return (; systems, failed)
end

# The verdicts of the systems of a compact output, and their LP outcomes, -2 where not known, see
# `compact_output`.
stored_verdicts(c) = _verdict.(c.nvariants)
function stored_lpoutcomes(c)
    hasproperty(c, :lpanomalies) || return fill(Int8(-2), length(c.expanded))
    lp = fill(Int8(hasproperty(c, :lpknown) ? -2 : 0), length(c.expanded))
    hasproperty(c, :lpknown) && (lp[c.lpknown] .= 0)
    lp[c.lpanomalies] .= 1
    return lp
end

"""
    expand_output(c, targets; params=nothing)

Return the search's output, as `create_designs_target_vmf` returns it, from `c`, its `compact_output`, the
search having been for `targets`, with `params`, the file's for it, if given, so that it can be extended.
Each system is rebuilt from its first form by `rules_from_vmf`, so its species are numbered as the search
numbered them, though its bond colors may be numbered otherwise. Sizes not kept come back as 0.
"""
function expand_output(c, targets; params=nothing)
    seed = fully_addressable_designs(targets, UnitSquare)
    symmetries = target_symmetries(seed, fully_addressable_layouts(targets))
    forms = stored_forms(c)
    firsts = forms.systems
    network = SimpleDiGraph(length(firsts))
    foreach(e -> add_edge!(network, e...), stored_edges(c))
    out = (; systems=[rules_from_vmf(seed, v) for v in firsts], network, vmfs=[orbit(v, symmetries) for v in firsts],
           verdicts=stored_verdicts(c), nstructures=Int.(c.nstructures), expanded=Vector{Bool}(c.expanded),
           nvariants=Int.(c.nvariants), lpoutcomes=stored_lpoutcomes(c),
           maxsizes=hasproperty(c, :maxsizes) ? Int.(c.maxsizes) : zeros(Int, length(firsts)),
           failed=stored_failed(c; vmfs=forms.failed))
    isnothing(params) || (out = (; out..., params))
    return out
end

# A form as a column of integers, one per species in the order its vertices hold them: the species, its
# rotation times 64, and 1024 if it is the first of its vertex. And back.
function _packform(v::VertexMergedForm)
    col = UInt16[]
    for vx in v.vertices, (t, e) in enumerate(vx)
        push!(col, UInt16(e.species - 1) | UInt16(e.rotation) << 6 | (t == 1 ? 0x0400 : 0x0000))
    end
    return col
end
function _unpackform(col, n)
    vertices = Vector{Vector{Crafts.SpeciesAtRotation}}()
    for x in col
        x & 0x0400 != 0 && push!(vertices, Crafts.SpeciesAtRotation[])
        push!(last(vertices), Crafts.SpeciesAtRotation((Int(x & 0x3f) + 1, Int(x >> 6 & 0x0f))))
    end
    return VertexMergedForm(vertices, n)
end

"""
    compact_warmstart(ws)

Return `ws`, the output of `warmstart_designs_target_vmf`, in a compact form for storage, as `compact_output`
does a search's, but for its starting systems, which have no parent to be made from by a merge:
- `nspecies`: the number of species of the targets, 0 if `ws` has no system,
- `startforms`: the first form of each starting system, a column each, see `_packform`,
- `start`, `floor`, `witness`, `cutoff`: as in `ws`, `start` a column per starting system, `witness` 0 for
  none,
- `parts`: the parts' targets and caps, as in `ws.params.warmstart`, which a run's saved `params`, its
  keywords, lack,
- `merges`, `firstparent`, `altchild`, `altparent`, `expanded`, `nvariants`, `nstructures`, `maxsizes`: as
  `compact_output` has them, the merge of a starting system 0, and its first parent,
- `lpanomalies`: the systems whose LP was an anomaly, every other having ended `OPTIMAL` but the starting
  systems, derived with none,
- the failed records, as `compact_output` has them.
`expand_warmstart` gives the output back. The `params` are saved apart.
"""
function compact_warmstart(ws)
    nstart = length(ws.start)
    firsts = first.(ws.vmfs)
    # No system at all when the starting level's cap left out every choice: 0 species stored.
    n, N = isempty(firsts) ? (0, 0) : (first(firsts).nsites, sum(length, first(firsts).vertices))
    N <= 64 && n <= 16 || throw(ArgumentError("merges are packed for at most 64 species of 16 sites"))
    network = _packparents(((Graphs.src(e), Graphs.dst(e)) for e in Graphs.edges(ws.network)), ws.expanded)
    parents = _firstparents((; expanded=ws.expanded, network.firstparent))
    all(==(0), parents[1:nstart]) && all(>(0), parents[nstart+1:end]) ||
        error("the starting systems are not the first $nstart, those without a parent")
    # A system's first form from its first parent's: `_firstmaker` among that parent alone, since a parent
    # need not be the expanded system of lowest node that one merge makes the form from, a merge it did not
    # try being one `merges=:cross` skips.
    merges = zeros(UInt16, length(firsts))
    for v in nstart+1:length(firsts)
        p = parents[v]
        q, merges[v] = _firstmaker(firsts[v], Dict(firsts[p] => p))
        q == p || error("system $v: its form is not made from its first parent $p's by a merge")
    end
    all(_verdict.(ws.nvariants) .=== ws.verdicts) || error("a verdict does not follow from its number of variants")
    lp = ws.lpoutcomes
    all(==(-1), lp[1:nstart]) && all(x -> x in (0, 1), lp[nstart+1:end]) ||
        error("LP outcomes other than -1 for the starting systems and 0 or 1 for the others")
    startforms = reduce(hcat, _packform.(firsts[1:nstart]); init=Matrix{UInt16}(undef, N, 0))
    start = Int16.(reduce(hcat, ws.start; init=Matrix{Int}(undef, length(ws.params.warmstart.parts), 0)))
    c = (; nspecies=Int8(N), startforms, start, floor=Int8(ws.floor), witness=Int32(something(ws.witness, 0)),
         cutoff=ws.cutoff, parts=ws.params.warmstart.parts,
         merges, network..., expanded=BitVector(ws.expanded), nstructures=_narrow(ws.nstructures),
         nvariants=_narrowsize(ws.nvariants), lpanomalies=Int32.(findall(==(1), lp)))
    any(>(0), ws.maxsizes) && (c = (; c..., maxsizes=_narrowsize(ws.maxsizes)))
    # The failed records as `compact_output` stores them: none is of the starting level, so each is made by
    # a merge from an expanded system, any that does making its form.
    byform = Dict{Int,Dict{VertexMergedForm,Int}}()
    for (v, x) in enumerate(firsts)
        ws.expanded[v] && (get!(Dict{VertexMergedForm,Int}, byform, length(x.vertices))[x] = v)
    end
    f = ws.failed
    made = [_firstmaker(x, get(byform, length(x.vertices) + 1, Dict{VertexMergedForm,Int}())) for x in f.vmfs]
    any(m -> first(m) == 0, made) && error("a failed record's form is made by no expanded system's")
    reasons = Int8.(Integer.(f.reasons))
    haslp = _haslpoutcome.(reasons)
    all(i -> haslp[i] ? f.lpoutcomes[i] in (0, 1) : f.lpoutcomes[i] == -1, eachindex(haslp)) ||
        error("a failed record's LP outcome does not fit its reason")
    c = (; c..., failedparents=Int32.(first.(made)), failedmerges=last.(made), failedreasons=reasons,
         failednstructures=_narrow(_sparse(f.nstructures, _hasnstructures.(reasons), 0)),
         failedlpanomalies=Int32.(findall(==(1), f.lpoutcomes)))
    any(>(0), f.maxsizes) &&
        (c = (; c..., failedmaxsizes=_narrowsize(_sparse(f.maxsizes, _hasnstructures.(reasons), 0))))
    return c
end

"""
    expand_warmstart(c, targets; params=nothing)

Return the output of `warmstart_designs_target_vmf` from `c`, its `compact_warmstart`, the search having
been for `targets`, with `params`, if given, as `expand_output` does a search's. It can be the `prior` of a
full search of `targets`. `params` lacking the parts, as a run saves them, the keywords alone, get the
`floor` and `parts` stored in `c`.
"""
function expand_warmstart(c, targets; params=nothing)
    seed = fully_addressable_designs(targets, UnitSquare)
    c.nspecies in (0, nspecies(seed)) || throw(ArgumentError("$(c.nspecies) species stored, the targets have $(nspecies(seed))"))
    n = nsites(UnitSquare)
    symmetries = target_symmetries(seed, fully_addressable_layouts(targets))
    nstart = size(c.startforms, 2)
    firsts = Vector{VertexMergedForm}(undef, length(c.merges))
    for (v, p) in enumerate(_firstparents(c))
        if v <= nstart
            firsts[v] = _unpackform(view(c.startforms, :, v), n)
        else
            0 < p < v || error("system $v has first parent $p")
            firsts[v] = merge_vertices(firsts[p], _unpackmerge(c.merges[v])...)
        end
    end
    failedforms = [merge_vertices(firsts[p], _unpackmerge(m)...) for (p, m) in zip(c.failedparents, c.failedmerges)]
    network = SimpleDiGraph(length(firsts))
    foreach(e -> add_edge!(network, e...), stored_edges(c))
    lp = [Int8(v <= nstart ? -1 : 0) for v in eachindex(firsts)]
    lp[c.lpanomalies] .= 1
    out = (; systems=[rules_from_vmf(seed, v) for v in firsts], network, vmfs=[orbit(v, symmetries) for v in firsts],
           verdicts=stored_verdicts(c), nstructures=Int.(c.nstructures), expanded=Vector{Bool}(c.expanded),
           nvariants=Int.(c.nvariants), lpoutcomes=lp,
           maxsizes=hasproperty(c, :maxsizes) ? Int.(c.maxsizes) : zeros(Int, length(firsts)),
           failed=stored_failed(c; vmfs=failedforms))
    if !isnothing(params)
        if hasproperty(params, :warmstart) && !hasproperty(params.warmstart, :parts) && hasproperty(c, :parts)
            params = (; params..., warmstart=(; params.warmstart..., floor=Int(c.floor), parts=c.parts))
        end
        out = (; out..., params)
    end
    return (; out..., start=[Int.(x) for x in eachcol(c.start)], floor=Int(c.floor),
            witness=c.witness == 0 ? nothing : Int(c.witness), cutoff=hasproperty(c, :cutoff) && c.cutoff)
end

"""
    carry_search(out, sources, targets; flip)

Return the output `create_designs_target_vmf` would give for `targets` from `out`, its output for
`sources`: the same targets in some order and turned some way, or, with `flip`, their mirror images. The
tree is the same, its rule sets those of `out` relabeled, or mirrored with `flip`, and so are the forms of
its `failed` records.

Each form is carried along the symmetry taking the sources onto the targets, a `TargetSymmetry` from the
seed species of `sources` to those of `targets`, found as `target_symmetries` finds those of one set of
targets, and each system is rebuilt from the first of its forms, so that it is numbered as that form
says. The network, verdicts, counts of structures and expansions carry over as they are, since neither
relabeling nor mirroring changes them. Every species must be a `UnitSquare`.
"""
function carry_search(out, sources::AbstractVector{<:Polyform}, targets::AbstractVector{<:Polyform}; flip::Bool)
    n = nsites(UnitSquare)
    sourcelayouts = fully_addressable_layouts(sources)
    seed = fully_addressable_designs(targets, UnitSquare)
    layouts = fully_addressable_layouts(targets)
    seedform = VertexMergedForm(nspecies(seed), species(seed, 1))
    seedtargets = [implied_structure(seed, seedform, l) for l in layouts]

    # Each source, mirrored with `flip`, onto a distinct target, as in `target_symmetries`.
    choices = [[(t, m) for (t, p) in enumerate(seedtargets) for m in _layoutmatches(p, flip ? _mirrored_layout(l, n) : l, n)]
               for l in sourcelayouts]
    combo = findfirst(c -> allunique(first.(c)), collect(Iterators.product(choices...)))
    isnothing(combo) && throw(ArgumentError("the targets are not the sources$(flip ? "' mirror images" : "")"))
    perm, turn = zeros(Int, nspecies(seed)), zeros(Int, nspecies(seed))
    for (l, (_, m)) in zip(sourcelayouts, collect(Iterators.product(choices...))[combo]), (a, (s, r)) in enumerate(m)
        perm[l.species[a]], turn[l.species[a]] = s, r
    end
    g = TargetSymmetry(perm, turn, flip)

    vmfs = [[apply_symmetry(g, v) for v in forms] for forms in out.vmfs]
    systems = [rules_from_vmf(seed, first(forms)) for forms in vmfs]
    f = out.failed
    failed = (vmfs=[apply_symmetry(g, v) for v in f.vmfs], reasons=copy(f.reasons), nstructures=copy(f.nstructures),
              maxsizes=copy(f.maxsizes), lpoutcomes=copy(f.lpoutcomes))
    # Merged into `out`, so the fields keep its order and the result its type, as code compiled for it expects.
    return merge(out, (; systems, network=copy(out.network), vmfs, verdicts=copy(out.verdicts),
                       nstructures=copy(out.nstructures), maxsizes=copy(out.maxsizes), expanded=copy(out.expanded),
                       nvariants=copy(out.nvariants), lpoutcomes=copy(out.lpoutcomes), failed))
end

# A search's per-level counts as a matrix, rows in the order of `LEVEL_KEYS`, a count it lacks 0.
level_matrix(levels) = Float64[get(lv, key, 0) for key in LEVEL_KEYS, lv in levels]

"""
    level_stats(saved, key)

Return the counts and times of each level of the search for target `key` from `saved`, its class's file
as `load_class` reads it, as a named tuple of vectors, one entry per level, most species first, named as
`LEVEL_KEYS`; for a target linked to its mirror image, those of that image, which are the same.
"""
function level_stats(saved, key)
    key = get(saved["mirrors"], key, key)
    M = saved["levels"][key]
    return NamedTuple{Tuple(Symbol.(saved["levelkeys"]))}(Tuple(M[i, :] for i in axes(M, 1)))
end

"""
    load_classfile(path)

Return the class file at `path` as a `Dict` of the names of `DATA_NAMES`, `runs` and `levelkeys`, empty
for a class not begun.
"""
function load_classfile(path)
    saved = isfile(path) ? load(path) : Dict{String,Any}()
    data = Dict{String,Any}(name => get(saved, name, Dict{Any,Any}()) for name in DATA_NAMES)
    data["levelkeys"] = get(saved, "levelkeys", string.(LEVEL_KEYS))
    data["runs"] = get(saved, "runs", Dict{String,Any}[])
    return data
end

"""
    search_result(saved, key, targetsof)

Return the output of the search for target `key` from `saved`, a class file as `load_classfile` reads it,
as `create_designs_target_vmf` returns it, with its `params`, so that it can be extended:
`expand_output` of the search saved, or, for a target linked to its mirror image, that image's output
carried onto it, see `carry_search`. `targetsof(key)` gives a key's targets. `nothing` if not searched yet.
"""
function search_result(saved, key, targetsof)
    source = get(saved["mirrors"], key, key)
    haskey(saved["results"], source) || return nothing
    out = expand_output(saved["results"][source], targetsof(source); params=saved["params"][source])
    source == key && return out
    return carry_search(out, targetsof(source), targetsof(key); flip=true)
end

"""
    search_hull(saved, key, targetsof, i)

Return the designable hull of system `i` of the search for `key` from `saved`, as `search_result` reads
it, rebuilt by enumerating the system's rules again under its search's caps: a named tuple of `rules`, the
`structures` they allow, the positions of the `targets` among them, the `hull`, and the `variants`, the
hull's structures besides the targets, which the search only counts, as `nvariants`.
"""
function search_hull(saved, key, targetsof, i)
    out = search_result(saved, key, targetsof)
    rules = out.systems[i]
    status, _, strs = enumerate_bounded(rules; out.params.maxsize, out.params.maxpolys)
    status == Bounded || error("system $i of $key enumerated as $status this time")
    n = nsites(UnitSquare)
    place = Crafts.placements(first(out.vmfs[i]))
    targets = [_findone(implied_structure(rules, place, n, l), strs) for l in fully_addressable_layouts(targetsof(key))]
    hull = first(hull_lp(_compositionmatrix(strs), targets))
    variants = setdiff(hull, targets)
    length(variants) == out.nvariants[i] ||
        @error "system $i of $key: $(length(variants)) variants in the hull now, $(out.nvariants[i]) in the search"
    return (; rules, structures=strs, targets, hull, variants)
end
