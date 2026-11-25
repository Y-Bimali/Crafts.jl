### Search for rule sets under which the targets stay designable, tracking each rule set as the
### `VertexMergedForm` of the merges that made it from the fully addressable seed, and judging it by
### where the structures that form implies for the targets lie on its designability Hasse diagram.
###
### Variant of the search in ../lib/designabletargettree.jl, whose helpers it shares, so include only
### this file. Needs Convex, Clarabel and HiGHS, as the scripts environment has them: run with
### `julia --project=scripts` from Crafts.jl.
###
### Vocabulary:
### - The exact targets of a form are the structures it implies for the targets, see `implied_structure`.
### - A variant is a structure with the shape of a target but not the same structure: other species,
###   or the same species placed or turned otherwise.
### - The designable hull of a set of structures is the smallest designable set containing it, see
###   `designable_hull`.
### - `variant_designability` labels a form `Exact` if the hull of its exact targets is just them,
###   `WithVariants` if it holds variants besides and nothing else, and `Undesignable` otherwise. Only
###   `Undesignable` carries over to every merge of the form, so only it prunes.
###
### Isomorphs. Two forms whose rules agree up to relabeling and rotating species allow the same
### structures. They are true isomorphs when a symmetry of the targets takes one form to the other, see
### `target_symmetries`: their exact targets then correspond as well, so they get the same label, and
### they are one `TargetRecord`, found by the representative of their orbit. Forms with the same rules
### but no such symmetry are false isomorphs: separate records, which can get different labels, in one
### `IsomorphGroup`, which enumerates the structures once for all of them. A group whose rules are the
### mirror image of another's on the same level shares that group's bounded check, which is all a
### mirror image is used for.

include("../lib/designabletargettree.jl")

using Crafts: VertexMergedForm, VertexAtRotation, merge_vertices, isdescendable, get_map_from_perm, AncestorSet,
              hasancestor
using Crafts: TargetSymmetry, apply_symmetry, orbit

# ------ Variant designability

_compositionmatrix(strs) = permutedims(reduce(hcat, [Roly.composition(s) for s in strs]))

"""
    VariantVerdict

Label of a form's exact targets by their designable hull: `Exact` if the hull is the targets alone,
`WithVariants` if it holds variants of them besides and nothing else, `Undesignable` if it holds a
structure of another shape, in which case no designable set holds the targets and only structures of
their shapes. See `variant_designability`.

`Undesignable` here is not the `Undesignable` of the exact search in designabletargettree.jl, which
also counts `WithVariants` as undesignable and so prunes rule sets whose merges can be `Exact`.
"""
@enum VariantVerdict Undesignable WithVariants Exact

# Which structures of `strs` have the shape of one of `targets`.
function _variantmask(targets, strs)
    mask = falses(length(strs))
    for target in targets
        mask[find_shape(target, strs)] .= true
    end
    return mask
end

# A slack of the designable hull LP further than this from 0 and 1 is reported, see `_lp_anomaly`.
const SLACK_TOL = 1e-3

# The verdict for the exact targets `tidx`, rows of `M`, where `variants` marks the structures of a
# target's shape; how it was reached: `:lp`, or `:freefail` when a structure of another shape has the
# same composition as a target, and so lies on every face the target does; from the LP, its slacks and
# termination status, `nothing` for a free fail; and the structures of the hull besides the targets,
# empty for a free fail.
function _variant_verdict(M::AbstractMatrix{<:Integer}, tidx::AbstractVector{<:Integer}, variants::AbstractVector{Bool})
    targetrows = Set(M[t, :] for t in tidx)
    any(k -> !variants[k] && M[k, :] in targetrows, axes(M, 1)) && return Undesignable, :freefail, nothing, Int[]

    hull, slacks, status = hull_lp(M, tidx)
    extra = setdiff(hull, tidx)
    isempty(extra) && return Exact, :lp, (slacks, status), extra
    return (all(k -> variants[k], extra) ? WithVariants : Undesignable), :lp, (slacks, status), extra
end

# How an LP ended: `:optimal`, or, as the structures whose slacks are off 0 and 1, an anomaly: those off,
# or none if the status is any other than OPTIMAL. In exact arithmetic every slack is 0 or 1, see
# `designable_hull`, so an anomaly means a bug or a failed solve.
function _lp_anomaly(slacks, status)
    off = findall(x -> min(x, 1 - x) > SLACK_TOL, slacks)
    isempty(off) && status == Convex.MOI.OPTIMAL && return :optimal
    return off
end

const _REPORT_LOCK = ReentrantLock()

"""
    print_lp_anomaly(io::IO, a)

Print `a`, the report of an LP anomaly the search passes to `report`: a named tuple of the level's
number of `species`, the record's form `vmf` and `rules`, the `targets`, as positions in `structures`,
the structures its group's rules allow, in the order `enumerate_bounded` gives them, and in
`compositions`, their composition matrix, the solver's `status`, and `off`, the structures whose slacks
`slacks` are off 0 and 1. The rules are printed as the matrix `BindingRules` is made from, and each
target and structure off by its size and composition.
"""
function print_lp_anomaly(io::IO, a)
    println(io, "!!! LP anomaly at $(a.species) species: status $(a.status), ", length(a.off), " slacks off 0 and 1, ",
            "the largest $(round(maximum(x -> min(x, 1 - x), a.slacks; init=0.0); sigdigits=3)), of ", length(a.structures), " structures")
    println(io, "    targets at ", a.targets, "; slacks off: ", join(("$k => $(a.slacks[k])" for k in a.off), ", "))
    println(io, "    form: ", placements(a.vmf))
    println(io, "    rules: BindingRules(", repr(a.rules.intmat), ", …)")
    for (what, ks) in (("target", a.targets), ("off", a.off)), k in ks
        println(io, "    $what structure $k, slack $(a.slacks[k]), $(nparticles(a.structures[k])) particles, ",
                "composition ", a.compositions[k, :])
    end
    flush(io)
end

"""
    variant_designability(rules::BindingRules, vmf::VertexMergedForm, targets, layouts; maxsize, maxpolys=10^7)

Return the `VariantVerdict` of the structures `vmf` implies for `targets` under `rules`, the rule set
`vmf` makes from `fully_addressable_designs(targets, …)`, `layouts` being `fully_addressable_layouts(targets)`.

Enumerates the structures of `rules` itself, so it stands alone, for checking a system the search
returned. Throws unless the enumeration closes under `maxsize` and `maxpolys`.
"""
function variant_designability(rules::BindingRules, vmf::VertexMergedForm, targets, layouts; maxsize, maxpolys=10^7)
    status, _, strs = enumerate_bounded(rules; maxsize, maxpolys)
    status == Bounded || throw(ArgumentError("the structures of the rules do not close under maxsize: $status"))
    tidx = [_findone(implied_structure(rules, vmf, l), strs) for l in layouts]
    return first(_variant_verdict(_compositionmatrix(strs), tidx, _variantmask(targets, strs)))
end

function _findone(p, strs)
    idxs = find_structure(p, strs)
    length(idxs) == 1 || error("an exact target should be one structure of the rules, found $(length(idxs))")
    return only(idxs)
end

# ------ Symmetries of the targets

# `layout` with every site reflected as `reflect_polyform` reflects one, the layout of the mirror image.
function _mirrored_layout(layout, n::Integer)
    bonds = map(layout.bonds) do row
        row = copy(row)
        row[2], row[4] = mod1(2 - row[2], n), mod1(2 - row[4], n)
        return row
    end
    return (species=layout.species, bonds=bonds)
end

"""
    target_symmetries(seed::BindingRules, layouts)

Return every `TargetSymmetry` of the targets of `layouts`, the identity first, `seed` being their
`fully_addressable_designs` and `layouts` their `fully_addressable_layouts`.

A symmetry sends each target onto a target of the same shape, the same one or an identical one, all
of them turned independently or, for a flip, all mirrored together, since mirroring the rules mirrors
every structure at once. Each way one target lies in another, as `_layoutmatches` finds them in the
targets built from the seed, gives that target's part, and a symmetry is a choice of one for each
target sending no two onto the same one.
"""
function target_symmetries(seed::BindingRules, layouts)
    n = nsites(species(seed, 1))
    N = nspecies(seed)
    seedform = VertexMergedForm(N, species(seed, 1))
    seedtargets = [implied_structure(seed, seedform, l) for l in layouts]

    symmetries = TargetSymmetry[]
    for flip in (false, true)
        choices = map(layouts) do l
            lay = flip ? _mirrored_layout(l, n) : l
            [(t′, m) for (t′, p) in enumerate(seedtargets) for m in _layoutmatches(p, lay, n)]
        end
        for combo in Iterators.product(choices...)
            allunique(first.(combo)) || continue
            perm, turn = zeros(Int, N), zeros(Int, N)
            for (l, (_, m)) in zip(layouts, combo), (a, (s, r)) in enumerate(m)
                perm[l.species[a]], turn[l.species[a]] = s, r
            end
            push!(symmetries, TargetSymmetry(perm, turn, flip))
        end
    end

    id = findfirst(g -> !g.flip && g.perm == 1:N && all(iszero, g.turn), symmetries)
    isnothing(id) && error("the targets did not match themselves")
    return [symmetries[id]; symmetries[setdiff(eachindex(symmetries), id)]]
end

"""
    rules_from_vmf(seed::BindingRules, vmf::VertexMergedForm)

Return the rule set the merges of `vmf` make from `seed`, numbered as `vmf` says, for the other forms of
an orbit, which describe their system's rules only up to relabeling.
"""
function rules_from_vmf(seed::BindingRules, vmf::VertexMergedForm)
    form, rules = VertexMergedForm(nspecies(seed), species(seed, 1)), seed
    form.nsites == vmf.nsites || throw(ArgumentError("the form and the seed have different numbers of sites"))
    while form != vmf
        step = findfirst(_merges(length(form.vertices), vmf.nsites; enable_rotations=true)) do (i, j, Δψ)
            next = merge_vertices(form, i, j, Δψ)
            return next == vmf || isdescendable(vmf, next)
        end
        isnothing(step) && throw(ArgumentError("the form cannot be reached from the seed"))
        i, j, Δψ = _merges(length(form.vertices), vmf.nsites; enable_rotations=true)[step]
        form, rules = merge_vertices(form, i, j, Δψ), merge_species(rules, i, j, Δψ)
    end
    return rules
end

# ------ Records

"""
    IsomorphGroup

The records of one level whose rules have one canonical graph, which allow the same structures, so
that the bounded check and the enumeration are done once for all of them.

- `rules`, `vmf`, `perm`: the rules of the group's first record, its form and the `canonize!`
  permutation of its graph. Every record's exact targets are carried into this numbering.
- `mirror`: the group on the level whose graph is the mirror of this one, 0 if none, sharing the result
  of the bounded check.
- `status`, `nstructures`: from `enumerate_bounded`, the count 0 unless `Bounded`.
- `maxsize`: the number of particles of the largest structure its rules allow, 0 unless `Bounded`, or if
  taken from a prior search that did not keep it.
- `records`: positions of its records in the level's.
"""
mutable struct IsomorphGroup{R<:BindingRules}
    rules::R
    vmf::VertexMergedForm
    perm::Vector{Cint}
    mirror::Int
    status::BoundedStatus
    nstructures::Int
    maxsize::Int
    records::Vector{Int}
end

"""
    TargetRecord

One orbit of forms under the symmetries of the targets, the true isomorphs of one design.

- `vmf`, `rules`, `perm`: the first form of the orbit met, its rules, which are merged to make the
  children, and the `canonize!` permutation of their graph.
- `rep`: the representative of the orbit, the smallest form in it, under which the level finds it.
- `group`: position of its `IsomorphGroup` in the level's.
- `parents`: positions among the level's parents of every parent that generated it, in order.
- `verdict`: from `variant_designability`, `nothing` unless its group is `Bounded`.
- `kept`: whether greed kept it, so that it is expanded.
- `node`: its vertex in the output network, 0 if not output.
- `nvariants`: the number of structures in the designable hull of its targets besides them, from the
  LP, -1 if there was none, its group not `Bounded` or its verdict a free fail.
- `lp`: how its LP ended, see `_lp_outcome`, -1 if there was none, -2 if there was one whose ending a
  prior search did not keep.
"""
mutable struct TargetRecord{R<:BindingRules}
    vmf::VertexMergedForm
    rules::R
    perm::Vector{Cint}
    rep::VertexMergedForm
    group::Int
    parents::Vector{Int}
    verdict::Union{VariantVerdict,Nothing}
    kept::Bool
    node::Int
    nvariants::Int
    lp::Int8
end

# How a record's LP ended, as `TargetRecord` keeps it: 0 `OPTIMAL` with clean slacks, 1 an anomaly, see
# `_lp_anomaly`; -1 for no LP, and -2 for an LP whose ending is not known, as for the systems of outputs
# made before LP outcomes were kept.
_lp_outcome(off) = off == :optimal ? Int8(0) : Int8(1)

"""
    FailReason

Why a record of the search is not valid, as its output's `failed` keeps it: its group's `BoundedStatus`,
`FailUnbounded`, `FailTooLarge` or `FailTooManyStructures`, or, for a bounded group, its verdict
`Undesignable`, from the LP, `FailUndesignable`, or from a free fail, `FailFreeFail`, see
`_variant_verdict`. All but `FailTooManyStructures` carry over to every merge, so prune.
"""
@enum FailReason FailUnbounded FailTooLarge FailTooManyStructures FailUndesignable FailFreeFail

"""
    SearchLevel

The groups and records of one level, a level being every rule set with the same number of species,
with `bygraph` finding a group by canonical graph, `byrep` a record by the representative of its
orbit, and `pruned` the representatives found to descend from a rejected form.
"""
struct SearchLevel{R<:BindingRules,G}
    bygraph::Dict{G,Int}
    byrep::Dict{VertexMergedForm,Int}
    groups::Vector{IsomorphGroup{R}}
    records::Vector{TargetRecord{R}}
    pruned::Set{VertexMergedForm}
end
SearchLevel{R,G}() where {R,G} =
    SearchLevel{R,G}(Dict{G,Int}(), Dict{VertexMergedForm,Int}(), IsomorphGroup{R}[], TargetRecord{R}[],
                     Set{VertexMergedForm}())

# File a new record for the orbit of `vmf`, whose rules `rules` were canonized into `(g, mirror, perm)`,
# under the group of `g`, creating it if there is none and pairing it with the group of its mirror image
# if the level has one. Returns the record's position.
function _add_record!(level::SearchLevel{R}, vmf, rep, rules::R, (g, mirror, perm)) where {R}
    gi = get(level.bygraph, g, 0)
    if gi == 0
        push!(level.groups, IsomorphGroup{R}(rules, vmf, perm, 0, Unevaluated, 0, 0, Int[]))
        gi = length(level.groups)
        level.bygraph[g] = gi
        if mirror != g
            mi = get(level.bygraph, mirror, 0)
            mi == 0 || (level.groups[gi].mirror = mi; level.groups[mi].mirror = gi)
        end
    end
    push!(level.records, TargetRecord{R}(vmf, rules, perm, rep, gi, Int[], nothing, false, 0, -1, -1))
    k = length(level.records)
    push!(level.groups[gi].records, k)
    level.byrep[rep] = k
    return k
end

# Give record `k`, just filed, the outcome a prior search found for its orbit, as `_prior_outcomes` makes
# them, so that it needs no evaluation: its verdict, variants and LP, and its group's status, number of
# structures and largest structure, which every record of a group shares, so that a group's first such
# record sets them.
function _take_prior!(level::SearchLevel, k, o)
    r = level.records[k]
    r.verdict, r.nvariants, r.lp = o.verdict, o.nvariants, o.lp
    grp = level.groups[r.group]
    if grp.status == Unevaluated
        grp.status, grp.nstructures, grp.maxsize = o.status, o.nstructures, o.maxsize
    elseif (grp.status, grp.nstructures, grp.maxsize) != (o.status, o.nstructures, o.maxsize)
        error("records of one group came from the prior search as $((grp.status, grp.nstructures, grp.maxsize)) " *
              "and $((o.status, o.nstructures, o.maxsize))")
    end
    return k
end

_status(level::SearchLevel, k) = level.groups[level.records[k].group].status
_nstructures(level::SearchLevel, k) = level.groups[level.records[k].group].nstructures
_maxsize(level::SearchLevel, k) = level.groups[level.records[k].group].maxsize
_isvalid(level::SearchLevel, k) = _status(level, k) == Bounded && level.records[k].verdict in (Exact, WithVariants)

# ------ Evaluation

# The exact targets of record `r`, as positions in `strs`, the structures of its group's rules: the
# record's form is carried into the group's numbering by the map between the two rule sets' canonical
# labelings. Any isomorphism does, since the targets go along with it.
function _targetindices(r::TargetRecord, grp::IsomorphGroup, strs, layouts, n::Integer)
    place = placements(r.vmf)
    if r.vmf != grp.vmf
        # Vertex `x` of the record is vertex `y` of the group at rotation `z`, so seed site `q`, site
        # `q - r` of `x`, is site `q - r - z` of `y`.
        vmap = get_map_from_perm(grp.vmf, r.vmf, grp.perm, r.perm)
        place = [VertexAtRotation((vmap[e.vertex].vertex, mod(e.rotation + vmap[e.vertex].rotation, n))) for e in place]
    end
    return [_findone(implied_structure(grp.rules, place, n, l), strs) for l in layouts]
end

# Evaluate the group at `i`, and its mirror group at `j` unless 0: the bounded check once for both, then,
# if bounded, each group's own enumeration and the verdict of each of its records. Returns the numbers of
# enumerations, LPs and free fails, the seconds spent enumerating, `isbounded` included, and on the
# verdicts, mostly the designable hull LPs, the number of LP anomalies, and whether anything was run.
#
# A unit whose outcomes all came from a prior search, see `_take_prior!`, is not evaluated but counted as
# its evaluation would have counted it: its groups share their status, which then needs no evaluation
# unless `Bounded` and some record still lacks its verdict.
function _evaluate_unit!(level::SearchLevel, i::Integer, j::Integer; targets, layouts, n, maxsize, maxpolys,
                         isbounded_check, report)
    gs = j == 0 ? (i,) : (i, j)
    known = findfirst(g -> level.groups[g].status != Unevaluated, gs)
    if !isnothing(known)
        status = level.groups[gs[known]].status
        rs = [level.records[k] for g in gs for k in level.groups[g].records]
        if status != Bounded || all(r -> !isnothing(r.verdict), rs)
            foreach(g -> level.groups[g].status = status, gs)
            status == Bounded || return 1, 0, 0, 0.0, 0.0, 0, false
            return length(gs), count(r -> r.lp != -1, rs), count(r -> r.lp == -1, rs), 0.0, 0.0,
                   count(r -> r.lp == 1, rs), false
        end
    end
    tenum = @elapsed status, _, strs = enumerate_bounded(level.groups[i].rules; maxsize, maxpolys, isbounded_check)
    level.groups[i].status = status
    j == 0 || (level.groups[j].status = status)
    nenum, nlp, nfree, thull, nbad = 1, 0, 0, 0.0, 0
    status == Bounded || return nenum, nlp, nfree, tenum, thull, nbad, true

    for gi in (i, j)
        gi == 0 && continue
        grp = level.groups[gi]
        if gi == j
            # A mirror image allows the mirror images of the same structures, so this closes too.
            tenum += @elapsed mstatus, _, strs = enumerate_bounded(grp.rules; maxsize, maxpolys, isbounded_check=false)
            mstatus == Bounded || error("a mirror image of a bounded rule set came out $mstatus")
            nenum += 1
        end
        grp.nstructures = length(strs)
        grp.maxsize = nparticles(last(strs))
        thull += @elapsed begin
            M = _compositionmatrix(strs)
            variants = _variantmask(targets, strs)
            for k in grp.records
                r = level.records[k]
                tidx = _targetindices(r, grp, strs, layouts, n)
                r.verdict, how, lp, extra = _variant_verdict(M, tidx, variants)
                how == :lp ? (nlp += 1) : (nfree += 1)
                how == :lp && (r.nvariants = length(extra))
                r.lp = -1
                isnothing(lp) && continue
                off = _lp_anomaly(lp...)
                r.lp = _lp_outcome(off)
                off == :optimal && continue
                nbad += 1
                a = (; species=length(r.vmf.vertices), r.vmf, r.rules, targets=tidx, structures=strs, compositions=M,
                     slacks=lp[1], status=lp[2], off)
                isnothing(report) ? lock(() -> print_lp_anomaly(stderr, a), _REPORT_LOCK) : report(a)
            end
        end
    end
    return nenum, nlp, nfree, tenum, thull, nbad, true
end

# Evaluate every group of the level, a mirror pair as one unit, threaded. Returns the summed counts and
# times, and, as `run`, the counts of the enumerations and LPs of the units actually evaluated, which fall
# short of the others for outcomes taken from a prior search. The times are summed over the units, so over
# the threads that ran them: thread time, which can exceed the wall time of the evaluation, the share of
# each the part to compare.
function _evaluate_level!(level::SearchLevel; kwargs...)
    units = [(i, g.mirror) for (i, g) in enumerate(level.groups) if g.mirror == 0 || i < g.mirror]
    results = Vector{Tuple{Int,Int,Int,Float64,Float64,Int,Bool}}(undef, length(units))
    # :greedy hands out one unit at a time, so the slow ones do not pile up on one thread.
    @threads :greedy for u in eachindex(units)
        results[u] = _evaluate_unit!(level, units[u]...; kwargs...)
    end
    total(k) = sum(r -> r[k], results; init=zero(fieldtype(eltype(results), k)))
    ran(k) = sum(r -> last(r) ? r[k] : 0, results; init=0)
    counts = (enumerations=total(1), lps=total(2), freefails=total(3), mirrorpairs=count(u -> last(u) != 0, units),
              time_enumerating=total(4), time_hull=total(5), lpanomalies=total(6))
    return counts, (enumerations_run=ran(1), lps_run=ran(2))
end

# Add to `pruned` one form of each record rejected for a reason its merges inherit. One form is enough:
# a form descends from some form of the orbit exactly when one of its own images descends from that one.
function _prune!(pruned::AncestorSet, level::SearchLevel)
    for (k, r) in enumerate(level.records)
        (_inherited(_status(level, k)) || r.verdict == Undesignable) && push!(pruned, r.vmf)
    end
    return pruned
end

# Why record `k`, not valid, failed, see `FailReason`.
function _failreason(level::SearchLevel, k)
    status = _status(level, k)
    status == Unbounded && return FailUnbounded
    status == TooLarge && return FailTooLarge
    status == TooManyStructures && return FailTooManyStructures
    status == Bounded && level.records[k].verdict == Undesignable ||
        error("record $k is not a failed one: $status, $(level.records[k].verdict)")
    return level.records[k].lp == -1 ? FailFreeFail : FailUndesignable
end

# Append to `failed`, the output's, every record of the level that is not valid, in order.
function _failed!(failed, level::SearchLevel)
    for (k, r) in enumerate(level.records)
        _isvalid(level, k) && continue
        push!(failed.vmfs, r.vmf)
        push!(failed.reasons, _failreason(level, k))
        push!(failed.nstructures, _nstructures(level, k))
        push!(failed.maxsizes, _maxsize(level, k))
        push!(failed.lpoutcomes, r.lp)
    end
    return failed
end

# ------ Greed and output

"""
    _select_children(level, children, greed, greedmode)

Return the positions of the records greed keeps, in the order they make up the next level's parents,
`children[p]` being the records parent `p` generated, in order. Records are ranked by the number of
structures their rules allow, fewest first, ties in order of creation.

- `:level` keeps the `greed` best valid records of the whole level.
- `:parent` keeps the `greed` best valid children of each parent, a record kept by several only once.
- `:legacy` goes through the parents in turn, each keeping its `greed` best valid children not already
  kept, and keeps that order. Unlike `_search_designs_target`, it does not also skip a child whose
  mirror image is kept, since the mirror image of a design is a different design here.
"""
function _select_children(level::SearchLevel, children, greed, greedmode::Symbol)
    rank(ks) = sort(ks; by=k -> (_nstructures(level, k), k))
    best(ks) = (ranked = rank(filter(k -> _isvalid(level, k), ks)); isnothing(greed) ? ranked : first(ranked, greed))

    greedmode == :level && return best(collect(eachindex(level.records)))
    greedmode == :parent && return rank(unique(reduce(vcat, [best(ks) for ks in children]; init=Int[])))
    kept, seen = Int[], Set{Int}()
    for ks in children, k in best(filter(k -> k ∉ seen, ks))
        push!(kept, k)
        push!(seen, k)
    end
    return kept
end

# Append the level's output: the `selected` records first, in order, so that the next level's parents
# are in node order, then every other valid one, ranked. Each is linked to every parent that generated it.
function _output!(out, level::SearchLevel, selected, parentnodes, symmetries)
    rest = filter(k -> _isvalid(level, k) && !level.records[k].kept, eachindex(level.records))
    for k in [selected; sort(rest; by=k -> (_nstructures(level, k), k))]
        r = level.records[k]
        push!(out.systems, r.rules)
        add_vertex!(out.network)
        r.node = nv(out.network)
        foreach(p -> add_edge!(out.network, parentnodes[p], r.node), r.parents)
        push!(out.vmfs, orbit(r.vmf, symmetries))
        push!(out.verdicts, r.verdict)
        push!(out.nstructures, _nstructures(level, k))
        push!(out.maxsizes, _maxsize(level, k))
        push!(out.expanded, r.kept)
        push!(out.nvariants, r.nvariants)
        push!(out.lpoutcomes, r.lp)
    end
    return out
end

# What a prior search found for each orbit, by its representative under `torep`: an outcome as
# `_take_prior!` takes it, for each of its systems and failed records whose outcome holds under the caps
# `maxsize` and `maxpolys` given those it was searched with, `priorcaps`. The enumeration runs depth first
# and only stops at the caps, so raising one replays it up to where the old caps stopped it: a `Bounded`
# group, whose enumeration finished under both, or an `Unbounded` one, which `isbounded` found, holds under
# any larger caps, a `TooLarge` one as long as `maxsize` is the same, and a `TooManyStructures` one as long
# as `maxpolys` is. Outputs made before failed records were kept give the systems alone, before LP
# outcomes were kept, LPs whose ending is not known, -2, which do not count as anomalies, and before the
# largest structures were kept, sizes not known, 0.
function _prior_outcomes(prior, torep; maxsize, maxpolys, priorcaps)
    outcomes = Dict{VertexMergedForm,NamedTuple}()
    lps = hasproperty(prior, :lpoutcomes) ? prior.lpoutcomes : fill(Int8(-2), length(prior.vmfs))
    sizes = hasproperty(prior, :maxsizes) ? prior.maxsizes : zeros(Int, length(prior.vmfs))
    for c in eachindex(prior.vmfs)
        outcomes[torep(first(prior.vmfs[c]))] = (status=Bounded, verdict=prior.verdicts[c],
            nstructures=prior.nstructures[c], maxsize=sizes[c], nvariants=prior.nvariants[c], lp=lps[c])
    end
    hasproperty(prior, :failed) || return outcomes
    f = prior.failed
    fsizes = hasproperty(f, :maxsizes) ? f.maxsizes : zeros(Int, length(f.vmfs))
    for c in eachindex(f.vmfs)
        reason = f.reasons[c]
        reason == FailTooLarge && maxsize != priorcaps.maxsize && continue
        reason == FailTooManyStructures && maxpolys != priorcaps.maxpolys && continue
        status = reason == FailUnbounded ? Unbounded : reason == FailTooLarge ? TooLarge :
                 reason == FailTooManyStructures ? TooManyStructures : Bounded
        outcomes[torep(f.vmfs[c])] = (; status, verdict=status == Bounded ? Undesignable : nothing,
            nstructures=f.nstructures[c], maxsize=fsizes[c], nvariants=-1, lp=f.lpoutcomes[c])
    end
    return outcomes
end

# ------ Search

"""
    _search_designs_target_vmf(seed::BindingRules, targets::AbstractVector{<:Polyform}; maxsize, maxpolys, greed, greedmode, enable_rotations, verbose, isbounded_check, prune=true, stats=nothing, levels=nothing, report=nothing, prior=nothing, priorcaps=nothing)

Search the merges of `seed`, the fully addressable design of `targets`, a level at a time, for rule
sets whose exact targets are `Exact` or `WithVariants`, see `VariantVerdict`.

Returns a named tuple, whose first three fields can be destructured as `systems, network, vmfs = …`:
- `systems`: every valid rule set found, the seed first, whether or not greed expanded it.
- `network`: a `SimpleDiGraph` with an edge from every expanded system to each system it generated,
  a DAG, which `network_to_tree` makes a tree.
- `vmfs`: for each system, the orbit of forms describing it, the first numbering `systems` itself, the
  others only up to relabeling, see `rules_from_vmf`.
- `verdicts`, `nstructures`, `maxsizes`, `expanded`, `nvariants`, `lpoutcomes`: for each system, its
  `VariantVerdict`, the number of structures its rules allow and the number of particles of the largest,
  0 if taken from a prior search that did not keep it, whether greed kept it, so that it was expanded,
  the number of variants of the targets in their designable hull, 0 for `Exact`, and how its LP ended,
  see `_lp_outcome`. Which variants those are is not kept, being positions in an enumeration of
  the group's rules, not of the system's.
- `failed`: every record that is not valid, the seed's level included, level by level, as a named tuple
  of vectors: `vmfs`, its form, the first of its orbit met, `reasons`, its `FailReason`, `nstructures`
  and `maxsizes`, as for the systems, 0 unless its group is `Bounded`, and `lpoutcomes`.
- `params`: the keywords the search ran with, `maxsize`, `maxpolys`, `greed`, `greedmode`,
  `enable_rotations`, `isbounded_check` and `prune`, and `prior`, the `params` of the search it extended,
  or `nothing`, see `prior` below.

Each level runs in phases:
- serially, every merge of every parent is made as a form and looked up by the representative of its
  orbit. A form met before on the level only gains the parent. A new one is dropped, with `prune`, if
  any of its images descends from a form rejected as `Unbounded`, `TooLarge` or `Undesignable` on an
  earlier level, and is otherwise built as rules, canonized and filed, see `IsomorphGroup` and
  `TargetRecord`.
- threaded over groups, a mirror pair being one unit: the bounded check, then for a bounded group the
  verdict of each of its records from one enumeration, see `designable_hull`.
Then greed picks the parents of the next level, see `_select_children` for `greedmode`, which is
`:level`, `:parent` or `:legacy`. The seed is evaluated as a level of its own, and always expanded.

Every species must have the same number of sites. A `Dict{Symbol,Real}` passed as `stats` is added to
with each level's counts and times, the seed's level aside, and a vector passed as `levels` gets each
level's own, a `Dict{Symbol,Real}` a level, in order, its number of species as `:species`. The counts:
- `merges`, every merge made, each `pruned`, dropped as descending from a rejected form, `known`, a form
  met before on the level, or a new record, so that `merges = pruned + known + records`,
- `records` and `groups`, see `TargetRecord` and `IsomorphGroup`, and `enumerations`, `lps`,
  `freefails` and `mirrorpairs`, see `_evaluate_level!`,
- the records by the status of their group, `unbounded`, `toolarge` and `toomanystructures`, and the
  others, those of bounded groups, by verdict, `exact`, `withvariants` and `undesignable`,
- `output`, the valid records, `exact + withvariants`, and `kept`, those of them greed kept.
- `lpanomalies`, the verdicts whose designable hull LP left a slack off 0 and 1, which cannot happen in
  exact arithmetic, see `designable_hull`, or did not end `OPTIMAL`, so each points to a bug or a failed
  solve. Each is reported as it happens, to `report`, a function taking the report `print_lp_anomaly`
  describes, from the threads, or, if `nothing`, printed to `stderr`.
The times, in seconds: `time_merging` and `time_evaluating`, wall times, and, within the latter,
`time_enumerating` and `time_hull`, summed over the threads, see `_evaluate_level!`.

`prior`, the output of an earlier search for the same targets, as this returns it or `expand_output`
rebuilds it, makes the search reuse what that one found: it runs as without `prior`, every merge made
and every record filed in the same order, but a record whose orbit `prior` evaluated takes its outcome
from there, see `_prior_outcomes`, and a unit of groups whose outcomes all came from there is counted as
its evaluation would have counted it but not evaluated. So the output, `stats` and `levels` are those of
the search without `prior`, but for the times, the `params`, which name `prior`'s, and three more counts:
`cached`, the records taken from `prior`, and `enumerations_run` and `lps_run`, those of `enumerations` and
`lps` actually run. Only what `prior` did not evaluate is: under `:parent` greed, the systems a larger
`greed` expands besides those `prior` did, and under a larger `maxpolys` the records `prior` found to allow
too many structures, or under a larger `maxsize` those it found `TooLarge`, and what they open up.

`prior` must have been searched with the same `isbounded_check`, and caps no larger than these. They are
read from its `params`, or, for an output without them, given as `priorcaps`, a named tuple of `maxsize`,
`maxpolys` and `isbounded_check`, by default this search's own. Its greed, greed mode and `prune` do not
matter. An output made before failed records were kept, without `failed`, gives its valid systems alone,
so that its failed records are evaluated again, costing about as much as they did.
"""
function _search_designs_target_vmf(seed::BindingRules, targets::AbstractVector{<:Polyform};
                                    maxsize, maxpolys, greed, greedmode::Symbol, enable_rotations,
                                    verbose, isbounded_check, prune=true, stats=nothing, levels=nothing,
                                    report=nothing, prior=nothing, priorcaps=nothing)
    greedmode in (:level, :parent, :legacy) ||
        throw(ArgumentError("greedmode must be :level, :parent or :legacy, got :$greedmode"))
    n = nsites(species(seed, 1))
    all(s -> nsites(s) == n, species(seed)) ||
        throw(ArgumentError("every species must have the same number of sites"))
    nspecies(seed) == sum(nparticles, targets) ||
        throw(ArgumentError("the seed must be the fully addressable design of the targets"))
    layouts = fully_addressable_layouts(targets)
    symmetries = target_symmetries(seed, layouts)
    evalkw = (; targets, layouts, n, maxsize, maxpolys, isbounded_check, report)

    R = typeof(seed)
    G = typeof(first(_canonicalforms(seed)))
    torep(vmf) = minimum(apply_symmetry(g, vmf) for g in symmetries)

    # What the prior search found, by orbit, under the caps it ran with.
    caps = (; maxsize, maxpolys, isbounded_check)
    priorparams = nothing
    outcomes = Dict{VertexMergedForm,NamedTuple}()
    if !isnothing(prior)
        priorparams = hasproperty(prior, :params) ? prior.params : something(priorcaps, caps)
        pc = (; priorparams.maxsize, priorparams.maxpolys, priorparams.isbounded_check)
        pc.isbounded_check == isbounded_check && pc.maxsize <= maxsize && pc.maxpolys <= maxpolys ||
            throw(ArgumentError("the prior search ran with $pc, which this search, with $caps, cannot reuse"))
        outcomes = _prior_outcomes(prior, torep; maxsize, maxpolys, priorcaps=pc)
    end
    params = (; maxsize, maxpolys, greed, greedmode, enable_rotations, isbounded_check, prune, prior=priorparams)
    out = (systems=R[], network=SimpleDiGraph(0), vmfs=Vector{VertexMergedForm}[],
           verdicts=Union{VariantVerdict,Nothing}[], nstructures=Int[], maxsizes=Int[], expanded=Bool[],
           nvariants=Int[], lpoutcomes=Int8[],
           failed=(vmfs=VertexMergedForm[], reasons=FailReason[], nstructures=Int[], maxsizes=Int[], lpoutcomes=Int8[]),
           params)
    pruned = AncestorSet()
    # File a record, with its outcome from the prior search if that one evaluated its orbit, whose
    # representative is `key`.
    function file!(level, vmf, rep, rules, counts; key=rep)
        k = _add_record!(level, vmf, rep, rules, _canonicalforms(rules; perm=true))
        o = get(outcomes, key, nothing)
        isnothing(o) && return k
        counts[:cached] = get(counts, :cached, 0) + 1
        return _take_prior!(level, k, o)
    end

    level = SearchLevel{R,G}()
    seedform = VertexMergedForm(nspecies(seed), species(seed, 1))
    file!(level, seedform, seedform, seed, Dict{Symbol,Real}(); key=torep(seedform))
    seedcounts, _ = _evaluate_level!(level; evalkw...)
    # The seed's level is left out of `stats` but for how its LP ended, which is counted wherever it is.
    isnothing(stats) || foreach(key -> stats[key] = get(stats, key, 0) + seedcounts[key], (:lpanomalies,))
    seedrecord = only(level.records)
    seedrecord.kept = true
    _isvalid(level, 1) ||
        @warn "the seed itself is not valid: $(_status(level, 1)), $(seedrecord.verdict)"
    prune && _prune!(pruned, level)
    _failed!(out.failed, level)
    _output!(out, level, [1], Int[], symmetries)
    parents = [seedrecord]
    verbose && println("seed: $(_status(level, 1)), $(seedrecord.verdict), |G| = $(length(symmetries))")

    while !isempty(parents)
        nchildspecies = length(first(parents).vmf.vertices) - 1
        level = SearchLevel{R,G}()
        children = [Int[] for _ in parents]
        counts = Dict{Symbol,Real}()
        count!(key, x=1) = (counts[key] = get(counts, key, 0) + x)

        link!(k, p) = (r = level.records[k]; !isempty(r.parents) && last(r.parents) == p ||
                                                 (push!(r.parents, p); push!(children[p], k)))
        counts[:time_merging] = @elapsed for (p, parent) in enumerate(parents)
            for (i, j, Δψ) in _merges(length(parent.vmf.vertices), n; enable_rotations)
                child = merge_vertices(parent.vmf, i, j, Δψ)
                count!(:merges)
                images = [apply_symmetry(g, child) for g in symmetries]
                rep = minimum(images)
                k = get(level.byrep, rep, 0)
                if k == 0
                    if rep in level.pruned
                        count!(:pruned)
                        continue
                    end
                    if prune && any(img -> hasancestor(pruned, img), images)
                        push!(level.pruned, rep)
                        count!(:pruned)
                        continue
                    end
                    k = file!(level, child, rep, merge_species(parent.rules, i, j, Δψ), counts)
                else
                    count!(:known)
                end
                link!(k, p)
            end
        end
        isempty(level.records) && break

        counts[:time_evaluating] = @elapsed evaluated, ran = _evaluate_level!(level; evalkw...)
        foreach(((key, x),) -> count!(key, x), pairs(evaluated))
        isnothing(prior) || foreach(((key, x),) -> count!(key, x), pairs(ran))
        prune && _prune!(pruned, level)
        _failed!(out.failed, level)

        selected = _select_children(level, children, greed, greedmode)
        foreach(k -> level.records[k].kept = true, selected)
        nbefore = length(out.systems)
        _output!(out, level, selected, [p.node for p in parents], symmetries)
        parents = level.records[selected]

        counts[:records] = length(level.records)
        counts[:groups] = length(level.groups)
        for v in (Exact, WithVariants, Undesignable)
            counts[Symbol(lowercase(string(v)))] = count(r -> r.verdict == v, level.records)
        end
        for s in (Unbounded, TooLarge, TooManyStructures)
            counts[Symbol(lowercase(string(s)))] = count(r -> level.groups[r.group].status == s, level.records)
        end
        counts[:output] = length(out.systems) - nbefore
        counts[:kept] = length(selected)
        isnothing(stats) || mergewith!(+, stats, counts)
        isnothing(levels) || push!(levels, merge(counts, Dict{Symbol,Real}(:species => nchildspecies)))
        if verbose
            summary = ("$k = $(v isa AbstractFloat ? round(v; digits=2) : v)" for (k, v) in sort!(collect(counts); by=first))
            println("$nchildspecies species: ", join(summary, ", "))
        end
    end

    verbose && println("\nGeneration complete: $(length(out.systems)) systems, $(count(out.expanded)) expanded.")
    return out
end

"""
    carry_search(out, sources, targets; flip)

Return the output `create_designs_target_vmf` would give for `targets` from `out`, its output for
`sources`: the same targets in some order and turned some way, or, with `flip`, their mirror images. The
tree is the same, its rule sets those of `out` relabeled, or mirrored with `flip`, and so are the forms of
its `failed` records, if it has them.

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
    carried = (; systems, network=copy(out.network), vmfs, verdicts=copy(out.verdicts),
               nstructures=copy(out.nstructures), expanded=copy(out.expanded),
               nvariants=hasproperty(out, :nvariants) ? copy(out.nvariants) : fill(-1, length(out.systems)))
    # The fields of outputs made since these were kept.
    hasproperty(out, :lpoutcomes) && (carried = (; carried..., lpoutcomes=copy(out.lpoutcomes)))
    hasproperty(out, :maxsizes) && (carried = (; carried..., maxsizes=copy(out.maxsizes)))
    if hasproperty(out, :failed)
        f = out.failed
        failed = (vmfs=[apply_symmetry(g, v) for v in f.vmfs], reasons=copy(f.reasons), nstructures=copy(f.nstructures),
                  lpoutcomes=copy(f.lpoutcomes))
        hasproperty(f, :maxsizes) && (failed = (; failed..., maxsizes=copy(f.maxsizes)))
        carried = (; carried..., failed)
    end
    hasproperty(out, :params) && (carried = (; carried..., params=out.params))
    return carried
end

"""
    create_designs_target_vmf(targets::AbstractVector{<:Polyform}, particlespecies; maxsize, maxpolys, greed=nothing, greedmode, enable_rotations=true, verbose=false, isbounded_check=true, prune=true, stats=nothing, levels=nothing, report=nothing, prior=nothing, priorcaps=nothing)

Return the output of `_search_designs_target_vmf` from `fully_addressable_designs(targets, particlespecies)`.
"""
function create_designs_target_vmf(targets::AbstractVector{<:Polyform}, particlespecies::ParticleSpecies;
                                   maxsize::Integer,
                                   maxpolys::Integer,
                                   greed::Union{Integer,Nothing}=nothing,
                                   greedmode::Symbol,
                                   enable_rotations::Bool=true,
                                   verbose::Bool=false,
                                   isbounded_check::Bool=true,
                                   prune::Bool=true,
                                   stats=nothing,
                                   levels=nothing,
                                   report=nothing,
                                   prior=nothing,
                                   priorcaps=nothing)
    seed = fully_addressable_designs(targets, particlespecies)
    return _search_designs_target_vmf(seed, targets; maxsize, maxpolys, greed, greedmode, enable_rotations, verbose,
                                      isbounded_check, prune, stats, levels, report, prior, priorcaps)
end

"""
    extend_designs_target_vmf(prior, targets, particlespecies; maxsize, maxpolys, greed, greedmode, kwargs...)

Return the output of the search for `targets` under the given keywords, see `create_designs_target_vmf`,
made from `prior`, the output of an earlier search for them, as `_search_designs_target_vmf` describes:
the output of the search run afresh, but for the times and `params`, at the cost only of what `prior` did
not evaluate. The keywords are the new search's, usually a larger `greed`, `maxpolys` or `maxsize` than
`prior`'s, and `prior`'s caps are read from its `params`, or, for an output without them, given as
`priorcaps`. Under `:parent` greed, raising `greed` or `maxpolys` keeps everything in `prior`: a record that
allowed too many structures before allows more than any that did not, so it ranks below them. Raising
`maxsize` can make valid a record that ranks above some `prior` kept, and so displace them.
"""
extend_designs_target_vmf(prior, targets, particlespecies::ParticleSpecies; kwargs...) =
    create_designs_target_vmf(targets, particlespecies; prior, kwargs...)

"""
    create_designs_target_vmf(target::Polyform, particlespecies; kwargs...)

Search for the single target `target`, see the method taking a vector of targets.
"""
create_designs_target_vmf(target::Polyform, particlespecies::ParticleSpecies; kwargs...) =
    create_designs_target_vmf([target], particlespecies; kwargs...)

"""
    network_to_tree(network::SimpleDiGraph)

Return the tree, as a `SimpleGraph` on the same vertices, linking each system of `network`, as
`_search_designs_target_vmf` returns it, to its first parent only, the parent of lowest vertex number,
which is the first to have generated it. The systems are not needed, since every parent precedes its
children, and the seed is vertex 1.
"""
function network_to_tree(network::SimpleDiGraph)
    tree = SimpleGraph(nv(network))
    for v in 1:nv(network)
        ins = inneighbors(network, v)
        isempty(ins) || add_edge!(tree, minimum(ins), v)
    end
    return tree
end
