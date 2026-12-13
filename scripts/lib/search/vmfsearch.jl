### Search for rule sets under which the targets stay designable, tracking each rule set as the
### `VertexMergedForm` of the merges that made it from the fully addressable seed, and judging it by
### where the structures that form implies for the targets lie on its designability Hasse diagram.
###
### Loaded, with the files it builds on, by ../search.jl.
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

# ------ Variant designability

_compositionmatrix(strs) = permutedims(reduce(hcat, [Roly.composition(s) for s in strs]))

"""
    VariantVerdict

Label of a form's exact targets by their designable hull: `Exact` if the hull is the targets alone,
`WithVariants` if it holds variants of them besides and nothing else, `Undesignable` if it holds a
structure of another shape, in which case no designable set holds the targets and only structures of
their shapes. See `variant_designability`.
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

# ------ Records

"""
    IsomorphGroup

The records of one level whose rules have one canonical graph, which allow the same structures, so
that the bounded check and the enumeration are done once for all of them.

- `rules`, `vmf`, `perm`: the rules of the group's first record, its form and the `canonize!`
  permutation of its graph. Every record's exact targets are carried into this numbering.
- `key`: the smaller of the `canonical_id`s of its graph and of its mirror image's, by which greed breaks
  ties independently of how species are numbered, see `_select_children`.
- `mirror`: the group on the level whose graph is the mirror of this one, 0 if none, sharing the result
  of the bounded check.
- `status`, `nstructures`: from `enumerate_bounded`, the count 0 unless `Bounded`.
- `maxsize`: the number of particles of the largest structure its rules allow, 0 unless `Bounded` or not
  known.
- `source`: where its status came from: 0 its own evaluation, otherwise the `source` of the `LiftPart` it
  was lifted from, see `_lift_unit`.
- `records`: positions of its records in the level's.
"""
mutable struct IsomorphGroup{R<:BindingRules}
    rules::R
    vmf::VertexMergedForm
    perm::Vector{Cint}
    key::UInt128
    mirror::Int
    status::BoundedStatus
    nstructures::Int
    maxsize::Int
    source::UInt8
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
- `lp`: how its LP ended, see `_lp_outcome`.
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
# `_lp_anomaly`; -1 for no LP, and -2 for an LP whose ending is not known, as in some searches saved
# before the cluster rerun.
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
        key = min(canonical_id(g), canonical_id(mirror))
        push!(level.groups, IsomorphGroup{R}(rules, vmf, perm, key, 0, Unevaluated, 0, 0, 0x00, Int[]))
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
# verdicts, mostly the designable hull LPs, the number of LP anomalies, how the unit's status was lifted
# from `parts`, see below, the seconds spent lifting, and whether anything was run.
#
# With `parts`, a vector of `LiftPart`, a unit not otherwise known first tries to take its status from them,
# see `_lift_unit`. A lifted `TooManyStructures` still gets the bounded check, which can make it `Unbounded`,
# as it would have been: the lift then counts as 4 and the unit as evaluated. Otherwise it counts as 1, 2 or
# 3 for `Unbounded`, `TooLarge` or `TooManyStructures`, and the unit, like one known from a prior search, as
# evaluated but not run; 0 if nothing lifted.
#
# A unit whose outcomes all came from a prior search, see `_take_prior!`, is not evaluated but counted as
# its evaluation would have counted it: its groups share their status, which then needs no evaluation
# unless `Bounded` and some record still lacks its verdict.
function _evaluate_unit!(level::SearchLevel, i::Integer, j::Integer; targets, layouts, n, maxsize, maxpolys,
                         report, parts=())
    gs = j == 0 ? (i,) : (i, j)
    known = findfirst(g -> level.groups[g].status != Unevaluated, gs)
    if !isnothing(known)
        status = level.groups[gs[known]].status
        rs = [level.records[k] for g in gs for k in level.groups[g].records]
        if status != Bounded || all(r -> !isnothing(r.verdict), rs)
            foreach(g -> level.groups[g].status = status, gs)
            status == Bounded || return 1, 0, 0, 0.0, 0.0, 0, 0, 0.0, false
            return length(gs), count(r -> r.lp != -1, rs), count(r -> r.lp == -1, rs), 0.0, 0.0,
                   count(r -> r.lp == 1, rs), 0, 0.0, false
        end
    end
    tlift = 0.0
    if !isempty(parts)
        tlift = @elapsed lifted = _lift_unit(level, gs, parts)
        if !isnothing(lifted)
            status, source = lifted
            lift, tenum = status == Unbounded ? 1 : status == TooLarge ? 2 : 3, 0.0
            if status == TooManyStructures
                rules = level.groups[i].rules
                tenum = @elapsed bounded = isbounded(rules; maxlength=legacy_maxlength(rules))
                bounded === false && ((status, source, lift) = (Unbounded, 0x00, 4))
            end
            foreach(g -> (level.groups[g].status, level.groups[g].source) = (status, source), gs)
            return 1, 0, 0, tenum, 0.0, 0, lift, tlift, lift == 4
        end
    end
    tenum = @elapsed status, _, strs = enumerate_bounded(level.groups[i].rules; maxsize, maxpolys)
    level.groups[i].status = status
    j == 0 || (level.groups[j].status = status)
    nenum, nlp, nfree, thull, nbad = 1, 0, 0, 0.0, 0
    status == Bounded || return nenum, nlp, nfree, tenum, thull, nbad, 0, tlift, true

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
    return nenum, nlp, nfree, tenum, thull, nbad, 0, tlift, true
end

# The units of the groups `gs` of the level, a mirror pair as one unit, smaller position first.
_units(level::SearchLevel, gs) =
    unique!([(m = level.groups[i].mirror; m == 0 ? (i, 0) : (min(i, m), max(i, m))) for i in gs])

# Evaluate every group of the level, or the `units` given, a mirror pair as one unit, threaded. Returns the
# summed counts and times, and, as `run`, the counts of the enumerations and LPs of the units actually
# evaluated, which fall short of the others for outcomes taken from a prior search. The times are summed over
# the units, so over the threads that ran them: thread time, which can exceed the wall time of the
# evaluation, the share of each the part to compare.
#
# `stop`, if given, ends the evaluation early: a named tuple of `found`, a `Threads.Atomic{Bool}`, and
# `iswitness(level, k)`, true of a record `k` that ends it, and optionally `spent`, a `Threads.Atomic{Int}`
# each unit adds the enumerations it ran to, `budget`, and `cut`, a `Threads.Atomic{Bool}`. Once a unit
# holds such a record, or `spent` has reached `budget`, the units not yet begun are skipped, their groups
# left `Unevaluated`; those already begun finish. `cut` is set when the budget skips a unit.
function _evaluate_level!(level::SearchLevel; units=nothing, stop=nothing, kwargs...)
    units = something(units, _units(level, eachindex(level.groups)))
    results = Vector{Tuple{Int,Int,Int,Float64,Float64,Int,Int,Float64,Bool}}(undef, length(units))
    # :greedy hands out one unit at a time, so the slow ones do not pile up on one thread.
    @threads :greedy for u in eachindex(units)
        if !isnothing(stop) && _stopped(stop)
            stop.found[] || (stop.cut[] = true)
            results[u] = (0, 0, 0, 0.0, 0.0, 0, 0, 0.0, false)
            continue
        end
        results[u] = _evaluate_unit!(level, units[u]...; kwargs...)
        isnothing(stop) && continue
        hasproperty(stop, :spent) && last(results[u]) && Threads.atomic_add!(stop.spent, first(results[u]))
        if any(stop.iswitness(level, k) for g in units[u] if g != 0 for k in level.groups[g].records)
            stop.found[] = true
        end
    end
    total(k) = sum(r -> r[k], results; init=zero(fieldtype(eltype(results), k)))
    ran(k) = sum(r -> last(r) ? r[k] : 0, results; init=0)
    counts = (enumerations=total(1), lps=total(2), freefails=total(3), mirrorpairs=count(u -> last(u) != 0, units),
              time_enumerating=total(4), time_hull=total(5), lpanomalies=total(6))
    if !isempty(get(kwargs, :parts, ()))
        lifts(c) = count(r -> r[7] == c, results)
        counts = (; counts..., lifted_unbounded=lifts(1), lifted_toolarge=lifts(2), lifted_toomany=lifts(3),
                  lift_overturned=lifts(4), time_lifting=total(8))
    end
    return counts, (enumerations_run=ran(1), lps_run=ran(2))
end

# Whether `stop`, see `_evaluate_level!`, has ended the search: a witness found, or the budget spent.
_stopped(stop) = stop.found[] || (hasproperty(stop, :spent) && stop.spent[] >= stop.budget)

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

# Whether record `k` was evaluated. A stopped evaluation, see `_evaluate_level!`, leaves the records of the
# units it skipped unevaluated: their groups `Unevaluated`, or, for a record a best-first search filed in a
# group an earlier expansion had enumerated, its group `Bounded` but its verdict `nothing`, see
# `_warmstart_bestfirst!`.
_evaluated(level::SearchLevel, k) =
    (st = _status(level, k); st != Unevaluated && !(st == Bounded && isnothing(level.records[k].verdict)))

# Append to `failed`, the output's, every record of the level that is not valid, in order, but for those a
# stopped evaluation left unevaluated, see `_evaluated`.
function _failed!(failed, level::SearchLevel)
    for (k, r) in enumerate(level.records)
        (_isvalid(level, k) || !_evaluated(level, k)) && continue
        push!(failed.vmfs, r.vmf)
        push!(failed.reasons, _failreason(level, k))
        push!(failed.nstructures, _nstructures(level, k))
        push!(failed.maxsizes, _maxsize(level, k))
        push!(failed.lpoutcomes, r.lp)
        push!(failed.sources, level.groups[r.group].source)
    end
    return failed
end

# ------ Greed and output

"""
    _select_children(level, children, greed, greedmode, ties)

Return the positions of the records greed keeps, in the order they make up the next level's parents,
`children[p]` being the records parent `p` generated, in order. Records are ranked by the number of
structures their rules allow, fewest first, and, with `ties` `:break`, then by their number of bonds, fewest
first, then by their group's `key`; with `ties` `:keep`, the default, by the number of structures alone.

- `:level` keeps the `greed` best valid records of the whole level, and every other one tied with the last
  on the rank.
- `:parent` keeps the `greed` best valid children of each parent, and every other one tied with the last on
  the rank, a record kept by several only once.
- `:legacy` goes through the parents in turn, each keeping its `greed` best valid children not already
  kept, ranked by the number of structures alone, ties broken by creation, and keeps that order, as the
  search before the vertex-merged forms did (tag `pre-cleanup`), but for not skipping a child whose mirror
  image is kept, since that is a different design here.

None of the three ranks depends on how the seed's species are numbered, nor changes under mirroring, so
neither do the records kept under `:level` and `:parent`, with either `ties`. Records still tied under
`:break` are the same rules up to relabeling or mirroring, which no such rank can order. Under `:parent`,
`:keep` keeps a superset of what `:break` keeps, level by level, since a parent's children do not depend on
the other parents, so a search with it can extend one with `:break`. See DECISIONS.md.
"""
function _select_children(level::SearchLevel, children, greed, greedmode::Symbol, ties::Symbol)
    rank(k) = ties == :keep ? (_nstructures(level, k),) :
              (r = level.records[k]; (_nstructures(level, k), nbonds(r.rules), level.groups[r.group].key))
    valid(ks; by=k -> (rank(k), k)) = sort(filter(k -> _isvalid(level, k), ks); by)
    function best(ks)
        ranked = valid(ks)
        (isnothing(greed) || length(ranked) <= greed) && return ranked
        cut = rank(ranked[greed])
        return filter(k -> rank(k) <= cut, ranked)
    end

    greedmode == :level && return best(collect(eachindex(level.records)))
    greedmode == :parent &&
        return sort(unique(reduce(vcat, [best(ks) for ks in children]; init=Int[])); by=k -> (rank(k), k))
    kept, seen = Int[], Set{Int}()
    legacyrank(k) = (_nstructures(level, k), k)
    for ks in children, k in first(valid(filter(k -> k ∉ seen, ks); by=legacyrank), something(greed, typemax(Int)))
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

# What a prior search found for each orbit, by its representative under `torep`, as `_take_prior!` takes
# it: every outcome that holds under the caps `maxsize` and `maxpolys` given the prior's, `priorcaps`. The
# enumeration stops only at the caps, so a `Bounded` or `Unbounded` outcome holds under any larger caps, a
# `TooLarge` one under the same `maxsize`, and a `TooManyStructures` one under the same `maxpolys`.
# A valid system with no LP outcome, a warm start's starting system, derived rather than evaluated, is
# left to be evaluated, so that the search's output is a fresh search's.
function _prior_outcomes(prior, torep; maxsize, maxpolys, priorcaps)
    outcomes = Dict{VertexMergedForm,NamedTuple}()
    for c in eachindex(prior.vmfs)
        prior.lpoutcomes[c] == -1 && continue
        outcomes[torep(first(prior.vmfs[c]))] = (status=Bounded, verdict=prior.verdicts[c],
            nstructures=prior.nstructures[c], maxsize=prior.maxsizes[c], nvariants=prior.nvariants[c],
            lp=prior.lpoutcomes[c])
    end
    f = prior.failed
    for c in eachindex(f.vmfs)
        reason = f.reasons[c]
        reason == FailTooLarge && maxsize != priorcaps.maxsize && continue
        reason == FailTooManyStructures && maxpolys != priorcaps.maxpolys && continue
        status = reason == FailUnbounded ? Unbounded : reason == FailTooLarge ? TooLarge :
                 reason == FailTooManyStructures ? TooManyStructures : Bounded
        outcomes[torep(f.vmfs[c])] = (; status, verdict=status == Bounded ? Undesignable : nothing,
            nstructures=f.nstructures[c], maxsize=f.maxsizes[c], nvariants=-1, lp=f.lpoutcomes[c])
    end
    return outcomes
end

# ------ Search

"""
    _search_designs_target_vmf(seed::BindingRules, targets::AbstractVector{<:Polyform}; maxsize, maxpolys,
                               greed, greedmode, ties=:keep, enable_rotations, verbose, stats=nothing,
                               levels=nothing, report=nothing, prior=nothing)

Search the merges of `seed`, the fully addressable design of `targets`, a level at a time, for rule sets
whose exact targets are `Exact` or `WithVariants`, see `VariantVerdict`.

Returns a named tuple, whose first three fields destructure as `systems, network, vmfs = …`:
- `systems`: every valid rule set found, the seed first, whether or not greed expanded it, each made from
  its first form when asked for, see `FormSystems`.
- `network`: a `SimpleDiGraph` with an edge from every expanded system to each system it generated.
- `vmfs`: for each system, the orbit of forms describing it, the first numbering `systems` itself, the
  others only up to relabeling, see `rules_from_vmf`.
- `verdicts`, `nstructures`, `maxsizes`, `expanded`, `nvariants`, `lpoutcomes`: for each system, its
  `VariantVerdict`, the number of structures its rules allow, the number of particles of the largest,
  whether greed expanded it, the number of variants in the designable hull of its exact targets, and
  how its LP ended, see `_lp_outcome`.
- `failed`: every record that is not valid, level by level, as a named tuple of vectors: `vmfs`, the
  first form of its orbit met, `reasons`, its `FailReason`, `nstructures` and `maxsizes`, 0 unless its
  group is `Bounded`, `lpoutcomes`, and `sources`, where its group's status came from, see `IsomorphGroup`.
- `params`: the keywords the search ran with, and `prior`, the `params` of the search it extended, or
  `nothing`.

Each level runs in phases:
- serially, every merge of every parent is made as a form and looked up by the representative of its
  orbit. A form met before on the level only gains the parent. A new one is dropped if any of its images
  descends from a form rejected on an earlier level for a reason merges inherit, see `FailReason`, and is
  otherwise built as rules, canonized and filed, see `IsomorphGroup` and `TargetRecord`.
- threaded over groups, a mirror pair being one unit: the bounded check, then for a bounded group the
  verdict of each of its records from one enumeration.
Then greed picks the parents of the next level, see `_select_children` for `greedmode` and `ties`. The
seed is evaluated as a level of its own, and always expanded.

Every species must have the same number of sites. A `Dict{Symbol,Real}` passed as `stats` is added to with
each level's counts and times, the seed's level aside, and a vector passed as `levels` gets each level's
own, with its number of species as `:species`. The counts:
- `merges = pruned + known + records`: the merges made, those dropped as descending from a rejected form,
  those met before on the level, and the new records,
- `groups`, and `enumerations`, `lps`, `freefails` and `mirrorpairs`, see `_evaluate_level!`,
- the records by their group's status, `unbounded`, `toolarge` and `toomanystructures`, and those of
  bounded groups by verdict, `exact`, `withvariants` and `undesignable`,
- `output`, the valid records, and `kept`, those greed kept,
- `lpanomalies`, the LPs that left a slack off 0 and 1 or did not end `OPTIMAL`, each reported as it
  happens to `report`, a function taking the report `print_lp_anomaly` describes, or printed to `stderr`.
The times, in seconds: `time_merging` and `time_evaluating`, wall times, and, within the latter,
`time_enumerating` and `time_hull`, summed over the threads.

`prior`, the output of an earlier search for the same targets with caps no larger, makes the search reuse
what that one evaluated, see `_prior_outcomes`. The output, `stats` and `levels` are those of the search
without `prior`, but for the times, `params`, and three more counts: `cached`, the records taken from
`prior`, and `enumerations_run` and `lps_run`, those actually run.

`parts`, a vector of `LiftPart` for searches of some of the targets, lets a unit take its status from the
projections of its forms onto them, see `_evaluate_unit!`, rather than enumerate. The valid systems are
those of the search without `parts`; failed records can differ, a lifted label being true of the rules but
not always the one the enumeration would have reached first. The counts gain `lifted_unbounded`,
`lifted_toolarge`, `lifted_toomany` and `lift_overturned`, and the times `time_lifting`, summed over the
threads. `enumerations_run` counts what was actually run, a lifted `TooManyStructures` running only the
bounded check.
"""
function _search_designs_target_vmf(seed::BindingRules, targets::AbstractVector{<:Polyform};
                                    maxsize, maxpolys, greed, greedmode::Symbol, ties::Symbol=:keep,
                                    enable_rotations, verbose, stats=nothing, levels=nothing, report=nothing,
                                    prior=nothing, parts=())
    greedmode in (:level, :parent, :legacy) ||
        throw(ArgumentError("greedmode must be :level, :parent or :legacy, got :$greedmode"))
    ties in (:break, :keep) || throw(ArgumentError("ties must be :break or :keep, got :$ties"))
    n = nsites(species(seed, 1))
    all(s -> nsites(s) == n, species(seed)) ||
        throw(ArgumentError("every species must have the same number of sites"))
    nspecies(seed) == sum(nparticles, targets) ||
        throw(ArgumentError("the seed must be the fully addressable design of the targets"))
    layouts = fully_addressable_layouts(targets)
    symmetries = target_symmetries(seed, layouts)
    evalkw = (; targets, layouts, n, maxsize, maxpolys, report, parts)
    for p in parts
        nsites(species(p.seed, 1)) == n && all(s -> 1 <= s <= nspecies(seed), p.species) ||
            throw(ArgumentError("a part's species or sites do not fit the seed"))
    end

    R = typeof(seed)
    G = typeof(first(_canonicalforms(seed)))
    torep(vmf) = minimum(apply_symmetry(g, vmf) for g in symmetries)

    # What the prior search found, by orbit, under the caps it ran with.
    priorparams = isnothing(prior) ? nothing : prior.params
    outcomes = Dict{VertexMergedForm,NamedTuple}()
    if !isnothing(prior)
        pc = (; priorparams.maxsize, priorparams.maxpolys)
        pc.maxsize <= maxsize && pc.maxpolys <= maxpolys ||
            throw(ArgumentError("the prior search ran with caps $pc, larger than this one's"))
        outcomes = _prior_outcomes(prior, torep; maxsize, maxpolys, priorcaps=pc)
    end
    params = (; maxsize, maxpolys, greed, greedmode, ties, enable_rotations, prior=priorparams)
    vmfs = Vector{VertexMergedForm}[]
    out = (systems=FormSystems(seed, vmfs), network=SimpleDiGraph(0), vmfs,
           verdicts=Union{VariantVerdict,Nothing}[], nstructures=Int[], maxsizes=Int[], expanded=Bool[],
           nvariants=Int[], lpoutcomes=Int8[],
           failed=(vmfs=VertexMergedForm[], reasons=FailReason[], nstructures=Int[], maxsizes=Int[], lpoutcomes=Int8[],
                   sources=UInt8[]),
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
    _prune!(pruned, level)
    _failed!(out.failed, level)
    _output!(out, level, [1], Int[], symmetries)
    parents = [seedrecord]
    verbose && println("seed: $(_status(level, 1)), $(seedrecord.verdict), |G| = $(length(symmetries))")

    ctx = (; R, G, n, symmetries, enable_rotations, pruned, file!, evalkw, prior, greed, greedmode, ties, stats,
           levels, verbose)
    _run_levels!(out, parents, ctx)

    verbose && println("\nGeneration complete: $(length(out.systems)) systems, $(count(out.expanded)) expanded.")
    return out
end

"""
    _run_levels!(out, parents, ctx; allow=nothing, stop=nothing)

Run the levels of a search below `parents`, the records kept on the level above, appending to `out`, as
`_search_designs_target_vmf` describes. `ctx` holds what that function sets up: `R`, `G`, `n`, `symmetries`,
`enable_rotations`, `pruned`, `file!`, `evalkw`, `prior`, `greed`, `greedmode`, `ties`, `stats`, `levels` and
`verbose`.

`allow(vmf, i, j)`, if given, says whether vertices `i` and `j` of the form `vmf` may be merged; merges it
refuses are not made, nor counted. `stop`, if given, ends the search early, as `_evaluate_level!` describes:
the level on which a record ends it is output with its evaluated records only, and no level follows.
Returns the level the search ended on, or `nothing` if no level was made.
"""
function _run_levels!(out, parents, ctx; allow=nothing, stop=nothing)
    (; R, G, n, symmetries, enable_rotations, pruned, file!, evalkw, prior, greed, greedmode, ties, stats, levels,
       verbose) = ctx
    level = nothing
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
                isnothing(allow) || allow(parent.vmf, i, j) || continue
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
                    if any(img -> hasancestor(pruned, img), images)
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

        counts[:time_evaluating] = @elapsed evaluated, ran = _evaluate_level!(level; stop, evalkw...)
        foreach(((key, x),) -> count!(key, x), pairs(evaluated))
        (isnothing(prior) && isempty(get(evalkw, :parts, ()))) || foreach(((key, x),) -> count!(key, x), pairs(ran))
        _prune!(pruned, level)
        _failed!(out.failed, level)

        selected = _select_children(level, children, greed, greedmode, ties)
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
        if !isnothing(stop) && _stopped(stop)
            stop.found[] || isempty(parents) || (stop.cut[] = true)
            break
        end
    end
    return level
end

"""
    create_designs_target_vmf(targets::AbstractVector{<:Polyform}, particlespecies; maxsize, maxpolys,
                              greed=nothing, greedmode, ties=:keep, enable_rotations=true, verbose=false,
                              stats=nothing, levels=nothing, report=nothing, prior=nothing, parts=())

Return the output of `_search_designs_target_vmf` from `fully_addressable_designs(targets, particlespecies)`.
"""
function create_designs_target_vmf(targets::AbstractVector{<:Polyform}, particlespecies::ParticleSpecies;
                                   maxsize::Integer,
                                   maxpolys::Integer,
                                   greed::Union{Integer,Nothing}=nothing,
                                   greedmode::Symbol,
                                   ties::Symbol=:keep,
                                   enable_rotations::Bool=true,
                                   verbose::Bool=false,
                                   stats=nothing,
                                   levels=nothing,
                                   report=nothing,
                                   prior=nothing,
                                   parts=())
    seed = fully_addressable_designs(targets, particlespecies)
    return _search_designs_target_vmf(seed, targets; maxsize, maxpolys, greed, greedmode, ties, enable_rotations,
                                      verbose, stats, levels, report, prior, parts)
end

"""
    extend_designs_target_vmf(prior, targets, particlespecies; maxsize, maxpolys, greed, greedmode, kwargs...)

Return the search for `targets` under the given keywords, see `create_designs_target_vmf`, made from
`prior`, an earlier search for them with caps no larger, as `expand_output` gives it: the same output as a
fresh search, but for the times and `params`, at the cost only of what `prior` did not evaluate. Under
`:parent` greed, raising `greed` or `maxpolys`, or going from `ties=:break` to `:keep`, keeps everything
`prior` kept; raising `maxsize` can make valid a record that ranks above some `prior` kept, and so displace
them.
"""
extend_designs_target_vmf(prior, targets, particlespecies::ParticleSpecies; kwargs...) =
    create_designs_target_vmf(targets, particlespecies; prior, kwargs...)

"""
    create_designs_target_vmf(target::Polyform, particlespecies; kwargs...)

Search for the single target `target`, see the method taking a vector of targets.
"""
create_designs_target_vmf(target::Polyform, particlespecies::ParticleSpecies; kwargs...) =
    create_designs_target_vmf([target], particlespecies; kwargs...)
