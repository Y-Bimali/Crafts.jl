### Verdicts a search of several targets can take from searches of some of them, its parts, without
### enumerating: the rules of a form restricted to the species of some targets are the rules of the
### form's projection onto them, see `project_form`, and allow a subset of the structures, relabeled. So
### a projection that is unbounded, or allows a structure of `maxsize` particles, or `maxpolys`
### structures, makes the form so as well.
###
### Loaded, with the files it builds on, by ../search.jl.

"""
    tree_records(c)

Return every record of `c`, a search's `compact_output`, the valid systems first, then the failed ones, as
a named tuple of vectors: `vmfs`, their first forms, `statuses`, their group's `BoundedStatus`,
`nstructures` and `maxsizes`, 0 where not `Bounded` or not known.
"""
function tree_records(c)
    forms = stored_forms(c)
    f = stored_failed(c; vmfs=forms.failed)
    nsys = length(forms.systems)
    status(r) = r == FailUnbounded ? Unbounded : r == FailTooLarge ? TooLarge :
                r == FailTooManyStructures ? TooManyStructures : Bounded
    return (; vmfs=[forms.systems; f.vmfs], statuses=[fill(Bounded, nsys); status.(f.reasons)],
            nstructures=[Int.(c.nstructures); f.nstructures],
            maxsizes=[hasproperty(c, :maxsizes) ? Int.(c.maxsizes) : zeros(Int, nsys); f.maxsizes])
end

"""
    part_map(stored, needed; particlespecies=UnitSquare)

Return the `TargetSymmetry` taking forms of a search for the targets `stored` to the forms a search for
`needed` would have made of the same designs, target `k` of `stored` going onto target `k` of `needed`:
the same shapes, turned or, all together, mirrored. Apply it with `apply_symmetry`, as `relabel_records`
does. Targets in another order need no map, since a `LiftPart`'s species may be listed in any order. It is a symmetry of the two sets of targets side by side, as `target_symmetries`
finds them, restricted to the species of `stored`.
"""
function part_map(stored::AbstractVector{<:Polyform}, needed::AbstractVector{<:Polyform}; particlespecies=UnitSquare)
    length(stored) == length(needed) || throw(ArgumentError("the two sets have different numbers of targets"))
    both = [stored; needed]
    layouts = fully_addressable_layouts(both)
    N, k = sum(nparticles, stored), length(stored)
    for g in target_symmetries(fully_addressable_designs(both, particlespecies), layouts)
        all(t -> all(s -> g.perm[s] in layouts[k+t].species, layouts[t].species), 1:k) || continue
        return TargetSymmetry(g.perm[1:N] .- N, g.turn[1:N], g.flip)
    end
    throw(ArgumentError("the stored targets do not go onto the needed ones in order"))
end

"""
    relabel_records(recs, g::TargetSymmetry)

Return `recs`, as `tree_records` gives them, with every form carried along `g`, see `part_map`.
"""
relabel_records(recs, g::TargetSymmetry) = (; recs..., vmfs=[apply_symmetry(g, v) for v in recs.vmfs])

"""
    LiftPart

What a search takes from a part, see `liftpart`: the part's species among the search's seed species, in the
order of the part's own, `species`, its `source` for the output, 1 for a single target and 2 for a pair by
convention, its `seed` and `symmetries`, the forms whose descendants inherit a lifted `Unbounded` or
`TooLarge`, and `forms`, every record whose status lifts, by its form, with that status. A projection is
looked up in `forms` through each of its images under `symmetries`, since a record keeps only one form of its
orbit.

With `coverage`, `known` has the forms of the other records, and `counts` how many projections looked up were
among `forms`, `:lifted`, among `known`, `:found`, or neither, `:absent`.
"""
struct LiftPart{R<:BindingRules}
    species::Vector{Int}
    source::UInt8
    seed::R
    symmetries::Vector{TargetSymmetry}
    unbounded::AncestorSet
    toolarge::AncestorSet
    forms::Dict{VertexMergedForm,BoundedStatus}
    coverage::Bool
    known::Set{VertexMergedForm}
    counts::Dict{Symbol,Int}
    lock::ReentrantLock
end

# The worse of two lifted statuses: the one that prunes, and of those, `Unbounded`.
_worse(a, b) = a == Unbounded || b == Unbounded ? Unbounded : a == TooLarge || b == TooLarge ? TooLarge : a

"""
    liftpart(recs, targets, species; partcaps, maxsize, maxpolys, source, coverage=false,
             particlespecies=UnitSquare)

Return the `LiftPart` of a part, a search for `targets` whose records are `recs`, as `tree_records` gives
them, numbered as a search for `targets` would number them, see `part_map`, run with caps `partcaps`, a
named tuple with `maxsize` and `maxpolys`, for a search with caps `maxsize` and `maxpolys` in which the
targets' species are `species`, in the part's order.

A record's status lifts to a form whose projection it is, or, for `Unbounded` and `TooLarge`, descends
from, when that holds under the search's caps:
- `Unbounded` always,
- `TooLarge` if `partcaps.maxsize >= maxsize`, and a `Bounded` record's whose largest structure has
  `maxsize` particles or more,
- `TooManyStructures` if `partcaps.maxpolys >= maxpolys`, and a `Bounded` record's with `maxpolys`
  structures or more. The form then fails, by its number of structures or by one of `maxsize` particles,
  and is labeled `TooManyStructures`, which prunes nothing.
"""
function liftpart(recs, targets::AbstractVector{<:Polyform}, species::AbstractVector{<:Integer}; partcaps,
                  maxsize, maxpolys, source::Integer, coverage::Bool=false, particlespecies=UnitSquare)
    seed = fully_addressable_designs(targets, particlespecies)
    length(species) == nspecies(seed) || throw(ArgumentError("$(length(species)) species for a part of $(nspecies(seed))"))
    symmetries = target_symmetries(seed, fully_addressable_layouts(targets))
    unbounded, toolarge = AncestorSet(), AncestorSet()
    forms, known = Dict{VertexMergedForm,BoundedStatus}(), Set{VertexMergedForm}()
    for (v, st, ns, ms) in zip(recs.vmfs, recs.statuses, recs.nstructures, recs.maxsizes)
        lifted = st == Unbounded ? Unbounded :
                 st == TooLarge ? (partcaps.maxsize >= maxsize ? TooLarge : nothing) :
                 st == TooManyStructures ? (partcaps.maxpolys >= maxpolys ? TooManyStructures : nothing) :
                 st == Bounded && ms >= maxsize ? TooLarge :
                 st == Bounded && ns >= maxpolys ? TooManyStructures : nothing
        lifted == Unbounded && push!(unbounded, v)
        lifted == TooLarge && push!(toolarge, v)
        if isnothing(lifted)
            coverage && push!(known, v)
        else
            forms[v] = _worse(get(forms, v, lifted), lifted)
        end
    end
    return LiftPart(collect(Int, species), UInt8(source), seed, symmetries, unbounded, toolarge, forms, coverage,
                    known, Dict{Symbol,Int}(), ReentrantLock())
end

# The status the images `imgs` of a projection have among `part.forms`, or `nothing`.
function _formlift(part::LiftPart, imgs)
    st = nothing
    for img in imgs
        s = get(part.forms, img, nothing)
        isnothing(s) || (st = isnothing(st) ? s : _worse(st, s))
    end
    if part.coverage
        key = !isnothing(st) ? :lifted : any(in(part.known), imgs) ? :found : :absent
        lock(() -> part.counts[key] = get(part.counts, key, 0) + 1, part.lock)
    end
    return st
end

"""
    _lift_unit(level, gs, parts)

Return the status, and the source, a record of the groups `gs` of `level` takes from `parts`, a vector of
`LiftPart`, or `nothing`. Every record's form is projected onto every part. `Unbounded`, from a projection
descending from or equal to an unbounded record, comes before `TooLarge`, which comes before
`TooManyStructures`. Since the groups' rules agree up to relabeling and mirroring, any one record's status
is all of theirs.
"""
function _lift_unit(level, gs, parts)
    forms = [level.records[k].vmf for g in gs if g != 0 for k in level.groups[g].records]
    # Each projection's images under the part's symmetries, the projection itself alone for a part without any.
    images(part, p) = length(part.symmetries) == 1 ? (p,) : unique!([apply_symmetry(g, p) for g in part.symmetries])
    imgs = [[images(part, project_form(f, part.species)) for f in forms] for part in parts]
    for (field, status) in ((:unbounded, Unbounded), (:toolarge, TooLarge))
        for (part, is) in zip(parts, imgs)
            set = getfield(part, field)
            isempty(set) && continue
            any(i -> any(img -> hasancestor(set, img), i), is) && return status, part.source
        end
    end
    best = nothing
    for (part, is) in zip(parts, imgs), i in is
        st = _formlift(part, i)
        isnothing(st) && continue
        (isnothing(best) || _worse(first(best), st) != first(best)) && (best = (st, part.source))
        st == Unbounded && return best
    end
    return best
end
