### Variant of `create_designs` in which a refinement survives the search only if some set of structures
### with the target's shape is designable, in the sense of `isdesignable`, under the rule set's own
### structure enumeration. Greed is applied after that filter, ranking the survivors by the number of
### structures they allow, as `create_designs` does.
###
### Needs Convex, Clarabel and HiGHS in the active environment, as the scripts environment has them, run
### with `julia --project=scripts`. `plot_target_tree`, for the results, is in plotting/plottargettree.jl.

using Crafts, Roly, Graphs, Convex, Clarabel, HiGHS
using Base.Threads
using Crafts: merge_species, _canonicalforms, canonical_id
using Crafts: VertexMergedForm, VertexAtRotation, merge_vertices, placements

# The optimizer of the designable hull LPs: HiGHS's dual simplex, which ends at a vertex, so that the slacks
# come out 0 or 1 to rounding, rather than to an interior point method's tolerance, with presolve off, which
# only costs time on LPs this small. About 3.5 times as fast as Clarabel through Convex on one thread, and 12
# to 16 times on many, on the LPs of the polyomino searches. Without presolve, though, it rarely, once in
# some 10^4 of those LPs, takes a numerically bad pivot and stops at a point that breaks a constraint, a slack
# at 1 that `ξ` does not back. HiGHS checks the point against the LP as given, and reports this as
# OTHER_ERROR, not OPTIMAL, so `hull_lp` solves such an LP again with `HULL_FALLBACK`, HiGHS's primal
# simplex, with presolve. Not the dual simplex with presolve: on the LP of a 10-species record of pairs 5-6
# (2, 53), with 67 structures, the dual simplex ends OTHER_ERROR with presolve or without, at tighter
# tolerances too, where the primal simplex, HiGHS's interior point method and Clarabel all end OPTIMAL,
# with the same hull.
const HULL_OPTIMIZER = Convex.MOI.OptimizerWithAttributes(HiGHS.Optimizer, "presolve" => "off")
const HULL_FALLBACK = Convex.MOI.OptimizerWithAttributes(HiGHS.Optimizer, "simplex_strategy" => 4)

"""
    hull_lp(M, idxs)

Return `designable_hull(M, idxs; slacks=true)`, `(hull, slacks, status)`, solved with `HULL_OPTIMIZER`, or,
if that does not end `OPTIMAL`, with `HULL_FALLBACK`.
"""
function hull_lp(M, idxs)
    out = designable_hull(M, idxs; optimizer=HULL_OPTIMIZER, slacks=true)
    last(out) == Convex.MOI.OPTIMAL && return out
    return designable_hull(M, idxs; optimizer=HULL_FALLBACK, slacks=true)
end

"""
    BoundedStatus

Outcome of `enumerate_bounded`. `TooLarge` and `Unbounded` carry over to every rule set merged from
one, since a merge keeps every bond, so whatever assembled before still does. `TooManyStructures` does
not, since a merge can make distinct structures into one.
"""
@enum BoundedStatus Unevaluated Bounded TooManyStructures TooLarge Unbounded

_inherited(status::BoundedStatus) = status == TooLarge || status == Unbounded

"""
    legacy_maxlength(rules::BindingRules)

Return the snake length `Roly.isbounded` searched up to before Roly's snake graphs (v0.3.0 and earlier):
its default `maxchainlength`, the number of states a chain of `rules` can end in, a species, a binding
site and a distinct twist with which it is entered, plus 2. Every search tree so far was made under this
limit. For 2d rules it is the number of non-inert binding sites plus 2.

Passed as `maxlength` to the current `isbounded`, it bounds the snake search to the cost of the old one:
both walk the same chains depth first to the same length, so their costs grow alike with it. Beyond
that, the search is exponential in the length, and its default, 4 times the snake graph's number of
nodes, can take minutes on rule sets with many partners per site.
"""
function legacy_maxlength(rules::BindingRules)
    total = 0
    for i in 1:nspecies(rules)
        ps = species(rules, i)
        for k in 1:nsites(ps)
            site = bindingsite(ps, k)
            phases = 0
            for loc in Roly.compatible_speciessitelocs(rules, color(site))
                phases = max(phases, Roly._ndistincttwists(Roly.bindingsite(rules, loc), site))
            end
            total += phases
        end
    end
    return total + 2
end

"""
    enumerate_bounded(rules::BindingRules; maxsize=Inf, maxpolys=Inf, isbounded_check=true, keep=true,
                      maxlength=legacy_maxlength(rules))

Return `(status, n, strs)`: `Unbounded` if `Roly.isbounded` proves the rules unbounded, `TooLarge` if
a structure of `maxsize` particles turns up, `TooManyStructures` if the enumeration reaches `maxpolys`,
and `Bounded` otherwise, with the number of structures `n`, 0 unless `Bounded`, and, with `keep`, the
structures themselves, sorted by number of particles as `find_shape` and `find_structure` expect, or
`nothing`.

`isbounded` is a shortcut to unbounded witnesses: it searches snakes of up to `maxlength` particles, by
default as far as the `isbounded` of Roly v0.3.0 did (see [`legacy_maxlength`](@ref)), and `nothing`
lifts the limit to Roly's own default. When it cannot decide within that, it returns `missing`, and the
capped enumeration decides instead. Without limits nothing would end the enumeration, so an undecided
rule set is searched again without `maxlength`, and if that still cannot decide, it is an
`ArgumentError`. `Unbounded` is never assigned to an undecided rule set, since it carries over to every
merge.

The enumeration stops as soon as a structure of `maxsize` particles turns up, since nothing past that
point could change the outcome. Without limits, a rule set `isbounded` proves bounded is enumerated to
the end, so `isbounded_check=false` without limits can enumerate forever.
"""
function enumerate_bounded(rules::BindingRules; maxsize=Inf, maxpolys=Inf, isbounded_check=true, keep=true,
                           maxlength=legacy_maxlength(rules))
    if isbounded_check
        bounded = isbounded(rules; maxlength)
        if ismissing(bounded) && isinf(maxsize) && isinf(maxpolys)
            bounded = isnothing(maxlength) ? bounded : isbounded(rules)
            ismissing(bounded) &&
                throw(ArgumentError("isbounded could not decide on `rules`; pass `maxsize` or `maxpolys`"))
        end
        bounded === false && return Unbounded, 0, nothing
    end
    toolarge = false
    kept = Any[]
    # Boundedness is this function's own question, so polyenum is not to check it again.
    result = polyenum(rules; maxsize, maxpolys, checkbounded=false) do s, n
        n >= maxsize || (keep && push!(kept, copy(s)); return ACCEPT)
        toolarge = true
        return BREAK
    end
    toolarge && return TooLarge, 0, nothing
    result.n >= maxpolys && return TooManyStructures, 0, nothing
    keep || return Bounded, result.n, nothing
    strs = sort!([s for s in kept]; by=nparticles, alg=MergeSort)
    return Bounded, result.n, strs
end

# All subsets of `v` with `k` elements, in the order of their bit masks.
function _subsets(v::AbstractVector, k::Integer)
    n = length(v)
    subsets = Vector{eltype(v)}[]
    mask = (1 << k) - 1
    while mask < 1 << n
        push!(subsets, v[[isodd(mask >> (j - 1)) for j in 1:n]])

        # Gosper's hack: the next larger mask with the same number of set bits.
        lowbit = mask & -mask
        ripple = mask + lowbit
        mask = (((ripple ⊻ mask) >> 2) ÷ lowbit) | ripple
    end
    return subsets
end

"""
    reflect_polyform(p::Polyform)

Return the mirror image of the 2D polyform `p`, meaningful only as a shape, as `find_shape` reads it.

Reflecting a particle reverses the order of its sites, taken here as site `k` of `n` becoming site
`mod1(2 - k, n)`. That is the same particle relabeled only for a species that is mirror symmetric
under this relabeling, as regular polygons such as `UnitSquare` and `UnitTriangle` are, which this
assumes. The mirror is rebuilt bond by bond, breadth first from the first particle, under rules in
which every particle is its own species and only the reflected bonds are allowed, as
`fully_addressable_design` makes them.
"""
function reflect_polyform(p::Polyform)
    dimension(p) == 2 || throw(ArgumentError("only 2D polyforms can be reflected, got $(dimension(p))D"))
    # A lone regular polygon is its own mirror image, and has no bonds to build rules from.
    nparticles(p) == 1 && return p

    spcs = [species(bindingrules(p), part.speciesindex) for part in p.particles]
    mirrored(particle, site) = mod1(2 - site, nsites(spcs[particle]))
    bondlist = map(collect(bonds(p))) do bnd
        lhs, rhs = first(bnd), last(bnd)
        (lhs.particle, mirrored(lhs.particle, lhs.site), rhs.particle, mirrored(rhs.particle, rhs.site))
    end
    rules = BindingRules(permutedims(reduce(hcat, collect.(bondlist))), spcs)

    neighbors = [Tuple{Int,Int,Int}[] for _ in 1:nparticles(p)]
    for (a, sa, b, sb) in bondlist
        push!(neighbors[a], (sa, b, sb))
        push!(neighbors[b], (sb, a, sa))
    end

    # Particles of the mirror are numbered in the order they are attached, which `index` records.
    q = Roly.Polyform(rules, 1)
    index = Dict(1 => 1)
    queue = [1]
    head = 1
    while head <= length(queue)
        a = queue[head]
        head += 1
        for (sa, b, sb) in neighbors[a]
            haskey(index, b) && continue
            attached = Roly.raise!(q, bindingsite(q, ParticleSiteLoc(index[a], sa)), SpeciesSiteLoc(b, sb))
            ismissing(attached) && error("could not attach particle $b of the mirror image")
            index[b] = nparticles(q)
            push!(queue, b)
        end
    end
    return q
end

"""
    structureid(p::Polyform)

Return the canonical id of `p` with its species labels kept, so that two polyforms share an id
exactly when they are the same structure, down to which species sit where and how each is turned.
"""
structureid(p::Polyform) = canonical_id(graphrep(p))

"""
    find_structure(p::Polyform, strs::AbstractVector{<:Polyform})

Return the positions in `strs` of the structures that are `p`, species and their rotations included,
as `find_shape` does for shapes.

`strs` is assumed sorted by number of particles, as `polygen` returns it, so the scan stops once the
structures grow past `p`.
"""
function find_structure(p::Polyform, strs::AbstractVector{<:Polyform})
    needle = structureid(p)
    n = nparticles(p)

    matches = Int[]
    for (i, str) in enumerate(strs)
        m = nparticles(str)
        m > n && break
        m < n && continue
        structureid(str) == needle && push!(matches, i)
    end
    return matches
end

"""
    target_isdesignable(rules::BindingRules, targets::AbstractVector{<:Polyform}; maxsize, atol=1e-6, single=false, reflect=false, exact=false)

Return whether some set of structures of `rules` with at least one structure of each target's shape,
and no others, is designable.

Several structures can share a target's shape with different species assignments, and any mix of
them counts as assembling that target. The sets tried are the unions of a nonempty subset of the
structures of each target's shape, smallest first. The structures come from the rule set's own
`AssemblySystem`, so the indices refer to its ordering. With `single`, only sets taking exactly one
structure of each target's shape are tried.

With `reflect`, a structure counts as having a target's shape if it has the shape of the target or of
its mirror image, as when assembled 2D structures can flip over in 3D. See `reflect_polyform` for what
that assumes of the species.

With `exact`, the targets are structures of `rules` themselves, as `implied_structure` builds them,
and only the set of exactly those is tried. Each has to be among the structures of `rules`, which
assembles it whenever it has fewer than `maxsize` particles, so a missing one throws. `reflect` must
then be false, and `single` changes nothing, since the set already takes one structure per target.

The sets with the same number of structures taken from each target's list are tried in parallel, and
once one is designable the rest are skipped and no larger sets are begun.
"""
function target_isdesignable(rules::BindingRules, targets::AbstractVector{<:Polyform}; maxsize, atol=1e-6,
                             single=false, reflect=false, exact=false)
    exact && reflect && throw(ArgumentError("reflect must be false when exact is true"))
    asys = AssemblySystem(rules, EntropyModel(TreeLike()); maxsize, verbose=false)
    if exact
        target_idxs = [find_structure(target, structures(asys)) for target in targets]
        all(idxs -> length(idxs) == 1, target_idxs) ||
            error("each exact target should be exactly one structure of the rules, but they are found $(length.(target_idxs)) times")
        idxs = sort!(unique(reduce(vcat, target_idxs)))
        return first(hull_lp(compositionmatrix(asys), idxs)) == idxs
    end

    target_idxs = [find_shape(target, structures(asys)) for target in targets]
    if reflect
        reflected_target_idxs = [find_shape(reflect_polyform(target), structures(asys)) for target in targets]
        target_idxs = [sort!(union(idxs, ridxs)) for (idxs, ridxs) in zip(target_idxs, reflected_target_idxs)]
    end
    any(isempty, target_idxs) && return false

    # Computed before the threads start, so that they share only this matrix, which none of them writes.
    M = compositionmatrix(asys)
    # Qualified, since Makie, loaded by plottargettree.jl, exports an `Atomic` of its own.
    found = Threads.Atomic{Bool}(false)

    # Number of structures taken from each target's list, with the smallest totals first.
    counts = Iterators.product((1:(single ? 1 : length(idxs)) for idxs in target_idxs)...)
    for nchosen in sort!(vec(collect(counts)); by=sum)
        parts = [_subsets(idxs, k) for (idxs, k) in zip(target_idxs, nchosen)]
        @threads :greedy for choice in Iterators.product(parts...)
            found[] && continue
            subset = unique(reduce(vcat, choice))
            isdesignable(M, subset; optimizer=Clarabel.Optimizer, atol) && (found[] = true)
        end
        found[] && return true
    end
    return false
end

"""
    _merges(m, n; enable_rotations)

Return every merge `(i, j, Δψ)` of `m` species with `n` sites each, in the order `generate_refinements`
makes them.
"""
_merges(m::Integer, n::Integer; enable_rotations) =
    [(i, j, Δψ) for i in 1:m for j in i+1:m for Δψ in (enable_rotations ? (0:n-1) : (0:0))]

"""
    _designable(rules::BindingRules, vmf::VertexMergedForm, targets, layouts; maxsize, single, exact, reflect=false)

Return `target_isdesignable` for `rules`, made from the seed by the merges of `vmf`: of the
structures `vmf` implies for `layouts` with `exact`, see `implied_structure`, and of the shapes of
`targets` without, with `single` passed on.
"""
function _designable(rules::BindingRules, vmf::VertexMergedForm, targets, layouts; maxsize, single, exact,
                     reflect=false)
    exact || return target_isdesignable(rules, targets; maxsize, single, reflect)
    implied = [implied_structure(rules, vmf, layout) for layout in layouts]
    return target_isdesignable(rules, implied; maxsize, exact)
end

"""
    _search_designs_target(seed::BindingRules, targets::AbstractVector{<:Polyform}; maxsize, maxpolys, greed, enable_rotations, verbose, single, isbounded_check, exact=false)

Return `(systems, network)` as `Crafts._search_designs`, but keeping only the refinements that are
bounded, still build every target in `targets`, and leave some set of structures with at least one of
each target's shape designable, and then, when `greed` is given, only the `greed` of those allowing
the fewest structures. `single` is passed on to `target_isdesignable`.

Each rule set is tracked with the `VertexMergedForm` of the merges that first made it from the seed.
With `exact`, the set checked for designability is instead the structures that form implies for the
targets, see `implied_structure`, which takes the seed to be `fully_addressable_designs` of `targets`.
Every species must have the same number of sites.
"""
function _search_designs_target(seed::BindingRules, targets::AbstractVector{<:Polyform};
                                maxsize, maxpolys, greed, enable_rotations,
                                verbose, single, isbounded_check, exact=false)
    ns = nsites(species(seed, 1))
    all(s -> nsites(s) == ns, species(seed)) ||
        throw(ArgumentError("every species must have the same number of sites"))
    exact && nspecies(seed) != sum(nparticles, targets) &&
        throw(ArgumentError("with exact, the seed must be the fully addressable design of the targets"))
    layouts = exact ? fully_addressable_layouts(targets) : nothing

    systems = typeof(seed)[seed]
    seen = Set(_canonicalforms(seed))
    system_network = Graph(1)

    # Plain vector as a FIFO: entries are only appended and consumed in order.
    queue = Tuple{Int,typeof(seed),VertexMergedForm}[(1, seed, VertexMergedForm(nspecies(seed), species(seed, 1)))]
    head = 1

    while head <= length(queue)
        nsys = length(systems)
        n, sys, vmf = queue[head]
        head += 1
        if verbose
            println("Evaluating system[$(nspecies(sys)), $(nbonds(sys))], nsys = $nsys, ",
                  "$(length(queue) - head + 1) in queue")
        end

        merges = _merges(nspecies(sys), ns; enable_rotations)
        new_systems = [merge_species(sys, i, j, Δψ) for (i, j, Δψ) in merges]
        new_vmfs = [merge_vertices(vmf, i, j, Δψ) for (i, j, Δψ) in merges]
        new_forms = _canonicalforms.(new_systems)
        unique_idxs = unique(i -> first(new_forms[i]), eachindex(new_forms))
        new_systems, new_vmfs, new_forms = new_systems[unique_idxs], new_vmfs[unique_idxs], new_forms[unique_idxs]

        fresh = [first(f) ∉ seen for f in new_forms]
        new_systems, new_vmfs, new_forms = new_systems[fresh], new_vmfs[fresh], new_forms[fresh]

        scores = zeros(length(new_systems))
        valids = zeros(Bool, length(new_systems))
        # :greedy hands out one refinement at a time, so the slow ones do not pile up on one thread.
        @threads :greedy for i in eachindex(new_systems)
            status, nstr, _ = enumerate_bounded(new_systems[i]; maxsize, maxpolys, isbounded_check, keep=false)
            valids[i], scores[i] = status == Bounded, -nstr
            # if verbose
            #     println("enumerate_bounded for $(i), $(valids[i]), $(scores[i]).")
            # end
            valids[i] && (valids[i] = _designable(new_systems[i], new_vmfs[i], targets, layouts; maxsize, single, exact))
            # if verbose
            #     println("target_isdesignable for $(i), $(valids[i]).")
            # end
        end
        new_systems, new_vmfs, new_forms, scores = new_systems[valids], new_vmfs[valids], new_forms[valids], scores[valids]

        ranking = sortperm(scores; rev=true)
        if !isnothing(greed)
            length(ranking) > greed && (ranking = ranking[1:greed])
        end
        new_systems, new_vmfs, new_forms = new_systems[ranking], new_vmfs[ranking], new_forms[ranking]

        for (j, (newsys, newvmf, newform)) in enumerate(zip(new_systems, new_vmfs, new_forms))
            push!(systems, newsys)
            push!(seen, newform...)
            push!(queue, (nsys + j, newsys, newvmf))

            add_vertex!(system_network)
            add_edge!(system_network, n, nsys + j)
        end
    end

    verbose && println("\n\nGeneration complete: generated $(length(systems)) systems.")
    return systems, system_network
end

"""
    _search_designs_target(seed::BindingRules, target::Polyform; kwargs...)

Search for the single target `target`, see the method taking a vector of targets.
"""
_search_designs_target(seed::BindingRules, target::Polyform; kwargs...) =
    _search_designs_target(seed, [target]; kwargs...)

"""
    fully_addressable_designs(targets::AbstractVector{<:Polyform}, particlespecies::ParticleSpecies)

Return the fully addressable designs of every target in `targets`, as `fully_addressable_design`,
side by side in one rule set, with species kept apart.

The species of each target are numbered after those of the ones before it, so with 4 particles in the
first target and 5 in the second, the second's become species 5 through 9, and its bonds are
renumbered to match. No bonds are added between the targets.
"""
function fully_addressable_designs(targets::AbstractVector{<:Polyform}, particlespecies::ParticleSpecies)
    rulesets = [fully_addressable_design(target, particlespecies) for target in targets]
    bondlist = Matrix{Int}(undef, 0, 4)
    offset = 0
    for rules in rulesets
        rows = [[a.species + offset, a.site, b.species + offset, b.site]
                for (sites1, sites2) in Roly.bonded_sites(rules) for a in sites1 for b in sites2]
        isempty(rows) || (bondlist = vcat(bondlist, permutedims(reduce(hcat, rows))))
        offset += nspecies(rules)
    end
    return BindingRules(bondlist, reduce(vcat, collect.(species.(rulesets))))
end

"""
    fully_addressable_layouts(targets::AbstractVector{<:Polyform})

Return, for each target in `targets`, how its particles became species of
`fully_addressable_designs(targets, …)`: a named tuple of `species`, particle `k` having become seed
species `species[k]`, and `bonds`, the target's bonds as rows `[particle, site, particle, site, twist]`,
as `Roly.todict` writes them.

A seed species keeps the site numbering of the particle it was made from, so the bonds also say how
the seed species fit together into the target.
"""
function fully_addressable_layouts(targets::AbstractVector{<:Polyform})
    offset = 0
    return map(targets) do target
        layout = (species=offset .+ (1:nparticles(target)), bonds=Roly.todict(target; rules=false)["bonds"])
        offset += nparticles(target)
        return layout
    end
end

"""
    implied_structure(rules::BindingRules, vmf::VertexMergedForm, layout)
    implied_structure(rules::BindingRules, place::AbstractVector{VertexAtRotation}, n::Integer, layout)

Return the structure of `rules` that the target of `layout`, one of `fully_addressable_layouts`,
becomes once the seed species are merged as `vmf` says, `rules` being the rule set those merges make.

Each particle is the merged species its seed species went into, turned so that its sites bond as the
target's did, see `placements`. The particles are in the target's order. A merge keeps every bond,
so `rules` assembles this structure.

The second method takes the placement of every seed species, as `placements` gives it, and the number
of sites `n` directly. The placement need not be that of a normalized form, so it can be that of a
form carried into the numbering of a rule set isomorphic to its own.
"""
implied_structure(rules::BindingRules, vmf::VertexMergedForm, layout) =
    implied_structure(rules, placements(vmf), vmf.nsites, layout)

function implied_structure(rules::BindingRules, place::AbstractVector{VertexAtRotation}, n::Integer, layout)
    seed = place[layout.species]
    rows = [[a, mod1(sa - seed[a].rotation, n), b, mod1(sb - seed[b].rotation, n), t]
            for (a, sa, b, sb, t) in layout.bonds]
    d = Dict{String,Any}("species" => [s.vertex for s in seed], "bonds" => rows)
    return Roly.fromdict(Polyform, d; rules)
end

# Every way the target of `layout` lies in the structure `p`, of species with `n` sites each: for each,
# the species of `p` and the rotation, as `placements` gives them, that each target particle became.
# Grown breadth first along the target's bonds from its first particle, tried in every particle of `p`
# at every rotation. A target particle bonding at site `s` where its particle of `p` bonds at `s′`
# is at rotation `s - s′`.
function _layoutmatches(p::Polyform, layout, n::Integer)
    d = Roly.todict(p; rules=false)
    spcs = Int.(d["species"])
    m = length(layout.species)
    matches = Vector{Vector{NTuple{2,Int}}}()
    length(spcs) == m || return matches

    partner = Dict{NTuple{2,Int},NTuple{2,Int}}()
    for (a, sa, b, sb) in d["bonds"]
        partner[(a, sa)] = (b, sb)
        partner[(b, sb)] = (a, sa)
    end
    neighbors = [NTuple{3,Int}[] for _ in 1:m]
    for (a, sa, b, sb) in layout.bonds
        push!(neighbors[a], (sa, b, sb))
        push!(neighbors[b], (sb, a, sa))
    end

    for q in 1:m, r in 0:(n - 1)
        # `image[a]` is the particle of `p` target particle `a` lies in and its rotation, (0, 0) if not yet known.
        image = fill((0, 0), m)
        image[1] = (q, r)
        used = falses(m)
        used[q] = true
        queue = [1]
        head = 1
        ok = true
        while ok && head <= length(queue)
            a = queue[head]
            head += 1
            qa, ra = image[a]
            for (sa, b, sb) in neighbors[a]
                hit = get(partner, (qa, mod1(sa - ra, n)), nothing)
                isnothing(hit) && (ok = false; break)
                qb, sb′ = hit
                rb = mod(sb - sb′, n)
                if image[b] == (0, 0)
                    used[qb] && (ok = false; break)
                    image[b] = (qb, rb)
                    used[qb] = true
                    push!(queue, b)
                elseif image[b] != (qb, rb)
                    ok = false
                    break
                end
            end
        end
        ok && all(used) && push!(matches, [(spcs[q′], r′) for (q′, r′) in image])
    end
    return unique!(matches)
end

"""
    extract_vmfs(rules::BindingRules, strs::AbstractVector{<:Polyform}, layouts)
    extract_vmfs(rules::BindingRules, p::Polyform, layout)

Return every `VertexMergedForm` `vmf` with `implied_structure(rules, vmf, layouts[t])` the structure
`strs[t]` for every target `t`, so the inverse of `implied_structure`, `layouts` being the
`fully_addressable_layouts` of all the targets and `strs` one structure of `rules` for each.

Each structure is matched to its target particle by particle: if target particle `a`, which is seed
species `layouts[t].species[a]`, lies in a particle of `strs[t]` of species `k`, bonding at site `s′`
where the target bonds at site `s`, that seed species was merged into species `k` at rotation `s - s′`.
A target with symmetries can lie in its structure in several ways, so every way is tried, and more than
one form can come back.

Only the forms that describe `rules` with its own numbering are kept, as the merges of the search leave
them: species `k` of `rules` is vertex `k`, so the vertices come in the order of their smallest seed
species, and each species keeps the frame of that seed species, at rotation zero. So seed species 1 is
always species 1 of `rules`, upright. Each form kept is checked by rebuilding every structure with
`implied_structure`. The structures must between them use every species of `rules`, since nothing
fixes a form's vertex otherwise.
"""
function extract_vmfs(rules::BindingRules, strs::AbstractVector{<:Polyform}, layouts)
    length(strs) == length(layouts) ||
        throw(ArgumentError("expected one structure per layout, got $(length(strs)) and $(length(layouts))"))
    n = nsites(species(rules, 1))
    all(s -> nsites(s) == n, species(rules)) ||
        throw(ArgumentError("every species must have the same number of sites"))
    used = Set(i for p in strs for i in Roly.todict(p; rules=false)["species"])
    used == Set(1:nspecies(rules)) ||
        throw(ArgumentError("the structures use species $(sort!(collect(used))) of the $(nspecies(rules)) of the rules"))
    N = sum(l -> length(l.species), layouts)
    sort!(reduce(vcat, collect.(l.species for l in layouts))) == 1:N ||
        throw(ArgumentError("the layouts must be the fully_addressable_layouts of all the targets"))

    found = VertexMergedForm[]
    for choice in Iterators.product((_layoutmatches(p, l, n) for (p, l) in zip(strs, layouts))...)
        place = Vector{NTuple{2,Int}}(undef, N)
        for (l, match) in zip(layouts, choice)
            place[l.species] .= match
        end
        # Seed species in increasing order, so each vertex comes out sorted, its smallest first.
        vertices = [NTuple{2,Int}[] for _ in 1:nspecies(rules)]
        for (s, (k, r)) in enumerate(place)
            push!(vertices[k], (s, r))
        end
        all(v -> last(first(v)) == 0, vertices) || continue
        issorted(vertices; by=v -> first(first(v))) || continue

        vmf = VertexMergedForm(vertices, n)
        all(structureid(implied_structure(rules, vmf, l)) == structureid(p) for (p, l) in zip(strs, layouts)) ||
            continue
        vmf in found || push!(found, vmf)
    end
    return found
end

extract_vmfs(rules::BindingRules, p::Polyform, layout) = extract_vmfs(rules, [p], [layout])

"""
    create_designs_target(targets::AbstractVector{<:Polyform}, particlespecies; maxsize, maxpolys, greed=nothing, enable_rotations=true, verbose=false, single=false, isbounded_check=true, exact=false)

Return `(systems, network)` as `create_designs`, but only through rule sets under which every target
in `targets` stays designable together, as in `target_isdesignable`. `greed` then keeps that many of
the designable children of each rule set, preferring those that allow the fewest structures. With
`single`, designability is only checked for sets of one structure per target shape. With `exact`,
designability is checked for the structures the merges imply, see `_search_designs_target`.

The seed is `fully_addressable_designs(targets, particlespecies)`, so no two targets share a species.
"""
function create_designs_target(targets::AbstractVector{<:Polyform}, particlespecies::ParticleSpecies;
                               maxsize::Integer,
                               maxpolys::Integer,
                               greed::Union{Integer,Nothing}=nothing,
                               enable_rotations=true,
                               verbose=false,
                               single=false,
                               isbounded_check=true,
                               exact=false)
    seed = fully_addressable_designs(targets, particlespecies)
    return _search_designs_target(seed, targets; maxsize, maxpolys, greed, enable_rotations, verbose, single, isbounded_check, exact)
end

"""
    create_designs_target(target::Polyform, particlespecies; kwargs...)

Search for the single target `target`, see the method taking a vector of targets.
"""
create_designs_target(target::Polyform, particlespecies::ParticleSpecies; kwargs...) =
    create_designs_target([target], particlespecies; kwargs...)

# ------ The following functions are for analysis/investigative help.

"""
    lowest_on_level(rules, n, greed; counts=nothing)

Return the `greed` rule sets in `rules` with `n` species that allow the fewest structures, or all of
them if there are fewer, from fewest structures up.

The numbers of structures are `counts`, one per rule set of `rules`, when given, as the `nstructures`
the search of designabletargettree_vmf.jl returns, and are otherwise enumerated, `polyenum(rules).n`.

Ties keep the order of `rules`.
"""
function lowest_on_level(rules::AbstractVector{<:BindingRules}, n::Integer, greed::Integer; counts=nothing)
    isnothing(counts) || length(counts) == length(rules) ||
        throw(ArgumentError("expected one count per rule set, got $(length(counts)) for $(length(rules))"))
    onlevel = findall(r -> nspecies(r) == n, rules)
    level = rules[onlevel]
    if isnothing(counts)
        ps = zeros(Int, length(level))
        @threads for i in eachindex(level)
            ps[i] = polyenum(level[i]).n
        end
    else
        ps = counts[onlevel]
    end
    ranking = sortperm(ps)
    return level[ranking[1:min(greed, length(ranking))]]
end
