### Targets and the forms that describe rule sets merged from their seed: the seed and how the targets
### lie in it, the structure a form implies for each target, the targets' symmetries, and rule sets
### rebuilt from forms.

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

`strs` is assumed sorted by number of particles, as `enumerate_bounded` returns it, so the scan stops
once the structures grow past `p`.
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

# The position of the one structure of `strs` that is `p`.
function _findone(p, strs)
    idxs = find_structure(p, strs)
    length(idxs) == 1 || error("an exact target should be one structure of the rules, found $(length(idxs))")
    return only(idxs)
end

"""
    _merges(m, n; enable_rotations)

Return every merge `(i, j, Δψ)` of `m` species with `n` sites each, in the order `generate_refinements`
makes them.
"""
_merges(m::Integer, n::Integer; enable_rotations) =
    [(i, j, Δψ) for i in 1:m for j in i+1:m for Δψ in (enable_rotations ? (0:n-1) : (0:0))]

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

# ------ Symmetries of the targets

# `layout` with every site `k` of `n` reflected to `mod1(2 - k, n)`: the layout of the mirror image, for
# species that are mirror symmetric under that relabeling, as regular polygons are.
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

"""
    FormSystems(seed, vmfs)

The rule sets of a search's systems as a vector, each made from the first of its forms in `vmfs` by
`rules_from_vmf` when it is asked for, rather than kept: kept, they took most of a search's memory, about
30 KB a system against under 2 KB for its forms. `vmfs` is the output's own, so the vector grows as the
search outputs systems. Its species are numbered as the search numbered them, its bond colors perhaps
otherwise. A system's number of species, `length(first(vmfs[i]).vertices)`, needs no rule set.
"""
struct FormSystems{R<:BindingRules} <: AbstractVector{R}
    seed::R
    vmfs::Vector{Vector{VertexMergedForm}}
end
Base.size(s::FormSystems) = (length(s.vmfs),)
Base.IndexStyle(::Type{<:FormSystems}) = IndexLinear()
Base.getindex(s::FormSystems, i::Int) = rules_from_vmf(s.seed, first(s.vmfs[i]))
