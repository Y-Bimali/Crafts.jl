### Representation of a `BindingRules` relative to an initial one, as the result of merging species of
### the initial rules, as `merge_species` and `generate_refinements` in bindingruledesign.jl do.

"""
    SpeciesAtRotation

Species `species` of the initial rules, at rotation `rotation` relative to the reference species of the
vertex it was merged into.
"""
const SpeciesAtRotation = @NamedTuple{species::Int, rotation::Int}

"""
    VertexAtRotation

Vertex `vertex` of one form, at rotation `rotation`, as `get_map_from_perm` returns it for a vertex of
another.
"""
const VertexAtRotation = @NamedTuple{vertex::Int, rotation::Int}

"""
    VertexMergedForm

Rule set described by which species of an initial rule set have been merged together, and at which
rotations, for species that all carry `nsites` binding sites.

Each vertex is a vector of `SpeciesAtRotation`, rotations taken relative to the vertex's reference
species and lying in `0:nsites-1`. Every species `1:N` of the initial rules appears exactly once, `N`
being the total number of entries. The entries of a vertex are sorted by species, and the first one,
the reference, always has rotation zero. The vertices are sorted by their reference species, so vertex
`k` corresponds to species `k` of the merged rules.

Forms share vertex vectors with the forms they were merged from, so a form's vertex vectors are never
modified in place: build a new form instead.
"""
struct VertexMergedForm
    vertices::Vector{Vector{SpeciesAtRotation}}
    nsites::Int

    function VertexMergedForm(vertices::Vector{Vector{SpeciesAtRotation}}, nsites::Integer)
        nsites >= 1 || throw(ArgumentError("species need at least one binding site, got $nsites"))
        all(!isempty, vertices) || throw(ArgumentError("vertices must not be empty"))
        N = sum(length, vertices; init=0)
        seen = falses(N)
        for v in vertices, e in v
            1 <= e.species <= N && !seen[e.species] ||
                throw(ArgumentError("the species must be 1:$N, each appearing exactly once"))
            seen[e.species] = true
        end
        all(v -> first(v).rotation == 0, vertices) ||
            throw(ArgumentError("the first species of every vertex must have rotation zero"))
        all(v -> all(e -> 0 <= e.rotation < nsites, v), vertices) ||
            throw(ArgumentError("rotations must lie in 0:$(nsites - 1)"))
        all(v -> issorted(v; by=e -> e.species, lt=<=), vertices) ||
            throw(ArgumentError("species within a vertex must be strictly increasing"))
        issorted(vertices; by=v -> first(v).species, lt=<=) ||
            throw(ArgumentError("vertices must be strictly increasing in their first species"))
        return new(vertices, nsites)
    end
end

# Forms are normalized on construction, so two describe the same merge exactly when their contents
# agree. Without these, `==` and `hash` would compare the vertex vectors by identity.
Base.:(==)(a::VertexMergedForm, b::VertexMergedForm) = a.nsites == b.nsites && a.vertices == b.vertices
Base.hash(vmf::VertexMergedForm, h::UInt) = hash(vmf.vertices, hash(vmf.nsites, hash(:VertexMergedForm, h)))

"""
    texstring(vmf::VertexMergedForm)

Return `vmf` as LaTeX math, each vertex in brackets and each species with its rotation as a subscript,
so the form with vertices `[[(1, 0)], [(2, 0), (3, 2)]]` gives `"[1_{0}],[2_{0},3_{2}]"`.

The string is a plain `String` without `\$` delimiters, so it can be joined with other math before being
wrapped once, as `latexstring(texstring(vmf))` from LaTeXStrings, or Makie, does.
"""
texstring(vmf::VertexMergedForm) =
    join(("[" * join(("$(e.species)_{$(e.rotation)}" for e in v), ",") * "]" for v in vmf.vertices), ",")

"""
    VertexMergedForm(vertices, nsites::Integer)

Build a form from vertices given as plain `(species, rotation)` tuples, as in
`VertexMergedForm([[(1, 0), (3, 3)], [(2, 0)]], 4)`.
"""
VertexMergedForm(vertices::AbstractVector{<:AbstractVector{<:Tuple{Integer,Integer}}}, nsites::Integer) =
    VertexMergedForm([SpeciesAtRotation.(v) for v in vertices], nsites)

"""
    VertexMergedForm(n::Integer, species::ParticleSpecies)

Return the initial form on `n` copies of `species`, in which no species have been merged.
"""
VertexMergedForm(n::Integer, species::ParticleSpecies) =
    VertexMergedForm([[SpeciesAtRotation((a, 0))] for a in 1:n], nsites(species))

"""
    merge_vertices(vmf::VertexMergedForm, i, j, Δψ)

Return the form obtained by merging vertex `j` of `vmf` into vertex `i`, rotated by `Δψ` sites.
Requires `i < j`.

Follows the convention of `merge_species`, so a species at rotation `b` within vertex `j` ends up at
rotation `b + Δψ` within the merged vertex, modulo the number of sites.
"""
function merge_vertices(vmf::VertexMergedForm, i::Integer, j::Integer, Δψ::Integer)
    i < j || throw(ArgumentError("expected i < j, got i = $i and j = $j"))
    n = vmf.nsites

    vertices = copy(vmf.vertices)
    rotated_j = [SpeciesAtRotation((e.species, mod(e.rotation + Δψ, n))) for e in vertices[j]]
    vertices[i] = sort!([vertices[i]; rotated_j]; by=e -> e.species)
    deleteat!(vertices, j)
    return VertexMergedForm(vertices, n)
end

"""
    placements(vmf::VertexMergedForm)

Return a vector of `VertexAtRotation` whose `s`th entry `(vertex=k, rotation=r)` says species `s` of
the initial rules lies in vertex `k` of `vmf` at rotation `r`.

By the convention of `merge_vertices`, site `k` of the merged species is site `mod1(k + r, n)` of
initial species `s`, so site `q` of `s` is site `mod1(q - r, n)` of the merged species, where `n` is
the number of sites per species.
"""
function placements(vmf::VertexMergedForm)
    place = Vector{VertexAtRotation}(undef, sum(length, vmf.vertices; init=0))
    for (k, v) in enumerate(vmf.vertices), e in v
        place[e.species] = VertexAtRotation((k, e.rotation))
    end
    return place
end

"""
    isdescendable(a::VertexMergedForm, b::VertexMergedForm)

Return whether `a` is obtainable from `b` by one or more merges.

This is reachability by merges alone, not ancestry in a search tree: a search that prunes or
deduplicates may never reach `a` from `b` even when this returns `true`.

That is the case exactly when `a` has fewer vertices than `b` over the same initial species, every
vertex of `b` lies within a single vertex of `a`, and the rotations `a` gives that vertex's species,
taken relative to its first species, are the ones `b` gives them. Returns as soon as one of these
fails.
"""
function isdescendable(a::VertexMergedForm, b::VertexMergedForm)
    a.nsites == b.nsites || return false
    length(a.vertices) < length(b.vertices) || return false
    N = sum(length, a.vertices; init=0)
    N == sum(length, b.vertices; init=0) || return false
    return _withinvertices(_locate(a, N)..., b)
end

# Where each initial species sits in `a`, its vertex and its rotation, so each vertex of another form is
# checked against `a` in a single pass. `a` covers exactly the species 1:N, so every entry gets filled.
function _locate(a::VertexMergedForm, N::Integer)
    avertex = Vector{Int}(undef, N)
    arotation = Vector{Int}(undef, N)
    for (k, v) in enumerate(a.vertices), e in v
        avertex[e.species] = k
        arotation[e.species] = e.rotation
    end
    return avertex, arotation, a.nsites
end

# Whether every vertex of `b` lies within a single vertex of the form `_locate` gave `avertex` and
# `arotation` of, at the rotations `b` gives its species relative to the first.
function _withinvertices(avertex::Vector{Int}, arotation::Vector{Int}, n::Int, b::VertexMergedForm)
    for v in b.vertices
        ref = first(v).species
        k = avertex[ref]
        for e in v
            avertex[e.species] == k || return false
            mod(arotation[e.species] - arotation[ref], n) == e.rotation || return false
        end
    end
    return true
end

# The largest number of initial species `pairmask` covers: their pairs, 120, fit in 128 bits.
const PAIRMASK_SPECIES = 16

"""
    pairmask(vmf::VertexMergedForm)

Return a `UInt128` with a bit set for each pair of initial species sharing a vertex of `vmf`, which
must have at most 16 initial species: the bit of species `s < t` is `(t - 1) * (t - 2) ÷ 2 + s - 1`,
whatever their number. `AncestorSet` keeps larger forms' pairs in several words, see `_pairwords`.

Merges only ever join vertices, so a form `a` with the same initial species as `b` has every vertex of
`b` within a single vertex of its own exactly when `pairmask(b) & ~pairmask(a) == 0`.
"""
function pairmask(vmf::VertexMergedForm)
    mask = UInt128(0)
    for v in vmf.vertices, j in eachindex(v), i in firstindex(v):j-1
        s, t = v[i].species, v[j].species
        t <= PAIRMASK_SPECIES || throw(ArgumentError("pairmask covers at most $PAIRMASK_SPECIES species"))
        mask |= UInt128(1) << ((t - 1) * (t - 2) ÷ 2 + s - 1)
    end
    return mask
end

"""
    AncestorSet()

A set of forms over the same initial species, all with the same number of sites, to ask of a form
whether it descends from any of them: `push!` a form, then `hasancestor(set, a)` returns
`any(b -> isdescendable(a, b), forms)`.

It keeps each form's `pairmask`, so most forms are ruled out with a single AND, and a form asked about
has its species located once rather than once per form, which is what makes `hasancestor` fast on long
sets. Forms of more than 16 initial species keep their pairs in `_pairwords` instead, several words a
form, compared word by word.
"""
struct AncestorSet
    forms::Vector{VertexMergedForm}
    masks::Vector{UInt128}
    words::Vector{UInt64}
end
AncestorSet() = AncestorSet(VertexMergedForm[], UInt128[], UInt64[])

Base.length(set::AncestorSet) = length(set.forms)
Base.isempty(set::AncestorSet) = isempty(set.forms)

function Base.push!(set::AncestorSet, b::VertexMergedForm)
    N = sum(length, b.vertices; init=0)
    if !isempty(set.forms)
        first(set.forms).nsites == b.nsites && _nspecies(set) == N ||
            throw(ArgumentError("the forms of an AncestorSet must share their initial species and sites"))
    end
    push!(set.forms, b)
    N <= PAIRMASK_SPECIES ? push!(set.masks, pairmask(b)) : append!(set.words, _pairwords(b, _nwords(N)))
    return set
end

# The number of words `_pairwords` takes for `N` initial species.
_nwords(N::Integer) = cld(N * (N - 1) ÷ 2, 64)

# The pairs of initial species sharing a vertex of `vmf`, as `pairmask` places them, over `W` words: bit
# `p` in word `p ÷ 64 + 1`, at `p % 64`. For forms of more than 16 initial species.
function _pairwords(vmf::VertexMergedForm, W::Integer)
    words = zeros(UInt64, W)
    for v in vmf.vertices, j in eachindex(v), i in firstindex(v):j-1
        s, t = v[i].species, v[j].species
        p = (t - 1) * (t - 2) ÷ 2 + s - 1
        words[p >> 6 + 1] |= UInt64(1) << (p & 63)
    end
    return words
end

_nspecies(set::AncestorSet) = sum(length, first(set.forms).vertices; init=0)

"""
    hasancestor(set::AncestorSet, a::VertexMergedForm)

Return whether `a` descends from some form of `set`, that is `isdescendable(a, b)` for some `b` in it.
"""
function hasancestor(set::AncestorSet, a::VertexMergedForm)
    isempty(set.forms) && return false
    N = sum(length, a.vertices; init=0)
    first(set.forms).nsites == a.nsites && N == _nspecies(set) || return false
    N > PAIRMASK_SPECIES && return _hasancestor_words(set, a, N)
    mask = pairmask(a)
    avertex, arotation, n = _locate(a, N)
    nvertices = length(a.vertices)
    forms, masks = set.forms, set.masks
    @inbounds for k in eachindex(forms, masks)
        masks[k] & ~mask == 0 || continue
        b = forms[k]
        nvertices < length(b.vertices) && _withinvertices(avertex, arotation, n, b) && return true
    end
    return false
end

# `hasancestor` for forms of more than 16 initial species: each form's words are compared in turn, the
# first word with a pair `a` lacks ruling it out.
function _hasancestor_words(set::AncestorSet, a::VertexMergedForm, N::Integer)
    W = _nwords(N)
    mask = _pairwords(a, W)
    avertex, arotation, n = _locate(a, N)
    nvertices = length(a.vertices)
    forms, words = set.forms, set.words
    @inbounds for k in eachindex(forms)
        base = (k - 1) * W
        all(w -> words[base+w] & ~mask[w] == 0, 1:W) || continue
        b = forms[k]
        nvertices < length(b.vertices) && _withinvertices(avertex, arotation, n, b) && return true
    end
    return false
end

"""
    project_form(vmf::VertexMergedForm, species::AbstractVector{<:Integer})

Return the form `vmf` makes of the initial species `species` alone, species `species[k]` becoming
species `k`: each vertex keeps the entries of those species, turned so its new first one is at rotation
zero, and vertices left empty are dropped. `species` may be in any order.

The rules of the projection are those of `vmf` restricted to the sites of those species, so they allow a
subset of the structures `vmf`'s rules allow, relabeled.
"""
function project_form(vmf::VertexMergedForm, species::AbstractVector{<:Integer})
    newindex = zeros(Int, sum(length, vmf.vertices; init=0))
    for (k, s) in enumerate(species)
        newindex[s] == 0 || throw(ArgumentError("species $s is listed twice"))
        newindex[s] = k
    end
    n = vmf.nsites
    verts = Vector{SpeciesAtRotation}[]
    for v in vmf.vertices
        w = [SpeciesAtRotation((newindex[e.species], e.rotation)) for e in v if newindex[e.species] != 0]
        isempty(w) && continue
        sort!(w; by=e -> e.species)
        r0 = first(w).rotation
        push!(verts, [SpeciesAtRotation((e.species, mod(e.rotation - r0, n))) for e in w])
    end
    return VertexMergedForm(sort!(verts; by=v -> first(v).species), n)
end

"""
    get_map_from_perm(vmf1::VertexMergedForm, vmf2::VertexMergedForm, perm1, perm2)

Return a vector of `VertexAtRotation` whose `x`th entry `(vertex=y, rotation=z)` means vertex `x` of
`vmf2` is vertex `y` of `vmf1` at rotation `z`, so that site `k` of `y` is site `mod1(k + z, n)` of
`x`, where `n` is the number of sites per species.

The map takes the vertices of `vmf2`, the second argument, to those of `vmf1`, the first. So the map
taking the vertices of a form `a` to those of a form `b` is `get_map_from_perm(b, a, perm_b, perm_a)`,
the direction to carry a form into the numbering of an isomorphic one.

`perm1` and `perm2` are the permutations `canonize!` returns for `graphrep` of the rule sets the two
forms describe, which must be isomorphic. Vertex `k` of either canonical graph is vertex `perm[k]` of
the original, so original vertices with the same canonical position correspond.

Assumes the layout `graphrep` gives a `BindingRules` with one color per site: vertex
`(s - 1) * n + k` is site `k` of species `s`, and species `s` is vertex `s` of the form.
"""
function get_map_from_perm(vmf1::VertexMergedForm, vmf2::VertexMergedForm,
                           perm1::AbstractVector{<:Integer}, perm2::AbstractVector{<:Integer})
    m = length(vmf2.vertices)
    length(vmf1.vertices) == m && vmf1.nsites == vmf2.nsites ||
        throw(ArgumentError("isomorphic forms must have the same number of vertices and sites"))
    n = vmf2.nsites

    canonpos2 = invperm(perm2)
    return map(1:m) do x
        # Site 1 of vertex x is enough, the rest of its cycle follows by rotation.
        v1 = perm1[canonpos2[(x - 1) * n + 1]]
        y, site = divrem(v1 - 1, n) .+ 1
        return VertexAtRotation((y, mod(1 - site, n)))
    end
end

"""
    TargetSymmetry

A symmetry of the targets of a fully addressable seed, as it acts on the seed's species: seed species
`a` goes onto seed species `perm[a]`, with its site `s` landing on site `mod1(s - turn[a], n)`, or, if
`flip`, on site `mod1(2 - s - turn[a], n)`, which reverses the site cycle, `n` being the number of
sites per species.
"""
struct TargetSymmetry
    perm::Vector{Int}
    turn::Vector{Int}
    flip::Bool
end

"""
    apply_symmetry(g::TargetSymmetry, vmf::VertexMergedForm)

Return the form describing the design of `vmf` carried along the symmetry `g` of the targets. It merges
seed species `g.perm[a]` and `g.perm[b]` exactly when `vmf` merges `a` and `b`, and its rules are those
of `vmf` relabeled, or their mirror image if `g.flip`, with the structures the one implies for the
targets going onto those the other implies.

Seed species `a` at rotation `r` in a vertex of `vmf` puts `g.perm[a]` at rotation `r - g.turn[a]` in
the same vertex, or `-r - g.turn[a]` for a flip, before the vertices are normalized again. A shift
common to a whole vertex drops out in normalizing, as does the offset of the reflection.
"""
function apply_symmetry(g::TargetSymmetry, vmf::VertexMergedForm)
    n = vmf.nsites
    length(g.perm) == sum(length, vmf.vertices; init=0) ||
        throw(ArgumentError("the symmetry acts on $(length(g.perm)) species, the form has $(sum(length, vmf.vertices))"))
    verts = [SpeciesAtRotation[] for _ in vmf.vertices]
    for (a, (k, r)) in enumerate(placements(vmf))
        push!(verts[k], SpeciesAtRotation((g.perm[a], mod((g.flip ? -r : r) - g.turn[a], n))))
    end
    for v in verts
        sort!(v; by=e -> e.species)
        r0 = first(v).rotation
        v .= [SpeciesAtRotation((e.species, mod(e.rotation - r0, n))) for e in v]
    end
    sort!(verts; by=v -> first(v).species)
    return VertexMergedForm(verts, n)
end

"""
    orbit(vmf::VertexMergedForm, symmetries)

Return the forms the symmetries `symmetries` take `vmf` to, without repeats and in order, so `vmf` first
when the identity is.
"""
orbit(vmf::VertexMergedForm, symmetries) = unique([apply_symmetry(g, vmf) for g in symmetries])

# A total order on forms, lexicographic in their vertices, so that an orbit has a smallest form to
# stand for it, as `minimum(orbit(vmf, symmetries))`.
_vmfkey(vmf::VertexMergedForm) = (vmf.nsites, [[(e.species, e.rotation) for e in v] for v in vmf.vertices])
Base.isless(a::VertexMergedForm, b::VertexMergedForm) = isless(_vmfkey(a), _vmfkey(b))
