### Hasse diagram of the designability cone of an assembly system.
###
### A set S of structures is designable, in the sense of `lineardesign`/`isdesignable`, when some ξ
### puts every structure of S at zero excess free energy and every other structure below it:
### M[S, :] * ξ == 0 and M[others, :] * ξ < 0, with M = compositionmatrix(asys). Such a ξ is a
### supporting hyperplane of the cone C = pos(rows of M), so the designable sets are exactly the faces
### of C, each face standing for every structure whose row lies on it. The face lattice of C, ordered
### by inclusion, is the designability hierarchy: the apex is the empty set, the rays are the
### structures designable on their own, and C itself is the set of all structures.
###
### The lattice is polymake's own HASSE_DIAGRAM. The structures on each face are read off one
### facet × structure incidence matrix rather than by testing membership face by face, which also
### catches structures whose rows are not extremal rays, and duplicate rows, which polymake drops.
###
### Cost is dominated by the number of faces, about 20 µs per face, and that number is exponential in
### the worst case: when the rows of M are linearly independent every subset is a face, 2^n of them.
###
### Needs Oscar, which the scripts environment has: run with `julia --project=scripts` from Crafts.jl.

using Crafts, Roly
# Both only imported, and qualified throughout: Oscar exports many names that Graphs, Makie and JLD2
# export too (add_edge!, edges, save, load, …), which would clash wherever this file is included.
import Oscar, Graphs

"""
    designability_hasse(M::AbstractMatrix{<:Integer})
    designability_hasse(asys::AssemblySystem)

Return `(H, designable, ranks)` for the face lattice of the cone spanned by the rows of `M`.

  - `H`: `Graphs.SimpleDiGraph` with an edge `i → j` whenever face `j` covers face `i`
  - `designable[i]`: indices (rows of `M`) of the structures on face `i`, the designable set it is
  - `ranks[i]`: dimension of face `i`, from 0 for the apex (the empty set) to `dim` of the cone

Node 1 is the apex and the last node is the whole cone.
"""
function designability_hasse(M::AbstractMatrix{<:Integer})
    C = Oscar.positive_hull(M)

    # Facets as a ⋅ x ≤ 0. Every row satisfies the cone's linear span equations, so the facets alone
    # decide which face a row lies on, even when the cone is not full-dimensional.
    A  = Matrix{Oscar.QQFieldElem}(Oscar.linear_inequality_matrix(Oscar.facets(C)))
    R  = Matrix{Oscar.QQFieldElem}(reduce(vcat, permutedims.(collect.(Oscar.rays(C)))))
    RF = iszero.(A * permutedims(R))           # facet × ray: the ray lies on the facet
    SF = iszero.(A * permutedims(Oscar.QQ.(M)))      # facet × structure: the structure lies on the facet

    HD  = Oscar.pm_object(C).HASSE_DIAGRAM
    dec = HD.DECORATION
    g   = Oscar.Graph{Oscar.Directed}(HD.ADJACENCY)
    n   = Oscar.n_vertices(g)

    designable = Vector{Vector{Int}}(undef, n)
    ranks = Vector{Int}(undef, n)
    for i in 1:n
        rs = Int.(collect(Oscar.Polymake.decoration_face(dec[i]))) .+ 1   # polymake counts rays from 0
        ranks[i] = Oscar.Polymake.decoration_rank(dec[i])
        # A face lies on exactly the facets containing all its rays; the apex lies on every facet.
        onfacets = isempty(rs) ? trues(size(A, 1)) : vec(all(view(RF, :, rs); dims=2))
        designable[i] = findall(vec(all(view(SF, onfacets, :); dims=1)))
    end

    H = Graphs.SimpleDiGraph(n)
    for e in Oscar.edges(g)
        Graphs.add_edge!(H, Oscar.src(e), Oscar.dst(e))
    end
    return H, designable, ranks
end

designability_hasse(asys::AssemblySystem) = designability_hasse(compositionmatrix(asys))

"""
    rules_hasse(rules::BindingRules; maxsize=Inf, model=EntropyModel(TreeLike()), verbose=true)

Return `(strs, H, designable, ranks)`: the structures of `rules`, as `structures` gives them, and the
outputs of [`designability_hasse`](@ref) for them, so that `strs[designable[i]]` are the structures
on face `i`.

The entropy model does not enter designability; it is only needed to build the `AssemblySystem`.
With `verbose`, a warning reports an enumeration stopped short by `maxsize`, in which case the
diagram is that of the truncated system.
"""
function rules_hasse(rules::BindingRules; maxsize=Inf, model=EntropyModel(TreeLike()), verbose=true)
    asys = AssemblySystem(rules, model; maxsize, verbose)
    strs = structures(asys)   # first, so the cached composition matrix is built from this ordering
    return (strs, designability_hasse(asys)...)
end
