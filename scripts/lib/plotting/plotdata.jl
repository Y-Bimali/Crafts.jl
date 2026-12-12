### Transformations of search data shared by several plots. Defines functions only, so any plotting file can
### include it.

"""
    multiplicities(points)

Return a `Dict` from each distinct element of `points` to the number of times it occurs there.
"""
function multiplicities(points)
    counts = Dict{eltype(points),Int}()
    foreach(p -> counts[p] = get(counts, p, 0) + 1, points)
    return counts
end

"""
    network_to_tree(network::SimpleDiGraph)

Return the tree, as a `SimpleGraph` on the same vertices, linking each system of `network`, as
`_search_designs_target_vmf` returns it, to its first parent only, the parent of lowest vertex number,
which is the first to have generated it. Every parent precedes its children, and the seed is vertex 1.
"""
function network_to_tree(network::SimpleDiGraph)
    tree = SimpleGraph(nv(network))
    for v in 1:nv(network)
        ins = inneighbors(network, v)
        isempty(ins) || add_edge!(tree, minimum(ins), v)
    end
    return tree
end

# Each system's first parent, by node, 0 for the seed, from `r`, a search's `compact_output`: its
# `firstparent`, a system's number among the expanded ones; as `_firstparents` of lib/store.jl, without Crafts.
function stored_firstparents(r)
    nodes = findall(r.expanded)
    return [p == 0 ? 0 : nodes[p] for p in r.firstparent]
end

"""
    system_nspecies(r)

The species count of each system of `r`, a search's `compact_output`: the seed's `nseed`, and every other
system's one less than its parents', which are one level up.
"""
function system_nspecies(r)
    nspecies = zeros(Int, length(r.expanded))
    nspecies[1] = r.nseed
    # Every system comes after its parents.
    for (child, parent) in enumerate(stored_firstparents(r))
        child == 1 || (nspecies[child] = nspecies[parent] - 1)
    end
    return nspecies
end
