### Compares the searches regenerate_vmf_searches.jl ran with the search of
### explore/designabletargettree_vmf.jl, N, in data/search-trees, with the legacy `create_designs_target`
### searches, O, in data/explore/legacy: cdtres-tetrominoes, cdtres-pentominoes, cdtres-eightshape and
### tetro-pairs. Only targets with a legacy tree are compared, so of the pairs only the 7 the legacy
### tetro-pairs holds; the others N has are listed as having none. For each target, on the
### lowest level of each, the level of the rule sets with the fewest species:
### 1. both lowest levels have the same number of species,
### 2. the fewest bonds of a rule set there is the same in both,
### 3. every rule set of O there has one of N there that is isomorphic to a subgraph of it, its bonds,
###    once its species are relabeled and turned, and possibly all mirrored, being some of the O rule
###    set's, so that no rule set O found is missed by N but for bonds N could leave out.
### The eight shape's `ms100mp3kordered` is compared with N's `ms100mp3k`, from the same parameters.
### Targets N has not reached yet are listed as missing.
###
### Run from Crafts.jl, in the REPL, after or alongside regenerate_vmf_searches.jl:
###     julia --project=scripts
###     julia> include("scripts/run/compare_vmf_searches.jl")
### `COMPARISON` then holds one row per target, and `embeds(small, big)` decides criterion 3 for a pair.

using Roly, Crafts, JLD2, Graphs
include("../lib/paths.jl")
# For the types the saved results hold, `VariantVerdict` among them.
include("../explore/designabletargettree_vmf.jl")

# The bonds of `rules` as pairs of (species, site), each pair in order.
_bondpairs(rules::BindingRules) =
    unique([minmax((Int(a), Int(k)), (Int(b), Int(l))) for (a, k, b, l) in Roly.todict(rules)["bonds"]])

"""
    embeds(small::BindingRules, big::BindingRules)

Return whether `small` is isomorphic to a subgraph of `big`: whether its species can be sent to
distinct species of `big`, each turned, and all possibly mirrored, so that every bond of `small` lands
on a bond of `big`. Every species must have the same number of sites.

Backtracks over the species of `small` in order, checking each bond as soon as both its species are
placed.
"""
function embeds(small::BindingRules, big::BindingRules)
    m, M = nspecies(small), nspecies(big)
    m <= M || return false
    n = nsites(species(small, 1))
    all(s -> nsites(s) == n, species(small)) && all(s -> nsites(s) == n, species(big)) ||
        throw(ArgumentError("every species must have the same number of sites"))
    bonds = _bondpairs(small)
    targetbonds = Set(_bondpairs(big))
    length(bonds) <= length(targetbonds) || return false

    # Each bond is checked at the later of its two species.
    bylast = [Tuple{NTuple{2,Int},NTuple{2,Int}}[] for _ in 1:m]
    foreach(((p, q),) -> push!(bylast[max(p[1], q[1])], (p, q)), bonds)

    return any(mirror -> _extend!(1, zeros(Int, m), zeros(Int, m), falses(M), bylast, targetbonds, n, mirror),
               (false, true))
end

# Place species `a` of the small rule set, and the ones after it, on unused species of the big one at
# every turn, given the placements `image` and `turn` of the ones before it, keeping only placements
# under which its bonds `bylast[a]` land on `targetbonds`.
function _extend!(a, image, turn, used, bylast, targetbonds, n, mirror)
    a > length(image) && return true
    place((b, k)) = (image[b], mirror ? mod1(2 - k + turn[b], n) : mod1(k + turn[b], n))
    for t in eachindex(used), r in 0:(n - 1)
        used[t] && continue
        image[a], turn[a] = t, r
        all(((p, q),) -> minmax(place(p), place(q)) in targetbonds, bylast[a]) || continue
        used[t] = true
        _extend!(a + 1, image, turn, used, bylast, targetbonds, n, mirror) && return true
        used[t] = false
    end
    return false
end

_lowest(systems) = (lowest = minimum(nspecies, systems); filter(r -> nspecies(r) == lowest, systems))

"""
    compare_lowest(old, new)

Return the three criteria for the rule sets `old`, of O, and `new`, of N, as a named tuple: the lowest
levels' numbers of species, the fewest bonds there, and the positions among O's lowest level of the
rule sets no rule set of N's lowest level embeds in.
"""
function compare_lowest(old::AbstractVector{<:BindingRules}, new::AbstractVector{<:BindingRules})
    O, N = _lowest(old), _lowest(new)
    unmatched = [k for (k, o) in enumerate(O) if !any(r -> embeds(r, o), N)]
    return (; species=(nspecies(first(O)), nspecies(first(N))), bonds=(minimum(nbonds, O), minimum(nbonds, N)),
            sizes=(length(O), length(N)), unmatched)
end

_passes(c) = (c.species[1] == c.species[2], c.bonds[1] == c.bonds[2], isempty(c.unmatched))

_legacy(file, name...) = load(datapath("explore", "legacy", file), name...)
_new(file) = (path = datapath("search-trees", file); isfile(path) ? load(path, "results") : Dict{Any,Any}())

# Every target with a legacy tree, as (group, key, O's rule sets, N's output or nothing), and the keys of
# the targets N has that have none.
function _targets()
    rows = Any[]
    unmatched = Any[]
    for group in ("tetrominoes", "pentominoes")
        old, new = _legacy("cdtres-$group.jld2", "singles"), _new("$group.jld2")
        foreach(key -> push!(rows, (group, key, first(old[key]), get(new, key, nothing))), sort!(collect(keys(old))))
        append!(unmatched, ((group, key) for key in setdiff(keys(new), keys(old))))
    end
    old, new = _legacy("cdtres-eightshape.jld2"), _new("eightshape.jld2")
    for key in sort!(collect(keys(old)))
        push!(rows, ("eightshape", key, first(old[key]), get(new, replace(key, "ordered" => ""), nothing)))
    end
    old, new = _legacy("tetro-pairs.jld2", "tetro_results"), _new("tetro-pairs.jld2")
    foreach(key -> push!(rows, ("tetro-pairs", key, first(old[key]), get(new, key, nothing))), sort!(collect(keys(old))))
    append!(unmatched, (("tetro-pairs", key) for key in sort!(collect(setdiff(keys(new), keys(old))))))
    return rows, unmatched
end

"""
    compare_all()

Compare every target, printing a line for each and the rule sets of O behind any failure of criterion
3, and return the rows, as named tuples of `group`, `key`, and the `compare_lowest` result, `nothing`
for a target N has not reached.
"""
function compare_all()
    rows = []
    mark(ok) = ok ? "ok" : "FAIL"
    targets, unmatched = _targets()
    for (group, key, old, out) in targets
        label = rpad("$group $key", 32)
        if isnothing(out)
            println(label, "missing from the new results")
            push!(rows, (; group, key, comparison=nothing))
            continue
        end
        c = compare_lowest(old, out.systems)
        p1, p2, p3 = _passes(c)
        println(label, "species O/N $(c.species[1])/$(c.species[2]) $(mark(p1)), ",
                "fewest bonds $(c.bonds[1])/$(c.bonds[2]) $(mark(p2)), ",
                "embedded $(c.sizes[1] - length(c.unmatched))/$(c.sizes[1]) of O in $(c.sizes[2]) of N $(mark(p3))")
        for k in c.unmatched
            println("    not embedded: O rule set with bonds ", Roly.todict(_lowest(old)[k])["bonds"])
        end
        push!(rows, (; group, key, comparison=c))
    end
    isempty(unmatched) || println("\nNo legacy tree to compare with for ", length(unmatched), " targets: ",
                                  join(("$group $key" for (group, key) in unmatched), ", "))
    done = [r for r in rows if !isnothing(r.comparison)]
    println("\n$(length(done)) of $(length(rows)) targets compared: ",
            join(("criterion $i holds for $(count(r -> _passes(r.comparison)[i], done))" for i in 1:3), ", "))
    return rows
end

COMPARISON = compare_all()
