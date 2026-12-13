### A warm-started search: rather than merging down from the fully addressable seed of the targets, it
### starts from a level of systems already known to be valid, built from searches for the parts of a
### partition of the targets, and searches down from there. It is a heuristic for finding systems of few
### species fast, not a replacement for the full search: it never sees what the parts' searches pruned,
### nor anything above their lowest levels, so it can miss systems the full search finds.
###
### Vocabulary:
### - The parts partition the targets: each target is in exactly one part, a subset of the targets with a
###   search for it, as `create_designs_target_vmf` returns it.
### - The starting level holds, for each choice of one system from the lowest level of each part's search,
###   the systems made by putting them side by side, species kept apart.
### - The floor is the largest of the parts' lowest numbers of species. A system of the floor's species or
###   fewer is a witness: under the assumption that a set needs as many species as its hardest part, which
###   does not hold in general, it is as good as can be had.
###
### Loaded by ../search.jl, after vmfsearch.jl.

const SpeciesAtRotation = Crafts.SpeciesAtRotation

# ------ Forms of parts placed among the species of all the targets

# The vertices of `v`, a form of a part's species, renumbered by `speciesmap`, which must be increasing, so
# that each vertex keeps its order and its rotations.
_mapvertices(v::VertexMergedForm, speciesmap) =
    [[SpeciesAtRotation((speciesmap[e.species], e.rotation)) for e in vx] for vx in v.vertices]

# The form of `N` species made of the `vertices`, sorted by their first species.
_joinvertices(vertices, nsites) = VertexMergedForm(sort!(vertices; by=vx -> first(vx).species), nsites)

# The form of `N` species that merges as `v`, a form of a part's species, does, its species renumbered by
# `speciesmap`, every other species left unmerged.
function _liftform(v::VertexMergedForm, speciesmap, N)
    verts = _mapvertices(v, speciesmap)
    own = falses(N)
    own[speciesmap] .= true
    append!(verts, [[SpeciesAtRotation((s, 0))] for s in 1:N if !own[s]])
    return _joinvertices(verts, v.nsites)
end

# Bit `p` set for each part `p` that one of the species of vertex `vx` belongs to.
_partmask(vx, partof) = reduce(|, (UInt64(1) << (partof[e.species] - 1) for e in vx); init=UInt64(0))

# ------ The parts

# For each part, its targets, its search, the caps that search ran with, the map from its seed species to
# those of all the targets, and its target symmetries.
function _warmstart_parts(targets, parts, layouts, particlespecies, partcaps)
    T = length(targets)
    seen = falses(T)
    ps = map(enumerate(parts)) do (p, part)
        ts = collect(part.targets)
        issorted(ts) && allunique(ts) && all(t -> 1 <= t <= T, ts) ||
            throw(ArgumentError("the targets of part $p must be increasing positions in `targets`, got $ts"))
        any(seen[ts]) && throw(ArgumentError("the parts must partition the targets: part $p shares some"))
        seen[ts] .= true
        caps = isnothing(partcaps) || isnothing(partcaps[p]) ?
               (hasproperty(part.out, :params) ? (; part.out.params.maxsize, part.out.params.maxpolys) :
                throw(ArgumentError("part $p has no params; give its caps in `partcaps`"))) : partcaps[p]
        partseed = fully_addressable_designs(targets[ts], particlespecies)
        partlayouts = fully_addressable_layouts(targets[ts])
        speciesmap = zeros(Int, nspecies(partseed))
        for (m, t) in enumerate(ts)
            speciesmap[partlayouts[m].species] .= layouts[t].species
        end
        return (; targets=ts, part.out, caps, speciesmap, symmetries=target_symmetries(partseed, partlayouts))
    end
    all(seen) || throw(ArgumentError("the parts must partition the targets: no part has $(findall(!, seen))"))
    return ps
end

# The forms the parts' searches rejected for a reason of the rules alone, which every merge inherits whatever
# the targets, each placed among the species of all the targets, every form of its orbit under the part's
# symmetries: `Unbounded`, and `TooLarge` if the part's search ran with a `maxsize` no smaller than `maxsize`.
# Not `Undesignable`: a structure that makes a part undesignable on its own can be a variant of another
# part's target.
function _lifted_failures(parts, N, maxsize)
    lifted = VertexMergedForm[]
    for part in parts
        f = part.out.failed
        for (v, reason) in zip(f.vmfs, f.reasons)
            reason == FailUnbounded || (reason == FailTooLarge && part.caps.maxsize >= maxsize) || continue
            for w in unique(apply_symmetry(g, v) for g in part.symmetries)
                push!(lifted, _liftform(w, part.speciesmap, N))
            end
        end
    end
    return lifted
end

# The positions of the systems on the lowest level of a part's search that are valid under the caps
# `maxsize`: a system bounded under the part's own `maxsize` has no structure that large if that is no larger,
# or if its largest structure, when known, is smaller.
function _lowest_systems(part, maxsize)
    out = part.out
    species = [length(first(v).vertices) for v in out.vmfs]
    low = minimum(species)
    keep = Int[]
    for c in findall(==(low), species)
        if part.caps.maxsize <= maxsize || 0 < out.maxsizes[c] < maxsize
            push!(keep, c)
        elseif out.maxsizes[c] == 0
            throw(ArgumentError("a part's search ran with maxsize $(part.caps.maxsize), above $maxsize, and does " *
                                "not keep the size of its largest structures"))
        end
    end
    return low, keep
end

# The outcome of the system made of the parts' systems `cs` side by side, from theirs, as `_take_prior!`
# takes it: the structures of the whole are those of the parts, so it is bounded, with the sum of their
# numbers of structures, whether or not that reaches `maxpolys`, and the largest of their largest. The
# designable hull of the targets is the union of the parts' hulls, so it is `Exact` if every part is, with
# the sum of their variants.
function _joined_outcome(parts, cs)
    outs = [(part.out, c) for (part, c) in zip(parts, cs)]
    verdict = all(o.verdicts[c] == Exact for (o, c) in outs) ? Exact : WithVariants
    return (status=Bounded, verdict, nstructures=sum(o.nstructures[c] for (o, c) in outs),
            maxsize=maximum(o.maxsizes[c] for (o, c) in outs), nvariants=sum(o.nvariants[c] for (o, c) in outs),
            lp=Int8(-1))
end

# ------ The search

"""
    warmstart_designs_target_vmf(targets::AbstractVector{<:Polyform}, parts, particlespecies; maxsize, maxpolys,
                                 greed=nothing, greedmode, ties=:keep, merges=:cross, witness=true,
                                 order=:breadth, budget=nothing, enable_rotations=true, verbose=false,
                                 stats=nothing, levels=nothing, report=nothing, partcaps=nothing)

Search for rule sets under which `targets` stay designable, as `create_designs_target_vmf` does, but from a
starting level built from searches for the parts of a partition of the targets rather than from their fully
addressable seed.

`parts`, the partition, is a vector of named tuples `(targets, out)`: `targets`, increasing positions in
`targets`, each target in exactly one part, and `out`, the output of a search for those targets, as
`create_designs_target_vmf` or `search_result` gives it, with its `params`. The caps each part's search ran
with are read from those, or from `partcaps`, a vector with an entry per part, `(; maxsize, maxpolys)` or
`nothing`, for outputs without them.

- The starting level: for each choice of one system on the lowest level of each part's search, every form of
  each, the systems made by putting them side by side, one per orbit under the symmetries of all the
  targets, which can be fewer than those of the parts together, since a flip must mirror every target at
  once. Their outcomes are derived from the parts', see `_joined_outcome`, with no enumeration and no LP.
  A choice whose systems allow `maxpolys` structures or more together is left out, as the full search would
  find it `TooManyStructures`: under `:cross` its merges keep every structure but those made only of the
  species merged, so they too reach the cap, but for the few within that many of it. Every other is kept.
- Pruning: besides what the search itself rejects, every merge of a form a part's search found `Unbounded`,
  or `TooLarge` under a `maxsize` no smaller, see `_lifted_failures`.
- `merges`: `:all` tries every merge, as the full search does. `:cross` merges only vertices whose species
  come from disjoint sets of parts, so that a vertex holding species of several parts takes no more species
  of any of them; the search then ends at the floor at the latest.
- `witness`: whether to stop at the first system of the floor's species or fewer, the evaluation of its level
  cut short, its records not yet evaluated left out of the output. Which witness is found first can vary
  from run to run with the threads.
- `order`, with `witness` only: `:breadth`, level by level, as the full search does, or `:best`, expanding
  one system at a time, the one of fewest species first, then as greed ranks them, each keeping its `greed`
  best valid children, see `_warmstart_bestfirst!`.
- `budget`: if an integer, the enumerations the search may run. Once it has run that many, it evaluates no
  more records, those already being evaluated finishing, and stops, as at a witness. `nothing`, the
  default, sets no limit.

Returns the output of `_search_designs_target_vmf`, the starting systems first, with no parents in
`network`, and besides: `start`, for each starting system, in order, the positions of the parts' systems it
was made from; `floor`; and `witness`, the position in `systems` of a witness, the best ranked found, or
`nothing`; and `cutoff`, whether the budget ran out before the search found a witness or ended. `params`
holds the search's keywords, with `warmstart` for those of the warm start and the parts'
targets and caps. The output can be the `prior` of a full search of the same targets, see
`extend_designs_target_vmf`; `compact_warmstart` stores it.
"""
function warmstart_designs_target_vmf(targets::AbstractVector{<:Polyform}, parts, particlespecies::ParticleSpecies;
                                      maxsize::Integer, maxpolys::Integer, greed::Union{Integer,Nothing}=nothing,
                                      greedmode::Symbol, ties::Symbol=:keep, merges::Symbol=:cross,
                                      witness::Bool=true, order::Symbol=:breadth,
                                      budget::Union{Integer,Nothing}=nothing, enable_rotations::Bool=true,
                                      verbose::Bool=false, stats=nothing, levels=nothing, report=nothing,
                                      partcaps=nothing)
    merges in (:all, :cross) || throw(ArgumentError("merges must be :all or :cross, got :$merges"))
    order in (:breadth, :best) || throw(ArgumentError("order must be :breadth or :best, got :$order"))
    order == :best && !witness && throw(ArgumentError("order=:best needs witness=true"))
    isnothing(budget) || budget >= 0 || throw(ArgumentError("budget must be nonnegative, got $budget"))
    greedmode in (:level, :parent, :legacy) ||
        throw(ArgumentError("greedmode must be :level, :parent or :legacy, got :$greedmode"))
    ties in (:break, :keep) || throw(ArgumentError("ties must be :break or :keep, got :$ties"))
    length(parts) <= 64 || throw(ArgumentError("at most 64 parts"))

    seed = fully_addressable_designs(targets, particlespecies)
    n = nsites(species(seed, 1))
    all(s -> nsites(s) == n, species(seed)) || throw(ArgumentError("every species must have the same number of sites"))
    N = nspecies(seed)
    layouts = fully_addressable_layouts(targets)
    symmetries = target_symmetries(seed, layouts)
    torep(vmf) = minimum(apply_symmetry(g, vmf) for g in symmetries)
    evalkw = (; targets, layouts, n, maxsize, maxpolys, report)
    R = typeof(seed)
    G = typeof(first(_canonicalforms(seed)))

    ps = _warmstart_parts(targets, parts, layouts, particlespecies, partcaps)
    partof = zeros(Int, N)
    foreach(((p, part),) -> partof[part.speciesmap] .= p, enumerate(ps))

    pruned = AncestorSet()
    lifted = _lifted_failures(ps, N, maxsize)
    foreach(v -> push!(pruned, v), lifted)

    lows = [_lowest_systems(part, maxsize) for part in ps]
    floorspecies = maximum(first, lows)
    any(isempty ∘ last, lows) && throw(ArgumentError("a part has no system valid under maxsize $maxsize on its lowest level"))

    params = (; maxsize, maxpolys, greed, greedmode, ties, enable_rotations, prior=nothing,
              warmstart=(; merges, witness, order, budget, floor=floorspecies,
                         parts=[(; part.targets, part.caps) for part in ps]))
    vmfs = Vector{VertexMergedForm}[]
    out = (systems=FormSystems(seed, vmfs), network=SimpleDiGraph(0), vmfs,
           verdicts=Union{VariantVerdict,Nothing}[], nstructures=Int[], maxsizes=Int[], expanded=Bool[],
           nvariants=Int[], lpoutcomes=Int8[],
           failed=(vmfs=VertexMergedForm[], reasons=FailReason[], nstructures=Int[], maxsizes=Int[], lpoutcomes=Int8[],
                   sources=UInt8[]),
           params)

    # The starting level: every choice of a lowest system per part, every form of each, one record per orbit.
    tstart = @elapsed begin
        level = SearchLevel{R,G}()
        madeof = Vector{Vector{Int}}()
        ncapped = 0
        for cs in Iterators.product(last.(lows)...)
            o = _joined_outcome(ps, cs)
            o.nstructures >= maxpolys && (ncapped += 1; continue)
            for forms in Iterators.product((part.out.vmfs[c] for (part, c) in zip(ps, cs))...)
                vmf = _joinvertices(reduce(vcat, (_mapvertices(v, part.speciesmap) for (part, v) in zip(ps, forms))), n)
                rep = torep(vmf)
                haskey(level.byrep, rep) && continue
                rules = rules_from_vmf(seed, vmf)
                k = _add_record!(level, vmf, rep, rules, _canonicalforms(rules; perm=true))
                _take_prior!(level, k, o)
                push!(madeof, collect(cs))
            end
        end
        _evaluate_level!(level; evalkw...)
    end
    nstart = length(level.records)
    s0 = sum(first, lows)
    verbose && println("warm start: $(length(ps)) parts, lowest levels $(first.(lows)), floor $floorspecies; ",
                       "$nstart starting systems at $s0 species in $(round(tstart; digits=2)) s; ",
                       "$(length(lifted)) lifted forms prune")
    isnothing(stats) || (stats[:start_records] = get(stats, :start_records, 0) + nstart;
                         stats[:start_capped] = get(stats, :start_capped, 0) + ncapped;
                         stats[:lifted] = get(stats, :lifted, 0) + length(lifted))

    rank(L, k) = ties == :keep ? (_nstructures(L, k),) :
                 (r = L.records[k]; (_nstructures(L, k), nbonds(r.rules), L.groups[r.group].key))
    allow = merges == :all ? nothing : (vmf, i, j) -> _partmask(vmf.vertices[i], partof) & _partmask(vmf.vertices[j], partof) == 0
    iswitness(L, k) = _isvalid(L, k) && length(L.records[k].vmf.vertices) <= floorspecies
    file!(L, vmf, rep, rules, counts; key=rep) = _add_record!(L, vmf, rep, rules, _canonicalforms(rules; perm=true))
    ctx = (; R, G, n, symmetries, enable_rotations, pruned, file!, evalkw, prior=nothing, greed, greedmode, ties,
           stats, levels, verbose)
    # What ends the search early, see `_evaluate_level!`: a witness, if sought, or the budget spent.
    stop = (found=Threads.Atomic{Bool}(false), iswitness=witness ? iswitness : (L, k) -> false,
            spent=Threads.Atomic{Int}(0), budget=something(budget, typemax(Int)),
            cut=Threads.Atomic{Bool}(false))

    if order == :breadth
        selected = sort(collect(eachindex(level.records)); by=k -> (rank(level, k), k))
        foreach(k -> level.records[k].kept = true, selected)
        _output!(out, level, selected, Int[], symmetries)
        start = madeof[selected]
        if !(witness && any(k -> iswitness(level, k), selected))
            _run_levels!(out, level.records[selected], ctx; allow, stop)
        end
    elseif isempty(level.records)
        start = madeof
    else
        start = _warmstart_bestfirst!(out, level, madeof, ctx; allow, iswitness, rank, stop)
    end

    found = findall(v -> length(first(v).vertices) <= floorspecies, out.vmfs)
    w = isempty(found) ? nothing : first(found)
    verbose && println(isnothing(w) ? "no witness" :
                       "witness: system $w, $(length(first(out.vmfs[w]).vertices)) species, " *
                       "$(out.nstructures[w]) structures")
    cutoff = isnothing(w) && stop.cut[]
    verbose && cutoff && println("budget of $budget enumerations spent")
    return (; out..., start, floor=floorspecies, witness=w, cutoff)
end

"""
    _warmstart_bestfirst!(out, start, madeof, ctx; allow, iswitness, rank, stop)

Search best first below the starting level `start`, whose records `madeof` says the parts' systems of,
appending to `out`, and return `madeof` in the order the starting systems were output.

Each step expands the best valid record not yet expanded, that of fewest species, then of best `rank`: makes
its merges, as `allow` allows, files those not met before nor pruned on the level below, evaluates the new
records, and adds its `greed` best valid children, by `rank`, ties with the last included, to those to expand.
It stops once a record `iswitness`, when none is left, or once `stop`'s budget is spent, see
`_evaluate_level!`, the expansion it ran out on cut short. Each level's records are output at the end, those
expanded first, in the order they were, as `_output!` does, linked to every expanded record that generated
them. Counts go to `stats`, summed, and to `levels`, a level per number of species, as
`_search_designs_target_vmf` counts them, but for `output` and `kept`.
"""
function _warmstart_bestfirst!(out, start, madeof, ctx; allow, iswitness, rank, stop)
    (; R, G, n, symmetries, enable_rotations, pruned, file!, evalkw, greed, stats, levels, verbose) = ctx
    s0 = length(first(start.records).vmf.vertices)
    bylevel = Dict{Int,SearchLevel{R,G}}(s0 => start)
    expanded = Dict{Int,Vector{Int}}(s0 => Int[])
    counts = Dict{Int,Dict{Symbol,Real}}()
    frontier = Set{Tuple{Int,Int}}((s0, k) for k in eachindex(start.records))
    key(s, k) = (s, rank(bylevel[s], k), k)
    done = false
    nsteps = 0
    while !isempty(frontier) && !done
        s, k = argmin(sk -> key(sk...), frontier)
        delete!(frontier, (s, k))
        L = bylevel[s]
        parent = L.records[k]
        parent.kept = true
        push!(expanded[s], k)
        p = length(expanded[s])
        nsteps += 1
        C = get!(() -> SearchLevel{R,G}(), bylevel, s - 1)
        get!(expanded, s - 1, Int[])
        c = get!(() -> Dict{Symbol,Real}(), counts, s - 1)
        count!(name, x=1) = (c[name] = get(c, name, 0) + x)

        kids, new = Int[], Int[]
        tmerge = @elapsed for (i, j, Δψ) in _merges(s, n; enable_rotations)
            isnothing(allow) || allow(parent.vmf, i, j) || continue
            child = merge_vertices(parent.vmf, i, j, Δψ)
            count!(:merges)
            images = [apply_symmetry(g, child) for g in symmetries]
            rep = minimum(images)
            kk = get(C.byrep, rep, 0)
            if kk == 0
                if rep in C.pruned || any(img -> hasancestor(pruned, img), images)
                    push!(C.pruned, rep)
                    count!(:pruned)
                    continue
                end
                kk = file!(C, child, rep, merge_species(parent.rules, i, j, Δψ), c)
                push!(new, kk)
            else
                count!(:known)
            end
            r = C.records[kk]
            isempty(r.parents) || last(r.parents) != p || continue
            push!(r.parents, p)
            push!(kids, kk)
        end
        count!(:time_merging, tmerge)
        if !isempty(new)
            count!(:records, length(new))
            units = _units(C, unique(C.records[kk].group for kk in new))
            t = @elapsed evaluated, _ = _evaluate_level!(C; units, stop, evalkw...)
            count!(:time_evaluating, t)
            foreach(((name, x),) -> count!(name, x), pairs(evaluated))
            for kk in new
                r = C.records[kk]
                (_inherited(_status(C, kk)) || r.verdict == Undesignable) && push!(pruned, r.vmf)
            end
        end
        if any(kk -> iswitness(C, kk), kids)
            done = true
            break
        end
        ranked = sort(filter(kk -> _isvalid(C, kk) && !C.records[kk].kept, kids); by=kk -> (rank(C, kk), kk))
        if !isnothing(greed) && length(ranked) > greed
            cut = rank(C, ranked[greed])
            ranked = filter(kk -> rank(C, kk) <= cut, ranked)
        end
        foreach(kk -> push!(frontier, (s - 1, kk)), ranked)
        if _stopped(stop)
            isempty(frontier) || (stop.cut[] = true)
            break
        end
    end
    verbose && println("best first: $nsteps expansions")

    # The output, level by level, most species first.
    for s in sort!(collect(keys(bylevel)); rev=true)
        L = bylevel[s]
        parentnodes = s == s0 ? Int[] : [bylevel[s + 1].records[k].node for k in expanded[s + 1]]
        s == s0 || _failed!(out.failed, L)
        nbefore = length(out.systems)
        _output!(out, L, expanded[s], parentnodes, symmetries)
        s == s0 && continue
        c = get!(() -> Dict{Symbol,Real}(), counts, s)
        for v in (Exact, WithVariants, Undesignable)
            c[Symbol(lowercase(string(v)))] = count(r -> r.verdict == v, L.records)
        end
        for st in (Unbounded, TooLarge, TooManyStructures)
            c[Symbol(lowercase(string(st)))] = count(r -> L.groups[r.group].status == st, L.records)
        end
        c[:groups] = length(L.groups)
        c[:output] = length(out.systems) - nbefore
        c[:kept] = length(expanded[s])
        isnothing(stats) || mergewith!(+, stats, c)
        isnothing(levels) || push!(levels, merge(c, Dict{Symbol,Real}(:species => s)))
    end
    # The starting records in the order they were output, by node.
    startrecs = sort([k for k in eachindex(start.records) if start.records[k].node > 0]; by=k -> start.records[k].node)
    return madeof[startrecs]
end
