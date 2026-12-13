### What one search of a run is: the functions `run_chunk` runs on each entry, `search_entry` and
### `warmstart_entry`, and `warmup`, which runs one first so that the searches' times are not the
### compiling's. Another kind of search, as warm starts of triples from pairs, is another function here, of
### an entry and the stage's keywords, returning what these do, with a `warmup` method if the default's
### entry does not suit it.
###
### An entry is a named tuple of the `key` of its search, its `targets` as matrices, as `polyform_from_matrix`
### takes them, and optionally, as a run needs them: `parts`, for a warm start, see `warmstart_entry`;
### `prior`, a search to extend, and `lifts`, searches of some of its targets to take verdicts from, see
### `search_entry` and `load_lifts`; `cost`, the predicted cost of its search, which
### `chunk_targets` orders by. A search elsewhere, as `parts` and `prior` give it, is a named tuple of the
### class `file` it is in, its `key` there, and `targetsof`, a `Dict` of the targets, as matrices, of that
### key and of its mirror image's, see `load_search`.
###
### Needs lib/core.jl loaded.


# The names of the parts lifted from, by their number of targets, a `LiftPart`'s `source`.
const _LIFT_NAMES = ("single", "pair", "triple")

# The class files searches are read from, each read once.
const _SEARCHFILES = Dict{String,Any}()
_searchfile(path) = get!(() -> load_classfile(path), _SEARCHFILES, path)
_polyforms(matrices) = [polyform_from_matrix(m, UnitSquare) for m in matrices]

"""
    load_search(ref)

The output of the search `ref` gives, see the top of this file, as `search_result` reads it, with its params,
or `ref.out` itself, for a search made here rather than read, as `warmup` makes a prior.
"""
function load_search(ref)
    hasproperty(ref, :out) && return ref.out
    out = search_result(_searchfile(ref.file), ref.key, k -> _polyforms(ref.targetsof[k]))
    isnothing(out) && error("$(ref.file) has no search of $(ref.key)")
    return out
end

"""
    search_entry(entry, params)

The full search of `entry` with the keywords `params`, see `create_designs_target_vmf`, extending its
`prior`, if it has one, see `extend_designs_target_vmf`: for a run whose searches keep a superset of what
the prior's kept, as with a larger greed, maxsize or maxpolys, or `ties=:keep` from `ties=:break`. With
`lifts`, the searches of some of its targets, see `load_lifts`, it takes statuses from them rather than
enumerate where they settle them, see `_search_designs_target_vmf`; the stats gain `time_parts`, the time
to read and index them, aside from the search's own, the numbers of parts, `lift_singles`,
`lift_pairs` and `lift_triples`, and their lookups, as `single_lookups_lifted`, `pair_lookups_absent`, see
`LiftPart`. Returns
the compact output, its time, stats and levels, its LP anomalies, its number of systems and lowest species.
"""
function search_entry(entry, params)
    st, lv, anomalies = Dict{Symbol,Real}(), Dict{Symbol,Real}[], Any[]
    parts = ()
    if hasproperty(entry, :lifts)
        st[:time_parts] = @elapsed parts = load_lifts(entry, params)
        GC.gc()   # the class files read for them
    end
    t = @elapsed begin
        prior = hasproperty(entry, :prior) ? load_search(entry.prior) : nothing
        out = create_designs_target_vmf(_polyforms(entry.targets), UnitSquare; params..., stats=st, levels=lv,
                                        report=a -> push!(anomalies, a), prior, parts)
    end
    note = ""
    if hasproperty(entry, :lifts)
        for p in parts, (key, x) in p.counts
            name = Symbol(_LIFT_NAMES[p.source], "_lookups_", key)
            st[name] = get(st, name, 0) + x
        end
        for (m, name) in enumerate(_LIFT_NAMES)
            st[Symbol("lift_", name, "s")] = count(p -> p.source == m, parts)
        end
        note = "lifting from " * join(("$(st[Symbol("lift_", name, "s")]) $(name)s" for name in _LIFT_NAMES), ", ")
    end
    return (; result=compact_output(out), time=t, stats=st, levels=level_matrix(lv), anomalies,
            nsystems=length(out.systems), lowest=minimum(v -> length(first(v).vertices), out.vmfs), note)
end

"""
    load_lifts(entry, params)

The `LiftPart`s of `entry`'s `lifts`, for its search with the keywords `params`, see `liftpart`, with their
lookups counted. A lift is a named tuple of the class `file` of a search of some of the entry's targets,
its `key` there, the targets it was made for, `stored`, as matrices, their `positions` among the entry's,
and whether they are the `mirror` images of those, its records then carried over, see `part_map`; or, as
`warmup` makes one, of the search's compact output `out` and its `params` in place of `file` and `key`.
"""
function load_lifts(entry, params)
    targets = _polyforms(entry.targets)
    first_species = cumsum([0; nparticles.(targets)])
    files = Dict{String,Any}()   # read once for this entry, not kept
    return map(entry.lifts) do l
        if hasproperty(l, :out)
            c, partcaps = l.out, l.params
        else
            saved = get!(() -> load_classfile(l.file), files, l.file)
            c, partcaps = saved["results"][l.key], saved["params"][l.key]
        end
        recs = tree_records(c)
        needed = targets[l.positions]
        l.mirror && (recs = relabel_records(recs, part_map(_polyforms(l.stored), needed)))
        species = reduce(vcat, [first_species[t] .+ (1:nparticles(targets[t])) for t in l.positions])
        liftpart(recs, needed, species; partcaps, params.maxsize, params.maxpolys, source=length(l.positions),
                 coverage=true)
    end
end

"""
    warmstart_entry(entry, params)

The warm start of `entry` from its `parts`, see `warmstart_designs_target_vmf`, each part a search, see the
top of this file, with the `positions` of its targets among the entry's: `params` are its keywords, those
of the warm start itself in `params.warmstart`. Returns what `search_entry` does, its time the warm start's
alone, reading the parts, `time_parts` in its stats, aside, and a `note` of whether it found a witness.
"""
function warmstart_entry(entry, params)
    st, lv, anomalies = Dict{Symbol,Real}(), Dict{Symbol,Real}[], Any[]
    st[:time_parts] = @elapsed outs = [(; targets=p.positions, out=load_search(p)) for p in entry.parts]
    kw = Base.structdiff(params, NamedTuple{(:warmstart,)})
    t = @elapsed ws = warmstart_designs_target_vmf(_polyforms(entry.targets), outs, UnitSquare; kw...,
                                                  params.warmstart..., stats=st, levels=lv,
                                                  report=a -> push!(anomalies, a))
    note = isnothing(ws.witness) ? "no witness$(ws.cutoff ? ", budget spent" : "")" : "witness, floor $(ws.floor)"
    return (; result=compact_warmstart(ws), time=t, stats=st, levels=level_matrix(lv), anomalies,
            nsystems=length(ws.systems),
            lowest=isempty(ws.vmfs) ? 0 : minimum(v -> length(first(v).vertices), ws.vmfs), note)
end


# ------ Warming up

# The targets of `warmup`'s entries, as matrices: the I and O tetrominoes, whose pair searches in well under a
# second once compiled, and the T for a third. Smaller ones, a domino and trominoes, left more of the
# compiling to the first warm start of pairs 4-4, 0.4 s rather than 0.1 s.
const _WARMUP_TARGETS = [[1 1 1 1], [1 1; 1 1], [1 1 1; 0 1 0]]

# The keywords the search `ref` gives was made with.
function _savedparams(ref)
    saved = _searchfile(ref.file)
    return saved["params"][get(saved["mirrors"], ref.key, ref.key)]
end

# A search of `targets` with the keywords `params`, made here, as `load_search` would read it from a file.
function _madesearch(targets, params)
    ts = _polyforms(targets)
    out = create_designs_target_vmf(ts, UnitSquare; params...)
    return (; out=expand_output(compact_output(out), ts; params))
end

"""
    warmup(search, entry, params)

Run `search` once, with `params`, on an entry like `entry` but of small tetrominoes, its parts and
prior, if it has them, searched here with the keywords of `entry`'s, and its lifts with `params`, and throw
the result away: a fresh process compiles the code of the searches in its first one, some seconds, which
would count in that search's time. An entry of more than three targets warms up as the tetromino triple
does, keeping only its lifts at positions 1 to 3, which runs the same code: five tetrominoes took over 10
minutes and 15 GB, even at maxsize 20 and maxpolys 300. Returns the time it took, or `nothing`, with a line
saying why, if it failed.
"""
function warmup(search, entry, params)
    if length(entry.targets) > 3
        entry = (; entry..., targets=entry.targets[1:3])
        hasproperty(entry, :lifts) && (entry = (; entry..., lifts=filter(l -> all(<=(3), l.positions), entry.lifts)))
    end
    k = length(entry.targets)
    k <= length(_WARMUP_TARGETS) || return _warmupfailed("no tiny entry of $k targets")
    targets = _WARMUP_TARGETS[1:k]
    tiny = (; key=:warmup, targets)
    if hasproperty(entry, :parts)
        parts = [(; positions=p.positions, _madesearch(targets[p.positions], _savedparams(p))...) for p in entry.parts]
        tiny = (; tiny..., parts)
    end
    hasproperty(entry, :prior) && (tiny = (; tiny..., prior=_madesearch(targets, _savedparams(entry.prior))))
    if hasproperty(entry, :lifts)
        # Made with the entry's own keywords: reading the lifts' class files for theirs would keep them loaded.
        lifts = map(entry.lifts) do l
            out = create_designs_target_vmf(_polyforms(targets[l.positions]), UnitSquare; params...)
            (; out=compact_output(out), params, l.positions, mirror=false)
        end
        tiny = (; tiny..., lifts)
    end
    return _warmup(() -> search(tiny, params))
end

function _warmup(f)
    try
        return @elapsed f()
    catch err
        return _warmupfailed(sprint(showerror, err))
    end
end

function _warmupfailed(why)
    println("    warm-up failed, so the first search's time includes compiling: ", why)
    return nothing
end
