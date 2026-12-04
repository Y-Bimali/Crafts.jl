### Running classes of searches, for any family of targets: a class is a set of searches saved in one file,
### as lib/store.jl describes it. A family is a named tuple of functions of a class:
### - `file(class)`: the class's file,
### - `keys(class)`: its keys, in order, and `mirrorkey(class, key)`, the key of each one's mirror image,
### - `targets(class, key)`: the targets of a key,
### - `params(class)`: the keywords of `create_designs_target_vmf` its searches run with,
### - `label(class)`: its name in the log, and `describe(class, key)`: a key's targets, in reports,
### and `stopfile`, a file whose creation stops the run between searches, and optionally `prior(class)`, the
### file of earlier searches of the class to extend, as `load_classfile` reads it, or `parts(class, key)`, the
### parts of a warm start of each key rather than a search, see `_warmstart_here` and `run_classes`, and
### `searches`, the most searches a process runs at once, see `run_class!`. See lib/classes/polyominoes.jl.
### Several runs can share a data folder, each running its own classes: see `save_whole` and `CRAFTS_STOP`. A
### class can also be run in chunks, each in its own file, by separate runs, then merged, see `chunk_family`
### and `merge_chunks!`.

using Dates, SHA, Pkg, Distributed

# The files of the search, relative to Crafts.jl, hashed into each run's context, with src as one hash.
const CONTEXT_FILES = ["src", "ext/CraftsConvexExt.jl", "scripts/lib/search.jl", "scripts/lib/search",
                       "scripts/lib/store.jl", "scripts/lib/targets.jl", "scripts/lib/targets", "scripts/lib/classes",
                       "scripts/lib/runclasses.jl", "scripts/run/polyomino_searches.jl", "scripts/Manifest.toml"]

# Run a command, its output, or `nothing` if it fails.
_tryread(cmd) = try readchomp(pipeline(cmd; stderr=devnull)) catch; nothing end

# The commit checked out at `root`, from git, or, where git is not installed, as on some cluster nodes, read
# from .git: HEAD, then the branch it names, loose or packed. `nothing` if neither works.
function _gitcommit(root)
    commit = _tryread(`git -C $root rev-parse HEAD`)
    isnothing(commit) || return commit
    dir = joinpath(root, ".git")
    isfile(joinpath(dir, "HEAD")) || return nothing
    head = strip(read(joinpath(dir, "HEAD"), String))
    startswith(head, "ref: ") || return String(head)
    ref = head[6:end]
    isfile(joinpath(dir, ref)) && return String(strip(read(joinpath(dir, ref), String)))
    isfile(joinpath(dir, "packed-refs")) || return nothing
    for line in eachline(joinpath(dir, "packed-refs"))
        fields = split(line)
        length(fields) == 2 && fields[2] == ref && return String(fields[1])
    end
    return nothing
end

# The SHA-1 of a file, or of a directory's .jl files, names and contents, in sorted order.
function _filehash(path)
    isfile(path) && return bytes2hex(open(sha1, path))
    isdir(path) || return nothing
    ctx = SHA.SHA1_CTX()
    for (root, _, files) in walkdir(path), f in sort(files)
        endswith(f, ".jl") || continue
        SHA.update!(ctx, codeunits(relpath(joinpath(root, f), path)))
        SHA.update!(ctx, read(joinpath(root, f)))
    end
    return bytes2hex(SHA.digest!(ctx))
end

"""
    run_context()

The context of a run, as a `Dict` saved in a class's `runs`: `started`, `host`, `julia`, `threads`, the
main process's, `workers`, the number of worker processes the searches ran on, 0 if none, see
`start_workers`, and `worker_threads`, the threads of each, `args`,
the command line's, `crafts_commit` and `crafts_dirty`, whether Crafts.jl had uncommitted changes, `nothing`
where git is not installed, `roly`, its version and tree hash, `slack_tol`, see `SLACK_TOL`, and `files`, the
SHA-1 of each of `CONTEXT_FILES`, which tell the code apart even without git.
"""
function run_context()
    root = pkgdir(Crafts)
    roly = only(d for d in values(Pkg.dependencies()) if d.name == "Roly")
    dirty = _tryread(`git -C $root status --porcelain`)
    return Dict{String,Any}("started" => string(now()), "host" => gethostname(), "julia" => string(VERSION),
                            "threads" => Threads.nthreads(), "workers" => nprocs() > 1 ? nworkers() : 0,
                            "worker_threads" => nprocs() > 1 ? remotecall_fetch(Threads.nthreads, first(workers())) : nothing,
                            "args" => copy(ARGS),
                            "crafts_commit" => _gitcommit(root),
                            "crafts_dirty" => isnothing(dirty) ? nothing : !isempty(dirty),
                            "roly" => "$(roly.version) $(something(roly.tree_hash, roly.git_revision, "?"))",
                            "slack_tol" => SLACK_TOL,
                            "files" => Dict(f => _filehash(joinpath(root, f)) for f in CONTEXT_FILES))
end

"""
    start_workers(n, files)

Start `n` worker processes for `run_class!` to run its searches on, sharing out the threads of this one,
and include `files` on each, to define the search, as here. Each process has its own memory and garbage
collector: a collection stops only the threads of its own process, and its heap is smaller, so it takes less
time. With many threads, a run is faster on several processes than on one. With `n` 1, start none.
"""
function start_workers(n, files)
    n > 1 || return
    m = max(1, Threads.nthreads() ÷ n)
    # Each also has an interactive thread, on which the searches never run, to receive them and send back
    # their results: tasks are not preempted, so on a thread a search holds they would wait for it to end.
    pids = addprocs(n; exeflags=["--project=$(Base.active_project())", "--threads=$m,1"])
    files = abspath.(files)
    # As the driver does, keep only errors: the optimizer's warnings would otherwise flood the log.
    code = Expr(:toplevel, [:(include($f)) for f in files]..., :(using Logging),
                :(global_logger(ConsoleLogger(stderr, Logging.Error))))
    Distributed.remotecall_eval(Main, pids, code)
    return pids
end

# This process's time spent in garbage collection and its clock, in nanoseconds.
_gcclock() = (Base.gc_time_ns(), time_ns())

# One search of `run_class!`, run in the process it is called in: the output to save, with its time,
# stats and levels, its LP anomalies, its number of systems, its lowest species, the process's `_gcclock` and
# its peak memory so far, `maxrss`, in bytes.
# `prior`, if not `nothing`, is the `result` and `params` of an earlier search of the targets, which this one
# extends; `parts`, if not `nothing`, makes it a warm start, see `_warmstart_here`. A call from the main
# process runs as a task tied to the interactive thread, so the search is spawned on the others.
_search(targets, ps, prior=nothing, parts=nothing) =
    fetch(Threads.@spawn isnothing(parts) ? _search_here(targets, ps, prior) : _warmstart_here(targets, ps, parts))
function _search_here(targets, ps, prior)
    st, lv, anomalies = Dict{Symbol,Real}(), Dict{Symbol,Real}[], Any[]
    t = @elapsed begin
        p = isnothing(prior) ? nothing : expand_output(prior.result, targets; params=prior.params)
        out = create_designs_target_vmf(targets, UnitSquare; ps..., stats=st, levels=lv,
                                        report=a -> push!(anomalies, a), prior=p)
    end
    return (; result=compact_output(out), time=t, stats=st, levels=level_matrix(lv), anomalies,
            nsystems=length(out.systems), lowest=minimum(nspecies, out.systems), gc=_gcclock(), maxrss=Sys.maxrss())
end

# The class files the parts of warm starts are read from, by path, each read once per process.
const _PARTFILES = Dict{String,Any}()
const _PARTFILES_LOCK = ReentrantLock()
_partfile(path) = lock(() -> get!(() -> load_classfile(path), _PARTFILES, path), _PARTFILES_LOCK)

# A warm start of `run_class!`, as `_search_here` runs a search, see `warmstart_designs_target_vmf`: `ps`
# are its keywords, those of the warm start itself in `ps.warmstart`, and `parts` its parts, each a named
# tuple of its `targets`, positions in `targets`, and where its search is: the class `file`, the `key` in it,
# and `targetsof`, a `Dict` of the targets of that key and of its mirror image, see `search_result`. Its
# `time` is the warm start's alone, reading the parts, `time_parts` in its stats, aside. Its `note`, for the
# log, says whether it found a witness.
function _warmstart_here(targets, ps, parts)
    st, lv, anomalies = Dict{Symbol,Real}(), Dict{Symbol,Real}[], Any[]
    st[:time_parts] = @elapsed outs = map(parts) do p
        out = search_result(_partfile(p.file), p.key, k -> p.targetsof[k])
        isnothing(out) && error("$(p.file) has no search of $(p.key)")
        (; p.targets, out)
    end
    kw = Base.structdiff(ps, NamedTuple{(:warmstart,)})
    t = @elapsed ws = warmstart_designs_target_vmf(targets, outs, UnitSquare; kw..., ps.warmstart..., stats=st,
                                                  levels=lv, report=a -> push!(anomalies, a))
    note = isnothing(ws.witness) ? "no witness$(ws.cutoff ? ", budget spent" : "")" : "witness, floor $(ws.floor)"
    return (; result=compact_warmstart(ws), time=t, stats=st, levels=level_matrix(lv), anomalies,
            nsystems=length(ws.systems), lowest=isempty(ws.systems) ? 0 : minimum(nspecies, ws.systems), note,
            gc=_gcclock(), maxrss=Sys.maxrss())
end

# The share of `(gc, clock)` spent in garbage collection since `(gc0, clock0)`.
_gcshare((gc0, t0), (gc, t)) = (gc - gc0) / max(1, t - t0)

"""
    save_whole(path; data...)

Save `data` to `path` with `jldsave`, by way of a temporary file named for this process then moved onto
`path`, so that a run killed while saving leaves the last save whole, and runs sharing a folder never
write the same temporary file.
"""
function save_whole(path; data...)
    part = "$path.part-$(gethostname())-$(getpid())"
    jldsave(part; data...)
    mv(part, path; force=true)
end

# Whether the run is asked to stop: by `family.stopfile`, which stops every run sharing the data folder, or
# by the file the environment variable CRAFTS_STOP names, if set, which stops this run only. The Slurm job
# script sets CRAFTS_STOP for each job, so that the end of one job's time stops only that job.
function _stoprequested(family)
    own = get(ENV, "CRAFTS_STOP", "")
    return isfile(family.stopfile) || (!isempty(own) && isfile(own))
end

# A duration, in the unit that reads best.
_seconds(t) = t < 120 ? "$(round(t; digits=1)) s" : t < 7200 ? "$(round(t / 60; digits=1)) min" : "$(round(t / 3600; digits=2)) h"

"""
    run_class!(family, class; saveevery=300)

Search every target of `class` of `family` not yet in its file, and return the file's contents as
`load_classfile` reads them. Of a target and its mirror image, only the one whose key comes first is
searched, the other linked to it in `mirrors`. The searches run side by side, one per thread, on the worker
processes if there are any, see `start_workers`, and otherwise on this one; with `family.searches`, at most
that many at once in each process, each search then spreading its evaluations over the threads left, as a
search does over all of them. The class is saved every
`saveevery` seconds and when it ends, see `save_whole`. A target already in the file is skipped, so a run
stopped picks up where it left off; the file's searches must all have run with `family.params(class)`.
With `family.prior`, each search extends the target's search in the prior file, which must have one, see
`extend_designs_target_vmf`. With `family.parts`, each is a warm start instead, see `_warmstart_here`, its
results compact as `compact_warmstart` makes them. Ctrl-C, or creating `family.stopfile` or the file CRAFTS_STOP names, stops the
run once the searches under way finish, after saving. Runs sharing a data folder must not run the same class.

An LP anomaly points to a bug or a failed solve, so each is printed in full when its search ends, in a
block starting `!!!`, and the class's are listed at its end. Each search's line in the log, and the class's
at its end, give the share of time its process has spent in garbage collection since the class started;
each search's also its process's peak memory so far, which, in a process running one search at a time, is
the largest search's yet.
"""
function run_class!(family, class; saveevery=300)
    path = family.file(class)
    saved = load_classfile(path)
    results, mirrors, times, stats, levels, params, run = (saved[k] for k in DATA_NAMES)
    runs = saved["runs"]
    ps = family.params(class)
    label = family.label(class)
    other = [key for (key, p) in params if p != ps]
    isempty(other) ||
        error("$label: $(length(other)) searches in $path ran with other parameters, $(params[first(other)]) " *
              "for $(first(other)), where this run has $ps. Put this run's results elsewhere, see CRAFTS_DATA.")

    # Links to the mirror images that come first, before searching.
    allkeys = family.keys(class)
    for key in allkeys
        mk = family.mirrorkey(class, key)
        mk < key && (mirrors[key] = mk)
    end
    todo = [key for key in allkeys if !haskey(mirrors, key) && !haskey(results, key)]
    println("\n=== $label: $(length(allkeys)) targets, $(length(mirrors)) linked to their mirror images, ",
            "$(length(results)) done before, $(length(todo)) to search; saving to $path")
    flush(stdout)

    isempty(todo) || push!(runs, run_context())
    runindex = length(runs)
    function save()
        save_whole(path; results, mirrors, times, stats, levels, params, run, runs, levelkeys=string.(LEVEL_KEYS))
    end
    lk = ReentrantLock()
    stop = Threads.Atomic{Bool}(false)
    jobs = Channel{Any}(length(todo))
    foreach(key -> put!(jobs, key), todo)
    close(jobs)
    done, elapsed, lastsave, start = Threads.Atomic{Int}(0), Threads.Atomic{Float64}(0.0), Ref(time()), time()

    prior = hasproperty(family, :prior) ? family.prior(class) : nothing
    haswarm = hasproperty(family, :parts)
    haswarm && !isnothing(prior) && error("$label: a family has `parts` or `prior`, not both")
    function priorof(key)
        isnothing(prior) && return nothing
        haskey(prior["results"], key) || error("$label: the prior searches have none of $key")
        return (; result=prior["results"][key], params=prior["params"][key])
    end
    pids = nprocs() > 1 ? workers() : [myid()]
    gc0 = Dict(pid => remotecall_fetch(_gcclock, pid) for pid in unique(pids))
    gclast = copy(gc0)
    anomalies = Any[]

    function worker(pid)
        for key in jobs
            (stop[] || _stoprequested(family)) && (stop[] = true; break)
            targets, pr = family.targets(class, key), priorof(key)
            pa = haswarm ? family.parts(class, key) : nothing
            s = try
                pid == myid() ? _search(targets, ps, pr, pa) : remotecall_fetch(_search, pid, targets, ps, pr, pa)
            catch e
                # A worker failed, was interrupted or was killed: stop, saving the searches done.
                (e isa ProcessExitedException || e isa RemoteException) || rethrow()
                if !stop[]
                    stop[] = true
                    println("\n$label: the search of $key on worker $pid failed, stopping:")
                    showerror(stdout, e)
                    println()
                end
                break
            end
            Threads.atomic_add!(elapsed, s.time)
            k = Threads.atomic_add!(done, 1) + 1
            lock(lk) do
                for a in s.anomalies
                    println("\n!!! [$label] $key, targets ", family.describe(class, key))
                    print_lp_anomaly(stdout, a)
                    push!(anomalies, key)
                end
                results[key], times[key], stats[key], levels[key], params[key] = s.result, s.time, s.stats, s.levels, ps
                run[key] = runindex
                gclast[pid] = s.gc
                remaining = (time() - start) / k * (length(todo) - k)
                println("[$label $k/$(length(todo))] $key: $(_seconds(s.time)), $(s.nsystems) systems, ",
                        "lowest $(s.lowest) species", haswarm ? ", $(s.note)" : "", "; enumerating $(_seconds(get(s.stats, :time_enumerating, 0.0))), ",
                        "hull $(_seconds(get(s.stats, :time_hull, 0.0))); GC $(round(Int, 100_gcshare(gc0[pid], s.gc)))%",
                        ", process peak $(round(s.maxrss / 2^30; digits=1)) GB",
                        length(pids) > 1 ? " on worker $pid" : "", "; class done in ~$(_seconds(remaining))",
                        get(s.stats, :lpanomalies, 0) > 0 ? "; !!! $(s.stats[:lpanomalies]) LP ANOMALIES" : "")
                flush(stdout)
                if time() - lastsave[] > saveevery
                    save()
                    lastsave[] = time()
                end
            end
        end
    end

    # A task per thread of each worker process, waiting on its searches, or per thread of this one, running them.
    # The tasks of the processes take turns, so that the first searches go to each process in turn: neighboring
    # keys often cost alike, and the slowest of a class would otherwise share one process while others idle.
    # At most `family.searches` of them in each process, if it has one.
    cap(n) = hasproperty(family, :searches) ? min(n, family.searches) : n
    tasks = if nprocs() > 1
        nt = Dict(pid => cap(remotecall_fetch(Threads.nthreads, pid)) for pid in pids)
        [@async(worker(pid)) for t in 1:maximum(values(nt)) for pid in pids if t <= nt[pid]]
    else
        [Threads.@spawn(worker(myid())) for _ in 1:cap(Threads.nthreads())]
    end
    try
        foreach(wait, tasks)
    catch e
        e isa InterruptException || rethrow()
        stop[] = true
        println("\nStopping: the searches under way finish, then $label is saved.")
        flush(stdout)
        foreach(t -> try wait(t) catch end, tasks)
    finally
        lock(save, lk)
    end
    gcshares = [_gcshare(gc0[pid], gclast[pid]) for pid in keys(gc0) if gclast[pid] != gc0[pid]]
    isempty(gcshares) || println("=== $label: garbage collection took $(round(Int, 100sum(gcshares) / length(gcshares)))% of the ",
                                 length(pids) > 1 ? "worker processes' time, on average" : "time")
    println("=== $label: $(done[]) searched in $(_seconds(time() - start)) ($(_seconds(elapsed[])) of searching), ",
            "$(length(results)) of $(length(allkeys)) in the file, the other $(length(mirrors)) linked")
    isempty(anomalies) || println("!!! $label: $(length(anomalies)) LP anomalies, in ", join(unique(anomalies), ", "),
                                  "; see the !!! reports above")
    flush(stdout)
    stop[] && throw(InterruptException())
    return load_classfile(path)
end

"""
    run_warmstarted!(family, warmstart, class)

Run `class` in two phases: the warm start of every target, `run_class!` of `warmstart`, a family with
`parts`, its own file and its own params, then the full search, `run_class!` of `family`, of only the
targets whose warm start found no witness, those of a target linked to its mirror image being its image's.
A target with a witness thus has no full search, and the full search's file is a class file like any other,
of those targets alone. Returns that file as `load_classfile` reads it.
"""
function run_warmstarted!(family, warmstart, class)
    missed = _missed(family, class, run_class!(warmstart, class))
    return run_class!(merge(family, (; keys=_ -> missed)), class)
end

# The keys of `class` of `family` whose warm start in `ws`, a warm starts' file as `load_classfile` reads it,
# found no witness, a key linked to its mirror image going with its image; each must have a warm start.
function _missed(family, class, ws)
    label = family.label(class)
    allkeys = family.keys(class)
    sourceof(key) = get(ws["mirrors"], key, key)
    unsearched = [key for key in allkeys if !haskey(ws["results"], sourceof(key))]
    isempty(unsearched) || error("$label: $(length(unsearched)) targets have no warm start, $(first(unsearched)) first")
    missed = [key for key in allkeys if ws["results"][sourceof(key)].witness == 0]
    nws = count(key -> sourceof(key) == key, allkeys)
    nmissed = count(key -> sourceof(key) == key, missed)
    println("\n=== $label: the warm start found a witness for $(nws - nmissed) of $nws targets searched; ",
            "the full search for the other $nmissed")
    flush(stdout)
    return missed
end

# ------ Classes in chunks

# The file of chunk `i` of `n` of the class whose file is `path`: in chunks/<its name>/ beside it.
chunkfile(path, i, n) = joinpath(dirname(path), "chunks", splitext(basename(path))[1], "$(lpad(i, 4, '0'))-of-$(lpad(n, 4, '0')).jld2")

"""
    chunk_family(family, i, n)

`family` restricted to chunk `i` of `n` of each class: of the keys a run of the class would search, not
linked to their mirror images, every `n`th from the `i`th, in order, so that keys of neighboring cost spread
over the chunks; saved in their own file, see `chunkfile`. Each chunk runs, stops and resumes as a class
does, and a chunk's searches never depend on another's, warm started too, see `run_warmstarted!`, so the
chunks can run in separate jobs, a Slurm array, with any number of threads. A class's chunks must all be of
the same `n`; `merge_chunks!` makes its file of them.
"""
function chunk_family(family, i, n)
    1 <= i <= n || throw(ArgumentError("chunk $i of $n"))
    file(class) = (path = chunkfile(family.file(class), i, n); mkpath(dirname(path)); path)
    return merge(family, (; file, keys=class -> _sources(family, class)[i:n:end]))
end

# The keys of a class of `family` a run searches, those not linked to their mirror images.
_sources(family, class) = [key for key in family.keys(class) if !(family.mirrorkey(class, key) < key)]

"""
    merge_chunks!(family, class, n)

Make the file of `class` of `family` from its `n` chunks, see `chunk_family`, and return it as
`load_classfile` reads it: every search of every chunk, each with the run it was made in, the chunks' runs
listed in order, and each key linked to its mirror image as `run_class!` links them. Refuses if the class
file exists, if a chunk is missing or there are chunks of another number, if a search ran with other
parameters than `family.params(class)`, or if the chunks do not hold exactly the searches of the class.
The chunk files are left as they are.
"""
function merge_chunks!(family, class, n)
    label, path, ps = family.label(class), family.file(class), family.params(class)
    isfile(path) && error("$label: $path exists; merge only into a class file not yet made")
    paths = [chunkfile(path, i, n) for i in 1:n]
    absent = filter(!isfile, paths)
    isempty(absent) || error("$label: $(length(absent)) of the $n chunks are missing, $(basename(first(absent))) first")
    dir = dirname(first(paths))
    others = setdiff(filter(f -> endswith(f, ".jld2"), readdir(dir)), basename.(paths))
    isempty(others) || error("$label: $dir has other files than the $n chunks, $(first(others)) first")
    merged = Dict{String,Any}(name => Dict{Any,Any}() for name in DATA_NAMES)
    runs, levelkeys = Dict{String,Any}[], nothing
    for p in paths
        c = load_classfile(p)
        isempty(c["mirrors"]) || error("$label: $(basename(p)) links targets to their mirror images")
        isnothing(levelkeys) && (levelkeys = c["levelkeys"])
        c["levelkeys"] == levelkeys || error("$label: $(basename(p)) has other level keys")
        for key in keys(c["results"])
            haskey(merged["results"], key) && error("$label: $key is in two chunks")
            c["params"][key] == ps || error("$label: $key in $(basename(p)) ran with $(c["params"][key]), not $ps")
            foreach(name -> merged[name][key] = c[name][key], ("results", "times", "stats", "levels", "params"))
            merged["run"][key] = c["run"][key] + length(runs)
        end
        append!(runs, c["runs"])
    end
    for key in family.keys(class)
        mk = family.mirrorkey(class, key)
        mk < key && (merged["mirrors"][key] = mk)
    end
    want, got = Set(_sources(family, class)), Set(keys(merged["results"]))
    want == got || error("$label: the chunks lack $(length(setdiff(want, got))) searches of the class and hold ",
                         "$(length(setdiff(got, want))) others")
    save_whole(path; (Symbol(name) => merged[name] for name in DATA_NAMES)..., runs,
               levelkeys=something(levelkeys, string.(LEVEL_KEYS)))
    println("=== $label: merged $n chunks, $(length(got)) searches from $(length(runs)) runs, into $path")
    flush(stdout)
    return load_classfile(path)
end

"""
    merge_warmstarted!(family, warmstart, class, n)

Merge the chunks of `class` run warm started, see `run_warmstarted!`: those of the warm starts, then those of
the full searches, which must be of exactly the targets the warm starts missed.
"""
function merge_warmstarted!(family, warmstart, class, n)
    missed = _missed(family, class, merge_chunks!(warmstart, class, n))
    return merge_chunks!(merge(family, (; keys=_ -> missed)), class, n)
end

"""
    missed_family(family, warmstart, classes; cost=nothing)

`family` restricted, in each class of `classes`, to the targets whose warm start found no witness, see
`_missed`, read from the file of `warmstart` made before, whole or merged from chunks: the full searches of a
class run warm started in two phases apart, as two Slurm arrays, the first of the warm starts, the second of
these. With `cost`, `cost(class)` a function of a key giving its search's predicted cost, the targets are
ordered by it, costliest first, ties in key order, so that a run, and each chunk of `chunk_family`, starts
with its slowest searches rather than ending on them.
"""
function missed_family(family, warmstart, classes; cost=nothing)
    missed = Dict(map(classes) do class
        path = warmstart.file(class)
        isfile(path) || error("$(warmstart.label(class)): no warm starts in $path; run and merge them first")
        keys = _missed(family, class, load_classfile(path))
        isnothing(cost) || (c = cost(class); sort!(keys; by=key -> -c(key)))
        class => keys
    end)
    return merge(family, (; keys=class -> missed[class]))
end

"""
    run_classes(family, classes; warmstart=nothing)

Run each class of `classes` of `family` in turn, see `run_class!`, until all are done or the run is
stopped. With `warmstart`, a family, each class runs warm started, see `run_warmstarted!`. For a chunk of
each class, pass families restricted to it, see `chunk_family`.
"""
function run_classes(family, classes; warmstart=nothing)
    # Run from the terminal, Julia would otherwise quit at Ctrl-C rather than let the class be saved.
    isinteractive() || Base.exit_on_sigint(false)
    start = time()
    try
        foreach(class -> isnothing(warmstart) ? run_class!(family, class) : run_warmstarted!(family, warmstart, class),
                classes)
    catch e
        e isa InterruptException || rethrow()
        println("Stopped after $(_seconds(time() - start)).")
        return
    end
    println("\nAll classes finished in $(_seconds(time() - start)).")
end
