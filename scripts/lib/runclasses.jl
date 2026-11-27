### Running classes of searches, for any family of targets: a class is a set of searches saved in one file,
### as lib/store.jl describes it. A family is a named tuple of functions of a class:
### - `file(class)`: the class's file,
### - `keys(class)`: its keys, in order, and `mirrorkey(class, key)`, the key of each one's mirror image,
### - `targets(class, key)`: the targets of a key,
### - `params(class)`: the keywords of `create_designs_target_vmf` its searches run with,
### - `label(class)`: its name in the log, and `describe(class, key)`: a key's targets, in reports,
### and `stopfile`, a file whose creation stops the run between searches. See lib/classes/polyominoes.jl.

using Dates, SHA, Pkg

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

The context of a run, as a `Dict` saved in a class's `runs`: `started`, `host`, `julia`, `threads`, `args`,
the command line's, `crafts_commit` and `crafts_dirty`, whether Crafts.jl had uncommitted changes, `nothing`
where git is not installed, `roly`, its version and tree hash, `slack_tol`, see `SLACK_TOL`, and `files`, the
SHA-1 of each of `CONTEXT_FILES`, which tell the code apart even without git.
"""
function run_context()
    root = pkgdir(Crafts)
    roly = only(d for d in values(Pkg.dependencies()) if d.name == "Roly")
    dirty = _tryread(`git -C $root status --porcelain`)
    return Dict{String,Any}("started" => string(now()), "host" => gethostname(), "julia" => string(VERSION),
                            "threads" => Threads.nthreads(), "args" => copy(ARGS),
                            "crafts_commit" => _gitcommit(root),
                            "crafts_dirty" => isnothing(dirty) ? nothing : !isempty(dirty),
                            "roly" => "$(roly.version) $(something(roly.tree_hash, roly.git_revision, "?"))",
                            "slack_tol" => SLACK_TOL,
                            "files" => Dict(f => _filehash(joinpath(root, f)) for f in CONTEXT_FILES))
end

# A duration, in the unit that reads best.
_seconds(t) = t < 120 ? "$(round(t; digits=1)) s" : t < 7200 ? "$(round(t / 60; digits=1)) min" : "$(round(t / 3600; digits=2)) h"

"""
    run_class!(family, class; saveevery=300)

Search every target of `class` of `family` not yet in its file, and return the file's contents as
`load_classfile` reads them. Of a target and its mirror image, only the one whose key comes first is
searched, the other linked to it in `mirrors`. The searches run side by side on the threads Julia has,
and the class is saved every `saveevery` seconds and when it ends, to a temporary file then moved onto
the class's, so that a run killed while saving leaves the last save whole. A target already in the file
is skipped, so a run stopped picks up where it left off; the file's searches must all have run with
`family.params(class)`. Ctrl-C, or creating `family.stopfile`, stops the run once the searches under way
finish, after saving.

An LP anomaly points to a bug or a failed solve, so each is printed in full as it happens, in a block
starting `!!!`, and the class's are listed at its end.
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
        jldsave(path * ".part"; results, mirrors, times, stats, levels, params, run, runs, levelkeys=string.(LEVEL_KEYS))
        mv(path * ".part", path; force=true)
    end
    lk = ReentrantLock()
    stop = Threads.Atomic{Bool}(false)
    jobs = Channel{Any}(length(todo))
    foreach(key -> put!(jobs, key), todo)
    close(jobs)
    done, elapsed, lastsave, start = Threads.Atomic{Int}(0), Threads.Atomic{Float64}(0.0), Ref(time()), time()

    anomalies = Any[]
    report(key) = a -> lock(lk) do
        println("\n!!! [$label] $key, targets ", family.describe(class, key))
        print_lp_anomaly(stdout, a)
        push!(anomalies, key)
    end

    function worker()
        for key in jobs
            (stop[] || isfile(family.stopfile)) && (stop[] = true; break)
            st, lv = Dict{Symbol,Real}(), Dict{Symbol,Real}[]
            t = @elapsed out = create_designs_target_vmf(family.targets(class, key), UnitSquare; ps..., stats=st,
                                                         levels=lv, report=report(key))
            Threads.atomic_add!(elapsed, t)
            k = Threads.atomic_add!(done, 1) + 1
            lock(lk) do
                results[key], times[key], stats[key], levels[key], params[key] = compact_output(out), t, st, level_matrix(lv), ps
                run[key] = runindex
                lowest = minimum(nspecies, out.systems)
                remaining = (time() - start) / k * (length(todo) - k)
                println("[$label $k/$(length(todo))] $key: $(_seconds(t)), $(length(out.systems)) systems, ",
                        "lowest $lowest species; enumerating $(_seconds(get(st, :time_enumerating, 0.0))), ",
                        "hull $(_seconds(get(st, :time_hull, 0.0))); class done in ~$(_seconds(remaining))",
                        get(st, :lpanomalies, 0) > 0 ? "; !!! $(st[:lpanomalies]) LP ANOMALIES" : "")
                flush(stdout)
                if time() - lastsave[] > saveevery
                    save()
                    lastsave[] = time()
                end
            end
        end
    end

    tasks = [Threads.@spawn(worker()) for _ in 1:Threads.nthreads()]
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
    println("=== $label: $(done[]) searched in $(_seconds(time() - start)) ($(_seconds(elapsed[])) of searching), ",
            "$(length(results)) of $(length(allkeys)) in the file, the other $(length(mirrors)) linked")
    isempty(anomalies) || println("!!! $label: $(length(anomalies)) LP anomalies, in ", join(unique(anomalies), ", "),
                                  "; see the !!! reports above")
    flush(stdout)
    stop[] && throw(InterruptException())
    return load_classfile(path)
end

"""
    run_classes(family, classes)

Run each class of `classes` of `family` in turn, see `run_class!`, until all are done or the run is
stopped.
"""
function run_classes(family, classes)
    # Run from the terminal, Julia would otherwise quit at Ctrl-C rather than let the class be saved.
    isinteractive() || Base.exit_on_sigint(false)
    start = time()
    try
        foreach(class -> run_class!(family, class), classes)
    catch e
        e isa InterruptException || rethrow()
        println("Stopped after $(_seconds(time() - start)).")
        return
    end
    println("\nAll classes finished in $(_seconds(time() - start)).")
end
