### The stages of a run, the run/*.jl files, as Slurm jobs or one after another on a laptop, see
### slurm/README.md. A run's work goes in a folder of its own, `workdir()`:
### - targets.jld2: the run's `entries`, one per search, and `mirrors`, see `write_targets`, which A makes,
### - chunks-<stage>.jld2: the entries in `n` chunks, see `chunk_targets`, which B and E make,
### - <stage>/NNNN.jld2: the searches of chunk NNNN, as a class file, see `run_chunk`, which C and F make,
### and the merges, D and G, make the class files of the stages, where the run's targets.jld2 names them, see
### `merge_chunks`. A stage is `"warm"` or `"full"`, each with its own keywords, file and chunks.
###
### An entry, one search of a run, and the functions that search one are in entries.jl, which this loads.
###
### Needs lib/core.jl loaded.

include("entries.jl")

using Dates, SHA, Pkg

using Logging # Prevents warnings from the optimizer
global_logger(ConsoleLogger(stderr, Logging.Error))

# ------ Provenance

# The files of the search, relative to Crafts.jl, hashed into each run's context, with src as one hash.
const CONTEXT_FILES = ["src", "ext/CraftsConvexExt.jl", "scripts/lib/search.jl", "scripts/lib/search",
                       "scripts/lib/store.jl", "scripts/lib/targets.jl", "scripts/lib/targets", "scripts/lib/classes",
                       "scripts/lib/core.jl", "scripts/lib/entries.jl", "scripts/lib/stages.jl", "scripts/run",
                       "scripts/Manifest.toml"]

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

The context of a run, as a `Dict` saved in a class file's `runs`: `started`, `host`, `julia`, `threads`,
`args`, the command line's, `name`, the run's NAME, `slurm`, the Slurm job and array task, if any,
`crafts_commit` and `crafts_dirty`, whether Crafts.jl had uncommitted changes, `nothing` where git is not
installed, `roly`, its version and tree hash, `slack_tol`, see `SLACK_TOL`, and `files`, the SHA-1 of each
of `CONTEXT_FILES`, which tell the code apart even without git.
"""
function run_context()
    root = pkgdir(Crafts)
    # From the Manifest itself: Pkg.dependencies() also logs the environment's use in ~/.julia/logs, under a
    # file lock, which on NFS failed with "Stale file handle" when many tasks started at once.
    roly = only(Pkg.TOML.parsefile(joinpath(dirname(Base.active_project()), "Manifest.toml"))["deps"]["Roly"])
    dirty = _tryread(`git -C $root status --porcelain`)
    return Dict{String,Any}("started" => string(now()), "host" => gethostname(), "julia" => string(VERSION),
                            "threads" => Threads.nthreads(), "args" => copy(ARGS), "name" => get(ENV, "NAME", nothing),
                            "slurm" => join(filter(!isempty, [get(ENV, "SLURM_ARRAY_JOB_ID", get(ENV, "SLURM_JOB_ID", "")),
                                                              get(ENV, "SLURM_ARRAY_TASK_ID", "")]), "_"),
                            "crafts_commit" => _gitcommit(root),
                            "crafts_dirty" => isnothing(dirty) ? nothing : !isempty(dirty),
                            "roly" => "$(roly["version"]) $(get(roly, "git-tree-sha1", get(roly, "repo-rev", "?")))",
                            "slack_tol" => SLACK_TOL,
                            "files" => Dict(f => _filehash(joinpath(root, f)) for f in CONTEXT_FILES))
end

"""
    save_whole(path; data...)

Save `data` to `path` with `jldsave`, compressed, by way of a temporary file named for this process then
moved onto `path`, so that a job killed while saving leaves the last save whole. `load` decompresses.
"""
function save_whole(path; data...)
    mkpath(dirname(path))
    part = "$path.part-$(gethostname())-$(getpid())"
    jldsave(part, true; data...)
    mv(part, path; force=true)
end

# A duration, in the unit that reads best.
_seconds(t) = t < 120 ? "$(round(t; digits=1)) s" : t < 7200 ? "$(round(t / 60; digits=1)) min" : "$(round(t / 3600; digits=2)) h"

# ------ Settings and files

"""
    workdir()

The folder of the run the environment variable NAME names, in the results folder: work/NAME.
"""
workdir() = joinpath(DATA_DIR, "work", ENV["NAME"])

"""
    search_params(defaults)

`defaults`, a named tuple of a search's keywords, with those the environment variables MAXSIZE, MAXPOLYS,
GREED and TIES set changed, `nothing` written as `nothing`. A variable of a keyword `defaults` lacks, as
TIES for searches without greed, is left out.
"""
function search_params(defaults)
    value(name) = (v = ENV[uppercase(string(name))]; v == "nothing" ? nothing : name == :ties ? Symbol(v) : parse(Int, v))
    set = [name => value(name) for name in (:maxsize, :maxpolys, :greed, :ties)
           if haskey(defaults, name) && haskey(ENV, uppercase(string(name)))]
    return merge(defaults, NamedTuple(set))
end

targetspath(work) = joinpath(work, "targets.jld2")
chunkspath(work, stage) = joinpath(work, "chunks-$stage.jld2")
chunkout(work, stage, i) = joinpath(work, stage, "$(lpad(i, 4, '0')).jld2")

# The chunks file of `stage`, which the job before the stage makes, see `chunk_targets`.
function load_chunks(work, stage)
    path = chunkspath(work, stage)
    isfile(path) || error("no $path: the job before this stage did not make it; see its log")
    return load(path)
end

"""
    write_targets(work, entries, mirrors; params, outfiles, label)

Begin the run of `work`, its folder: save its `entries`, see the top of this file, and `mirrors`, the keys
of the targets not searched, each linked to the key of its mirror image, which is, with `params` and
`outfiles`, `Dict`s by stage of the searches' keywords and of the class file each stage's merge makes, and
`label`, the run's name in the logs. Refuses a folder with a run begun, a class file that exists, and one
that another run's folder beside it, begun but not deleted, will make.
"""
function write_targets(work, entries, mirrors; params, outfiles, label)
    path = targetspath(work)
    isfile(path) && error("$work has a run begun; give this run another NAME, or delete that folder")
    made = filter(isfile, collect(values(outfiles)))
    isempty(made) || error("$(first(made)) exists; give this run another results folder, CRAFTS_DATA")
    for other in (isdir(dirname(work)) ? readdir(dirname(work); join=true) : String[])
        theirs = targetspath(other)
        isfile(theirs) || continue
        both = intersect(values(outfiles), values(load(theirs, "outfiles")))
        isempty(both) || error("$other, another run, makes $(first(both)) too; give this run another results ",
                               "folder, CRAFTS_DATA, or delete that run's folder if it is done with")
    end
    allunique(e.key for e in entries) || error("$label: an entry's key is repeated")
    save_whole(path; entries, mirrors, params, outfiles, label)
    println("=== $label: $(length(entries)) searches, $(length(mirrors)) more linked to their mirror images, ",
            "into $path")
    foreach(((stage, ps),) -> println("    $stage: $ps\n      merged into $(outfiles[stage])"), params)
    flush(stdout)
end

"""
    chunk_targets(work, stage, n)

Deal the entries of the run of `work` into `n` chunks for `stage`, in chunks-<stage>.jld2: every `n`th from
the `i`th to chunk `i`, costliest first if every entry has a `cost`, ties in order, else in order. So
entries of alike cost spread over the chunks, and each chunk runs its costliest first. The file also holds
what the stage's chunks and merge need of the run's targets.jld2, as it is now: the entries, the mirror
links, the stage's keywords, its class file and the run's label.
"""
function chunk_targets(work, stage, n)
    t = load(targetspath(work))
    entries = t["entries"]
    order = all(e -> hasproperty(e, :cost), entries) ? sortperm(entries; by=e -> -e.cost, alg=MergeSort) : eachindex(entries)
    chunks = [entries[order[i:n:end]] for i in 1:n]
    save_whole(chunkspath(work, stage); chunks, n, entries, mirrors=t["mirrors"], params=t["params"][stage],
               outfile=t["outfiles"][stage], label=t["label"], stage)
    println("=== $(t["label"]) $stage: $(length(entries)) searches in $n chunks of up to $(maximum(length, chunks))",
            order isa AbstractRange ? "" : ", costliest first")
    flush(stdout)
end

"""
    run_chunk(work, stage, i, search)

Run the searches of chunk `i` of `stage` of the run of `work`, see `chunk_targets`, one at a time, each on
all the threads, `search(entry, params)` being `search_entry` or `warmstart_entry`, after a `warmup`. The
chunk is saved, as a class file of its searches alone, after each search, see `chunkout`, and the searches
already in it are skipped, so a chunk rerun picks up where it stopped. A line per search goes to the log; an LP anomaly,
which points to a bug or a failed solve, is printed in full in a block starting `!!!`.
"""
function run_chunk(work, stage, i, search)
    c = load_chunks(work, stage)
    1 <= i <= c["n"] || error("chunk $i of $(c["n"])")
    entries, ps, label = c["chunks"][i], c["params"], "$(c["label"]) $stage"
    path = chunkout(work, stage, i)
    saved = load_classfile(path)
    results, times, stats, levels, params, run = (saved[k] for k in ("results", "times", "stats", "levels", "params", "run"))
    runs = saved["runs"]
    other = [key for (key, p) in params if p != ps]
    isempty(other) || error("$path has searches made with $(params[first(other)]), not $ps")
    todo = [e for e in entries if !haskey(results, e.key)]
    println("=== $label, chunk $i of $(c["n"]): $(length(entries)) searches, $(length(entries) - length(todo)) ",
            "done before, on $(Threads.nthreads()) threads")
    flush(stdout)
    if !isempty(todo)
        push!(runs, run_context())
        tw = fetch(Threads.@spawn warmup(search, first(todo), ps))
        isnothing(tw) || println("    warm-up, mostly compiling: $(_seconds(tw))")
        flush(stdout)
    end
    save() = save_whole(path; results, mirrors=Dict{Any,Any}(), times, stats, levels, params, run, runs,
                        levelkeys=string.(LEVEL_KEYS))
    start = time()
    for (k, e) in enumerate(todo)
        gc0, t0 = Base.gc_time_ns(), time_ns()
        # Spawned, as the main task may be on the interactive thread, which the search should not hold.
        s = fetch(Threads.@spawn search(e, ps))
        gc = (Base.gc_time_ns() - gc0) / (time_ns() - t0)
        for a in s.anomalies
            println("\n!!! [$label] $(e.key), targets ", join(repr.(e.targets), " and "))
            print_lp_anomaly(stdout, a)
        end
        results[e.key], times[e.key], stats[e.key], levels[e.key], params[e.key] = s.result, s.time, s.stats, s.levels, ps
        run[e.key] = length(runs)
        save()
        println("[$label $i: $k/$(length(todo))] $(e.key): $(_seconds(s.time)), $(s.nsystems) systems, lowest $(s.lowest) ",
                "species", isempty(s.note) ? "" : ", $(s.note)", "; GC $(round(Int, 100gc))%, peak ",
                "$(round(Sys.maxrss() / 2^30; digits=1)) GB", isempty(s.anomalies) ? "" : "; !!! $(length(s.anomalies)) LP ANOMALIES")
        flush(stdout)
    end
    isempty(todo) && save()
    println("=== $label, chunk $i: $(length(todo)) searched in $(_seconds(time() - start)), saved to $path")
    flush(stdout)
end

# ------ Merging

"""
    merge_chunks(work, stage)

Make the class file of `stage` of the run of `work` from its chunks, as if it had run in one piece: every
search of every chunk, each with the run it was made in, the chunks' runs listed in order, and the mirror
links of the searches in it. Refuses, listing the chunks to run again, if any is missing or unfinished, and
if a search ran with other keywords than the stage's. Overwrites the class file of an earlier merge. The
chunk files are left as they are. Returns the class file as `load_classfile` reads it.
"""
function merge_chunks(work, stage)
    c = load_chunks(work, stage)
    label, ps, n = "$(c["label"]) $stage", c["params"], c["n"]
    merged = Dict{String,Any}(name => Dict{Any,Any}() for name in DATA_NAMES)
    runs, levelkeys, unfinished = Dict{String,Any}[], string.(LEVEL_KEYS), Int[]
    for (i, entries) in enumerate(c["chunks"])
        saved = load_classfile(chunkout(work, stage, i))
        all(e -> haskey(saved["results"], e.key), entries) || (push!(unfinished, i); continue)
        saved["levelkeys"] == levelkeys || error("$label: chunk $i has other level keys")
        for e in entries
            saved["params"][e.key] == ps || error("$label: $(e.key) in chunk $i ran with $(saved["params"][e.key]), not $ps")
            foreach(name -> merged[name][e.key] = saved[name][e.key], ("results", "times", "stats", "levels", "params"))
            merged["run"][e.key] = saved["run"][e.key] + length(runs)
        end
        append!(runs, saved["runs"])
    end
    if !isempty(unfinished)
        list = join(unfinished, ",")
        println("=== $label: $(length(unfinished)) of $n chunks missing or unfinished: $list\n",
                "    rerun them with --array=$list, then this merge")
        flush(stdout)
        error("$label: chunks missing or unfinished")
    end
    foreach(((key, source),) -> haskey(merged["results"], source) && (merged["mirrors"][key] = source), c["mirrors"])
    save_whole(c["outfile"]; (Symbol(name) => merged[name] for name in DATA_NAMES)..., runs, levelkeys)
    println("=== $label: merged $n chunks, $(length(merged["results"])) searches and $(length(merged["mirrors"])) ",
            "linked to their mirror images, from $(length(runs)) runs, into $(c["outfile"])")
    flush(stdout)
    return load_classfile(c["outfile"])
end

"""
    keep_missed(work, stage)

Narrow the run of `work` to the entries whose warm start in `stage`'s class file, merged, found no witness,
and their mirror links, in its targets.jld2, so that the stages after it run only those. Reads the entries
from the stage's chunks file, which keeps them all, so that it can run again.
"""
function keep_missed(work, stage)
    c = load_chunks(work, stage)
    ws = load_classfile(c["outfile"])
    missed = [e for e in c["entries"] if ws["results"][e.key].witness == 0]
    missedkeys = Set(e.key for e in missed)
    mirrors = Dict{Any,Any}(key => source for (key, source) in c["mirrors"] if source in missedkeys)
    t = load(targetspath(work))
    save_whole(targetspath(work); entries=missed, mirrors, params=t["params"], outfiles=t["outfiles"], label=t["label"])
    println("=== $(c["label"]): the warm start found a witness for $(length(c["entries"]) - length(missed)) of ",
            "$(length(c["entries"])) searched; the full search for the other $(length(missed))")
    flush(stdout)
end
