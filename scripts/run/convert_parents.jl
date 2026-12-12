### Converts files of searches written before 2026-12-11, whose compact outputs hold the network as `edges`,
### a column per edge, to the store's encoding of it as each system's parents, see `_packparents` in
### lib/store.jl, with `nvariants` narrowed, and saves them compressed. It converts the compact outputs, of
### searches or warm starts, that are the values of a file's `results`, as in class files, chunk files and
### the test fixture, or its `compact`, and keeps every other dataset as it is. Each converted output is
### checked to give the same first parents, edges and variants as before, and the file saved is checked to
### read back as converted, before it replaces the old one. A file with nothing to convert is left alone,
### so files can be given again. From Crafts.jl/scripts:
###     julia --project run/convert_parents.jl FILE...
### For the files a run made with code from before then, as the pairs 7-7 copied from the cluster.

include("../lib/core.jl")

"""
    convert_compact(c)

Return `c`, a compact output with `edges`, as `compact_output` makes one now, its fields in the same order,
and `true`; or `c` itself and `false` if it has no `edges`. Errors if the two disagree.
"""
function convert_compact(c)
    hasproperty(c, :edges) || return c, false
    edges = [(Int(s), Int(d)) for (s, d) in eachcol(c.edges)]
    network = _packparents(edges, c.expanded)
    fields = Pair{Symbol,Any}[]
    for (k, v) in pairs(c)
        k == :edges ? append!(fields, pairs(network)) : push!(fields, k => (k == :nvariants ? _narrowsize(Int.(v)) : v))
    end
    new = (; fields...)
    parents = zeros(Int, length(c.expanded))
    foreach(((s, d),) -> parents[d] = parents[d] == 0 ? s : min(parents[d], s), edges)
    _firstparents(new) == parents || error("the first parents differ")
    sort!(stored_edges(new)) == sort!(edges) || error("the edges differ")
    Int.(new.nvariants) == Int.(c.nvariants) || error("the variants differ")
    return new, true
end

function convert_file(path)
    data = load(path)
    nconverted = 0
    if haskey(data, "results")
        res = data["results"]
        converted = Dict{keytype(res),Any}()
        for (k, c) in res
            converted[k], did = convert_compact(c)
            nconverted += did
        end
        data["results"] = converted
    end
    if haskey(data, "compact")
        data["compact"], did = convert_compact(data["compact"])
        nconverted += did
    end
    if nconverted == 0
        println("$path: nothing to convert, left alone")
        return
    end
    part = "$path.part-convert-$(getpid())"
    jldsave(part, true; (Symbol(k) => v for (k, v) in data)...)
    back = load(part)
    all(k -> isequal(back[k], data[k]), keys(data)) && Set(keys(back)) == Set(keys(data)) ||
        (rm(part); error("$path: the converted file does not read back as converted"))
    before = filesize(path)
    mv(part, path; force=true)
    println("$path: $nconverted converted, $(round(before / 1e6; digits=1)) MB to $(round(filesize(path) / 1e6; digits=1)) MB")
    flush(stdout)
end

foreach(convert_file, ARGS)
