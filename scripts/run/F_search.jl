### F: the full searches of one chunk, the chunk's number the command line's, see `run_chunk`.

include("../lib/core.jl")
include("../lib/stages.jl")

run_chunk(workdir(), "full", parse(Int, only(ARGS)), search_entry)
