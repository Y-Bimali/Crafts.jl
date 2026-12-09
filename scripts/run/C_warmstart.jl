### C: the warm starts of one chunk, the chunk's number the command line's, see `run_chunk`.

include("../lib/core.jl")
include("../lib/stages.jl")

run_chunk(workdir(), "warm", parse(Int, only(ARGS)), warmstart_entry)
