### B: the run's entries in NW chunks for the warm starts, see `chunk_targets`.

include("../lib/core.jl")
include("../lib/stages.jl")

chunk_targets(workdir(), "warm", parse(Int, ENV["NW"]))
