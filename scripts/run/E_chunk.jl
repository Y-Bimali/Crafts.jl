### E: the run's entries in NF chunks for the full searches, costliest first if they have a cost, see
### `chunk_targets`.

include("../lib/core.jl")
include("../lib/stages.jl")

chunk_targets(workdir(), "full", parse(Int, ENV["NF"]))
