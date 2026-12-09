### D: the warm starts' chunks merged into their class file, then the run narrowed to the entries they found
### no witness for, see `merge_chunks` and `keep_missed`. The full searches' chunks of an earlier try are
### deleted first, so that, if the merge refuses, the full searches find none rather than those.

include("../lib/core.jl")
include("../lib/stages.jl")

rm(chunkspath(workdir(), "full"); force=true)
merge_chunks(workdir(), "warm")
keep_missed(workdir(), "warm")
