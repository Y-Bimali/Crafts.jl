### A, for a class of singles: the run's targets.jld2, see `write_targets`, and polyominoes.jld2, the
### polyominoes the keys number. From the environment, as slurm/run.sh sets it: CLASS, as `7`; MAXSIZE,
### MAXPOLYS and GREED, for the searches, see `search_params`. No warm starts: run E after this, not B.

include("../lib/classes/polyominoes.jl")
include("../lib/stages.jl")

const CLASS = parseclass(ENV["CLASS"])
length(CLASS) == 1 || error("CLASS=$(ENV["CLASS"]) is not a class of singles, as 7")

entries, mirrors = single_entries(only(CLASS))
write_targets(workdir(), entries, mirrors; params=Dict("full" => search_params(SINGLES_PARAMS)),
              outfiles=Dict("full" => classfile(CLASS...)), label=classlabel(CLASS))
save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
