### A, for a class of pairs: the run's targets.jld2, see `write_targets`, and polyominoes.jld2, the
### polyominoes the keys number. From the environment, as slurm/run.sh sets it: CLASS, as `6-7`; MAXSIZE,
### MAXPOLYS, GREED and TIES, for the searches, see `search_params`; SINGLES, a results folder with the
### singles' searches of both sizes, for the warm starts and the cost of each full search, see `pair_entries`,
### and BUDGET, the warm starts' enumerations, or `nothing`. Without SINGLES, no warm starts.

include("../lib/classes/polyominoes.jl")
include("../lib/stages.jl")

const CLASS = parseclass(ENV["CLASS"])
length(CLASS) == 2 || error("CLASS=$(ENV["CLASS"]) is not a class of pairs, as 6-7")
const SINGLES = get(ENV, "SINGLES", "")

entries, mirrors = pair_entries(CLASS...; singles=isempty(SINGLES) ? nothing : SINGLES)
params, outfiles = Dict{String,Any}("full" => search_params(PAIRS_PARAMS)), Dict("full" => classfile(CLASS...))
if !isempty(SINGLES)
    budget = ENV["BUDGET"] == "nothing" ? nothing : parse(Int, ENV["BUDGET"])
    params["warm"], outfiles["warm"] = warm_params(params["full"], budget), warmstartfile(CLASS...)
end
write_targets(workdir(), entries, mirrors; params, outfiles, label=classlabel(CLASS))
save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
