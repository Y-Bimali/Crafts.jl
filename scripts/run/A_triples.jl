### A, for triples: the run's targets.jld2, see `write_targets`, and polyominoes.jld2, the polyominoes the
### keys number. The triples are every set of three distinct polyominoes of up to MAXCELLS cells with no
### symmetry and a loop, a set and its mirror image's searched once, see `triple_entries`. From the
### environment, as slurm/triple-pilot-run.sh sets it: MAXCELLS; MAXSIZE, MAXPOLYS, GREED and TIES, for the
### searches, see `search_params` and `TRIPLES_PARAMS`; SINGLES, a results folder, and PAIRS, results folders
### separated by `:`, holding the searches to lift statuses from, each optional. Run E after this.

include("../lib/classes/polyominoes.jl")
include("../lib/analysis/geometry.jl")
include("../lib/stages.jl")

const MAXCELLS = parse(Int, ENV["MAXCELLS"])
MAXCELLS in POLY_SIZES || error("MAXCELLS=$MAXCELLS is not among the sizes $POLY_SIZES")
singles, pairs = get(ENV, "SINGLES", ""), filter(!isempty, split(get(ENV, "PAIRS", ""), ':'))

c1loop(n, i) = (g = polyomino_geometry(POLYS[n][i]); g.symmetry == :C1 && g.loops > 0)
pieces = [(n, i) for n in first(POLY_SIZES):MAXCELLS for i in classkeys(n) if c1loop(n, i)]
entries, mirrors, lacking = triple_entries(pieces; singles=isempty(singles) ? nothing : singles, pairs)
label = "c1loops-le$MAXCELLS"
println("=== $(length(pieces)) polyominoes of up to $MAXCELLS cells with no symmetry and a loop: ",
        join(("$n#$i" for (n, i) in pieces), " "))
println("    lifts from singles in ", isempty(singles) ? "none" : singles, ", pairs in ",
        isempty(pairs) ? "none" : join(pairs, ", "), isempty(lacking) ? "; none lacking" :
        "; lacking, of the triples searched: " * join(("$k for $v" for (k, v) in sort!(collect(lacking))), ", "))
write_targets(workdir(), entries, mirrors; params=Dict("full" => search_params(TRIPLES_PARAMS)),
              outfiles=Dict("full" => triplesfile(label)), label="triples $label")
save_whole(polypath("polyominoes.jld2"); matrices=POLYS, partners=PARTNERS)
