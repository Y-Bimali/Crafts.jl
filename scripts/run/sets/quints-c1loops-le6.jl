### A, for the quints: every five distinct polyominoes of up to 6 cells with no symmetry and a loop.
### See `write_sets` for the settings it reads, and slurm/sets-run.sh.

include("../../lib/classes/sets.jl")

write_sets(5, "c1loops-le6", c1loop_pieces(6), "of up to 6 cells with no symmetry and a loop")
