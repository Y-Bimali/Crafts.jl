### A, for the triples with one 7: every three distinct polyominoes of up to 7 cells with no symmetry and a
### loop, exactly one of 7 cells. No lifts: in the quads, they skipped 0.09% of the enumerations, about 2% of
### the structures, for about as long spent looking them up. See `write_sets` for the settings it reads, and
### slurm/sets-run.sh.

include("../../lib/classes/sets.jl")

write_sets(3, "c1loops-le7-one7", c1loop_pieces(7), "of up to 7 cells with no symmetry and a loop, one of 7";
           select=s -> count(p -> p[1] == 7, s) == 1, lifts=false)
