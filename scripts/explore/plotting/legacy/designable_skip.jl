# Investigating the example of designable child rules from undesignable parent rules.
#
# Run from Crafts.jl with `julia --project=scripts scripts/explore/plotting/legacy/designable_skip.jl`.

using Roly, Crafts
using Crafts: VertexMergedForm, merge_species, merge_vertices, texstring
import JLD2
include("../../../lib/paths.jl")
include("../../../lib/targetmatrices.jl")
include("../../../lib/polyformfrommatrix.jl")
include("../../../lib/designabletargettree.jl")
include("../../../lib/plotting/plotbindingrules.jl")
include("../../../lib/plotting/plothasse.jl")

target = polyform_from_matrix(TargetInstantiators.SQMATS["tetrominoes"]["S"], UnitSquare)

const SystemPair = @NamedTuple{rules::BindingRules, vmf::VertexMergedForm}

const LAYOUT = fully_addressable_layouts([target])[1]

s1 = SystemPair((fully_addressable_designs([target], UnitSquare), VertexMergedForm(4, UnitSquare)))
s2 = SystemPair((merge_species(s1.rules, 2, 3, 2), merge_vertices(s1.vmf, 2, 3, 2)))
s3 = SystemPair((merge_species(s1.rules, 2, 4, 3), merge_vertices(s1.vmf, 2, 4, 3)))
s4 = SystemPair((merge_species(s1.rules, 3, 4, 1), merge_vertices(s1.vmf, 3, 4, 1))) # undesignable
# Original species 4 is species 3 of s2, so this is the merge of s3 done on s2, and the common child of s2-s4.
s5 = SystemPair((merge_species(s2.rules, 2, 3, 3), merge_vertices(s2.vmf, 2, 3, 3))) # 2 species

allsys = [s1, s2, s3, s4, s5]
vmftex = [texstring(s.vmf) for s in allsys]

titles = [Makie.latexstring(vmftex[1], "-designable"),
          Makie.latexstring(vmftex[2], "-designable"),
          Makie.latexstring(vmftex[3], "-designable"),
          Makie.latexstring(vmftex[4], "-undesignable"),
          Makie.latexstring(vmftex[5], "-designable")]

# plot_polygonrules([s.rules for s in allsys]; titles=titles, arrangement=[0 1 0; 1 1 1; 0 1 0],
#                   filename=datapath("explore", "legacy", "undesignable-not-inherited", "rules-comparison.png"), edgewidth = 10, titlesize = 20)

plot_hasse_diagram(s::SystemPair; sysnumber=0) = plot_hasse_diagram(s.rules;
                                                                    filename=figspath("legacy", "undesignable-not-inherited", "s$(sysnumber)-hasse.png"),
                                                                    target=implied_structure(s.rules, s.vmf, LAYOUT))

# for i=1:5
#     println(i)
#     plot_hasse_diagram(allsys[i]; sysnumber=i)
# end

# The two-species designs the search found for the S tetromino, for comparison.

srulesets, _ = JLD2.load(datapath("explore", "legacy", "cdtres-tetrominoes.jld2"), "singles")["S"]
twospecies = findall(r -> nspecies(r) == 2, srulesets)

# The merged form of each, the only one taking the bonds of the S to exactly those of the rule set with
# original species 1 kept upright in species 1, and so the exact target it implies, as noted beside it: the
# structure of that index in `structures`, and the level of the Hasse diagram it first appears on.
twospecies_vmfs = Dict(6 => VertexMergedForm([[(1, 0), (4, 2)], [(2, 0), (3, 2)]], 4),           # 6, level 1
                       7 => VertexMergedForm([[(1, 0), (2, 3), (3, 1)], [(4, 0)]], 4),           # 12, level 3
                       8 => VertexMergedForm([[(1, 0), (2, 2), (3, 1)], [(4, 0)]], 4),           # 17, level 3
                       9 => VertexMergedForm([[(1, 0), (4, 1)], [(2, 0), (3, 2)]], 4))           # 11, level 2

for k in twospecies
    println("S rule set ", k)
    plot_hasse_diagram(srulesets[k]; title=Makie.latexstring(texstring(twospecies_vmfs[k])),
                       target=implied_structure(srulesets[k], twospecies_vmfs[k], LAYOUT),
                       filename=figspath("legacy", "undesignable-not-inherited", "two-species-designs", "S$(k)-hasse.png"))
end

plot_polygonrules(srulesets[twospecies]; titles=["S rule set $k" for k in twospecies], ncols=2,
                  filename=figspath("legacy", "undesignable-not-inherited", "two-species-designs", "rules-comparison.png"),
                  edgewidth=10, titlesize=20)
