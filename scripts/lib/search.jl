### The search for rule sets under which targets stay designable, see search/vmfsearch.jl. Needs Convex and
### HiGHS, as the scripts environment has them.

using Crafts, Roly, Graphs, Convex, HiGHS
using Base.Threads
using Crafts: merge_species, _canonicalforms, canonical_id
using Crafts: VertexMergedForm, VertexAtRotation, merge_vertices, placements, isdescendable, get_map_from_perm,
              AncestorSet, hasancestor, TargetSymmetry, apply_symmetry, orbit, project_form

include("search/enumeration.jl")
include("search/forms.jl")
include("search/vmfsearch.jl")
include("search/warmstart.jl")
include("search/lifting.jl")
