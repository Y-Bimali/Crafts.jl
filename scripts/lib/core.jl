### Loads what every script of the searches needs, for any kind of target: where data goes, the targets'
### shapes, the search, and the store of its results. A kind of target, as lib/classes/polyominoes.jl, loads
### it and adds its own; the stages of a run after A load only this, before lib/stages.jl.

include("paths.jl")
include("targets.jl")
include("search.jl")
include("store.jl")
