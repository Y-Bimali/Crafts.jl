using Test
using Crafts, Roly
using ForwardDiff, LinearAlgebra, NonlinearSolve, StaticArrays, Random, Statistics, Graphs
using Convex, Clarabel, HiGHS

@testset "Crafts" verbose=true begin
    include("bondpotential.jl")
    include("assemblysystem.jl")
    include("yieldcalc.jl")
    include("reactions.jl")
    include("kinetics.jl")
    include("stability.jl")
    include("rates.jl")
    include("design.jl")
    include("bindingruledesign.jl")
    include("vertexmergedform.jl")
end