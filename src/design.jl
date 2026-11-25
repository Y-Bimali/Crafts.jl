"""
    lineardesign(M, idxs; optimizer, kwargs...)
    lineardesign(asys::AssemblySystem, idxs; optimizer, kwargs...)

Find parameters `ξ` that make the target structures `idxs` the only ones at zero excess free energy.

  - `idxs`: index or indices of the target structures
  - `optimizer`: any `MathOptInterface` optimizer, e.g. `Clarabel.Optimizer`. Configure solver
    tolerances on the optimizer itself, with `MOI.OptimizerWithAttributes`
  - `preprocess = true`: drop structures built from particles or bonds the targets do not use
  - `refine = true`: if the targets are not designable on their own, optimize for the smallest
    designable set containing them
  - `atol = 1e-6`: tolerance for deciding that a structure sits at zero excess free energy
  - `silent = true`: suppress solver output
  - `infval = 100`: finite stand-in for infinite parameters

Returns `(ξ, residual)`, where `residual` is the largest excess free energy left among the
non-targets. Requires `Convex` to be loaded.
"""
function lineardesign end

"""
    isdesignable(M, idxs; optimizer, kwargs...)
    isdesignable(asys::AssemblySystem, idxs; optimizer, kwargs...)

Returns `true` if there exists a choice of parameters that leads to 100% yield for the structures with indices `idxs`.

Runs [`lineardesign`](@ref) and asks whether its residual, the largest excess free energy left among
the non-targets, sits below `-atol`. A non-target within `atol` cannot be suppressed relative
to the targets, so the targets are designable exactly when none is.

Requires `Convex` to be loaded.
"""
function isdesignable(M::AbstractMatrix, idxs; atol=1e-6, kwargs...)
    _, residual = lineardesign(M, idxs; kwargs..., refine=false, atol)
    return residual < -atol
end

"""
    designable_hull(M, idxs; optimizer, silent=true, slacks=false)
    designable_hull(asys::AssemblySystem, idxs; optimizer, silent=true, slacks=false)

Return the smallest designable set containing the structures `idxs`, sorted: the structures on the
smallest face of the cone spanned by the rows of `M` that contains the targets. So `idxs` are
designable, as in [`isdesignable`](@ref), exactly when this is `sort(unique(idxs))`.

Solves the linear program maximizing the sum of slacks `t`, with `M[idxs, :] * ξ == 0`,
`M[k, :] * ξ + t[k] <= 0` and `0 <= t[k] <= 1` for every other structure `k`, and `ξ` free. A structure
can be pushed below zero exactly when it lies off that face, and then, `ξ` being free to scale, as far
as wanted, so at the optimum every slack is 0, on the face, or 1, off it, with nothing in between to
set a tolerance for. The structures with a slack under one half are on it.

With `slacks`, returns `(hull, t, status)` instead: `t` the slack of every structure, 0 for the targets,
and `status` the solver's termination status, which is then not warned about. A slack away from 0 and 1,
or a status other than `OPTIMAL`, means the solve went wrong.

Requires `Convex` to be loaded.
"""
function designable_hull end

"""
    maxyielddesign(M, idxs; omegas, maxdensity, optimizer, kwargs...)
    maxyielddesign(asys::AssemblySystem, idxs; maxdensity, optimizer, kwargs...)

Maximize the yield of the target structures `idxs` within a bond energy budget.

  - `idxs`: index or indices of the target structures
  - `maxdensity`: cap on the total particle density, in the units `omegas` is expressed in
  - `relative_yields = nothing`: densities to hold the targets at, relative to each other, one entry
    per target; `nothing` holds them equal
  - `omegas`: entropic partition function of every structure
  - `energy_budget = 1`: cap on the bond energies, applied to `energy_measure` of them
  - `energy_measure = mean`: what the budget bounds, e.g. `mean` or `maximum`
  - `uniform_energy = false`: hold every bond type at the same energy
  - `target_stoichiometry = false`: keep the particle densities in the targets' stoichiometric ratio
  - `optimizer`: any `MathOptInterface` optimizer, e.g. `Clarabel.Optimizer`
  - `preprocess`, `silent`, `infval`: as in [`lineardesign`](@ref)

The budget is a cap, not a target: bond energy also favours the larger off-target structures, so the
solution can come in under it.

`target_stoichiometry` is a cap too, since holding the ratios exactly is not a convex constraint. It
caps each species at the targets' ratio, which leaves under-supply allowed; that is expected to bind
rather than to relax, and a warning reports the solves where it does not.

Returns `(ξ, residual)`, where `residual` is `log Σ_{j∉idxs} ρ_j/ρ_i`. Requires `Convex` to be loaded.
"""
function maxyielddesign end

"""
    minenergydesign(M, idxs; minyield, omegas, maxdensity, optimizer, kwargs...)
    minenergydesign(asys::AssemblySystem, idxs; minyield, maxdensity, optimizer, kwargs...)

Find the weakest bonds that still reach a yield of `minyield` for the target structures `idxs`.

The inverse of [`maxyielddesign`](@ref): the yield enters as a constraint and the bond energies
become the objective.

  - `minyield`: yield the targets must reach, as a fraction of all structures present
  - `energy_measure = mean`: what is minimized, e.g. `mean` or `maximum` of the bond energies
  - `uniform_energy = false`: hold every bond type at the same energy
  - `target_stoichiometry = false`: as in [`maxyielddesign`](@ref), and a cap there too
  - other arguments as in [`maxyielddesign`](@ref), `energy_budget` excepted: here the energy is the
    objective, not a constraint

Returns `(ξ, residual)`, where `residual` is the achieved `energy_measure`. Requires `Convex` to be
loaded.
"""
function minenergydesign end

for f in (:lineardesign, :maxyielddesign, :minenergydesign, :designable_hull)
    @eval function $f(args...; kwargs...)
        throw(ArgumentError("`" * $(string(f)) * "` needs Convex.jl and a solver. Run " *
                            "`using Convex, Clarabel` and pass `optimizer=Clarabel.Optimizer`."))
    end
end

lineardesign(asys::AssemblySystem, idxs; kwargs...) =
    lineardesign(compositionmatrix(asys), idxs; kwargs...)
maxyielddesign(asys::AssemblySystem, idxs; kwargs...) =
    maxyielddesign(compositionmatrix(asys), idxs; omegas=partitionfunctions(asys), kwargs...)
minenergydesign(asys::AssemblySystem, idxs; kwargs...) =
    minenergydesign(compositionmatrix(asys), idxs; omegas=partitionfunctions(asys), kwargs...)
isdesignable(asys::AssemblySystem, idxs; kwargs...) =
    isdesignable(compositionmatrix(asys), idxs; kwargs...)
designable_hull(asys::AssemblySystem, idxs; kwargs...) =
    designable_hull(compositionmatrix(asys), idxs; kwargs...)

# Drops structures that contain bonds or particles absent from the targets, since no choice of
# parameters can suppress them relative to the targets.
function _preprocessdesign(M, idxs)
    nstructs, npars = size(M)

    D = M[idxs, :]
    element_mask = vec(sum(D; dims=1) .!= 0)
    all(element_mask) && return ones(Bool, nstructs), ones(Bool, npars), idxs

    structure_mask = vec((M * .!element_mask) .== 0)
    new_idxs = [sum(structure_mask[1:i]) for i in idxs]

    return structure_mask, element_mask, new_idxs
end
