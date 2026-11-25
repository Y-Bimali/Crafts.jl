module CraftsConvexExt

using Crafts, Convex, Statistics
using Crafts: _nspecies, _preprocessdesign, infapprox

const MOI = Convex.MOI

_asindices(idxs) = idxs isa Number ? [Int(idxs)] : collect(Int, idxs)

# A failed solve still leaves values on the variable, and they generally violate the constraints, so
# the termination status has to be checked before those values are handed back.
function _checkstatus(status, what)
    status == MOI.OPTIMAL && return nothing
    if status in (MOI.INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED)
        throw(ArgumentError("no parameters satisfy the $what problem; the requested yields or " *
                            "concentration bounds cannot be met at once"))
    elseif status == MOI.DUAL_INFEASIBLE
        throw(ArgumentError("the $what problem is unbounded; constrain the bond energies or the " *
                            "total concentration"))
    end
    @warn "The $what solver returned $status; the result may be inaccurate, proceed with care."
    return nothing
end

# Everything maxyielddesign and minenergydesign share: the preprocessed system, the ratio objective
# ρ_j/ρ_i for non-targets, the total particle density, and the relative-yield equalities.
function _designterms(M, idxs, omegas, relative_yields, preprocess)
    idxs = _asindices(idxs)
    nμ = _nspecies(M)

    if preprocess
        structure_mask, element_mask, idxs = _preprocessdesign(M, idxs)
        M = M[structure_mask, element_mask]
        omegas = omegas[structure_mask]
        missing_pars = findall(.!element_mask)
        nμ -= count(<=(nμ), missing_pars)
    else
        missing_pars = Int[]
    end

    i = first(idxs)
    others = setdiff(axes(M, 1), idxs)

    A = M[others, :] .- M[i, :]'
    s = omegas[others] ./ omegas[i]
    ns = vec(sum(M[:, 1:nμ]; dims=2))

    rest = idxs[2:end]
    dMs = M[[i], :] .- M[rest, :]
    rs = log.(relative_yields[1] .* omegas[rest]) .- log.(relative_yields[2:end] .* omegas[i])

    return (; M, omegas, nμ, idxs, A, s, ns, dMs, rs, missing_pars)
end

# The bond energies as a vector of scalar expressions rather than the slice `x[(nμ + 1):end]`.
# Convex cannot iterate an expression, so `mean` of a slice fails while `mean` of this vector builds
# the same affine atom; `maximum` and anything else the caller passes work on either.
_bondenergies(x, nμ, npars) = [x[i] for i in (nμ + 1):npars]

# Ties every bond type to a single energy by equating neighbouring entries, which stays affine. With
# one bond type there is nothing to tie.
function _adduniform!(constraints, x, nμ, npars)
    npars > nμ + 1 && push!(constraints, x[(nμ + 2):npars] == x[(nμ + 1):(npars - 1)])
    return constraints
end

# The density of species i sums over every structure containing it, so holding the ratios φ_i : N_i
# fixed would equate two log-sum-exps, which is not a convex constraint: `logsumexp(ξ) <= c` is
# convex but `>= c` is not. What is convex is capping each species at its stoichiometric share of
# `maxdensity`, which is the same statement with the scale pinned rather than free — with a free
# scale the caps say nothing at all, since it can be sent to infinity. The shares sum to
# `maxdensity`, so these replace the total-density cap rather than joining it, and they are tight
# exactly when the mixture sits at the targets' stoichiometry.
function _stoichiometry(t, relative_yields, maxdensity)
    N = t.M[:, 1:(t.nμ)]
    counts = vec(sum(relative_yields .* N[t.idxs, :]; dims=1))
    all(>(0), counts) ||
        throw(ArgumentError("`target_stoichiometry` needs every species to appear in the targets, " *
                            "but species $(findall(iszero, counts)) do not. Use `preprocess=true` " *
                            "to drop them."))
    return N, maxdensity .* counts ./ sum(counts)
end

function _addstoichiometry!(constraints, x, t, N, shares)
    for i in axes(N, 2)
        # Structures without species i contribute nothing and would take log(0) here.
        rows = findall(>(0), view(N, :, i))
        push!(constraints,
              Convex.logsumexp(t.M[rows, :] * x + log.(t.omegas[rows] .* N[rows, i])) <=
              log(shares[i]))
    end
    return constraints
end

# Starving a species suppresses the targets themselves, which both objectives resist, so every cap
# is expected to bind. Where one does not, the answer is off stoichiometry and has to say so.
function _checkstoichiometry(t, ξ, N, shares; rtol=1e-3)
    ρ = t.omegas .* exp.(t.M * ξ)
    slack = findall(vec(sum(N .* ρ; dims=1)) .< shares .* (1 - rtol))
    isempty(slack) || @warn "The stoichiometry caps came back slack for species $slack, which are " *
                            "under-supplied relative to the targets; the densities are not at the " *
                            "target stoichiometry."
    return nothing
end

function _restore(ξ, missing_pars, infval)
    for m in missing_pars
        insert!(ξ, m, -Inf)
    end
    return infapprox(ξ, infval)
end

function Crafts.lineardesign(M::AbstractMatrix, idxs; optimizer, preprocess=true, refine=true,
                             atol=1e-6, silent=true, infval=100)
    idxs = _asindices(idxs)

    if preprocess
        structure_mask, element_mask, idxs = _preprocessdesign(M, idxs)
        M = M[structure_mask, element_mask]
        missing_pars = findall(.!element_mask)
    else
        missing_pars = Int[]
    end
    
    others = setdiff(axes(M, 1), idxs)
    if isempty(others)
        # every structure left is a target, so there is nothing to suppress
        ξ = zeros(size(M, 2))
        residual = -Inf
    else
        x = Variable(size(M, 2))
        problem = minimize(maximum(M[others, :] * x), M[idxs, :] * x == 0, x >= -1, x <= 1)
        Convex.solve!(problem, optimizer; silent)
        _checkstatus(problem.status, "lineardesign")
        ξ = vec([x.value;])
        residual = problem.optval
    end

    # Structures that also sit at zero excess free energy cannot be suppressed; if the caller allows
    # it, design for the smallest designable set that contains the targets instead.
    chimeras = setdiff(findall(isapprox.(M * ξ, 0.0; atol=atol)), idxs)
    if refine && !isempty(chimeras)
        @warn "Target set is not designable, optimizing for minimal enclosing designable set..."
        ξ, residual = Crafts.lineardesign(M, union(idxs, chimeras); optimizer, preprocess=false,
                                          refine=false, atol, silent, infval)
    end

    return _restore(ξ, missing_pars, infval), residual
end

# The optimizer for an LP built directly in MathOptInterface: the optimizer itself when it takes the
# LP's constraints as they come and can be built one at a time, as HiGHS can, and otherwise behind a
# cache and bridges, which reformulate them for any solver, Clarabel among them, at some cost.
function _lpoptimizer(optimizer)
    opt = MOI.instantiate(optimizer)
    affine = MOI.ScalarAffineFunction{Float64}
    MOI.supports_incremental_interface(opt) &&
        MOI.supports_constraint(opt, MOI.VariableIndex, MOI.Interval{Float64}) &&
        MOI.supports_constraint(opt, affine, MOI.EqualTo{Float64}) &&
        MOI.supports_constraint(opt, affine, MOI.LessThan{Float64}) &&
        MOI.supports(opt, MOI.ObjectiveFunction{affine}()) && return opt
    return MOI.Bridges.full_bridge_optimizer(MOI.Utilities.CachingOptimizer(MOI.default_cache(opt, Float64), opt),
                                             Float64)
end

# Row `k` of `M` as an affine function of the variables `x`, plus the variable `s` if one is given.
function _rowfunction(M, k, x, s=nothing)
    terms = [MOI.ScalarAffineTerm(Float64(M[k, j]), x[j]) for j in axes(M, 2) if !iszero(M[k, j])]
    isnothing(s) || push!(terms, MOI.ScalarAffineTerm(1.0, s))
    return MOI.ScalarAffineFunction(terms, 0.0)
end

# Built in MathOptInterface rather than Convex: on LPs this small, Convex's modeling layer took most of
# the time, and ran one LP at a time however many threads called it.
function Crafts.designable_hull(M::AbstractMatrix, idxs; optimizer, silent=true, slacks=false)
    targets = sort!(unique(_asindices(idxs)))
    others = setdiff(axes(M, 1), targets)
    isempty(others) && return slacks ? (targets, zeros(size(M, 1)), MOI.OPTIMAL) : targets

    model = _lpoptimizer(optimizer)
    MOI.set(model, MOI.Silent(), silent)
    ξ = MOI.add_variables(model, size(M, 2))
    t = MOI.add_variables(model, length(others))
    for x in t
        MOI.add_constraint(model, x, MOI.Interval(0.0, 1.0))
    end
    for k in targets
        MOI.add_constraint(model, _rowfunction(M, k, ξ), MOI.EqualTo(0.0))
    end
    for (i, k) in enumerate(others)
        MOI.add_constraint(model, _rowfunction(M, k, ξ, t[i]), MOI.LessThan(0.0))
    end
    MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
    MOI.set(model, MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(),
            MOI.ScalarAffineFunction(MOI.ScalarAffineTerm.(1.0, t), 0.0))
    MOI.optimize!(model)

    # With `slacks` the status is handed back rather than warned about. The problem is always feasible,
    # at ξ = 0, and bounded, by t <= 1, so any status but OPTIMAL is the solver's.
    status = MOI.get(model, MOI.TerminationStatus())
    slacks || _checkstatus(status, "designable_hull")
    # A failed solve can leave no values at all, and NaN then marks every slack as neither 0 nor 1.
    tvalues = MOI.get(model, MOI.ResultCount()) > 0 ? MOI.get(model, MOI.VariablePrimal(), t) :
              fill(NaN, length(t))
    hull = sort!([targets; others[tvalues .< 0.5]])
    slacks || return hull
    tall = zeros(size(M, 1))
    tall[others] = tvalues
    return hull, tall, status
end

function Crafts.maxyielddesign(M::AbstractMatrix, idxs; omegas, maxdensity, relative_yields=nothing,
                               energy_budget=1, energy_measure=mean, uniform_energy=false,
                               target_stoichiometry=false, optimizer, preprocess=true, silent=true,
                               infval=100)
    nidx = idxs isa Number ? 1 : length(idxs)
    relative_yields = something(relative_yields, ones(nidx))
    t = _designterms(M, idxs, omegas, relative_yields, preprocess)

    npars = size(t.M, 2)
    if npars > 1
        x = Variable(npars)
        constraints = Convex.Constraint[energy_measure(_bondenergies(x, t.nμ, npars)) <= energy_budget]
        uniform_energy && _adduniform!(constraints, x, t.nμ, npars)
        if target_stoichiometry
            N, shares = _stoichiometry(t, relative_yields, maxdensity)
            _addstoichiometry!(constraints, x, t, N, shares)
        else
            push!(constraints,
                  Convex.logsumexp(t.M * x + log.(t.omegas) + log.(t.ns)) <= log(maxdensity))
        end
        isempty(t.rs) || push!(constraints, t.dMs * x == t.rs)

        problem = minimize(Convex.logsumexp(t.A * x + log.(t.s)), constraints)
        Convex.solve!(problem, optimizer; silent)
        _checkstatus(problem.status, "maxyielddesign")
        ξ = vec(x.value)
        residual = problem.optval
        target_stoichiometry && _checkstoichiometry(t, ξ, N, shares)
    else
        ξ = [0.0]
        residual = -Inf
    end

    return _restore(ξ, t.missing_pars, infval), residual
end

function Crafts.minenergydesign(M::AbstractMatrix, idxs; minyield, omegas, maxdensity,
                                relative_yields=nothing, energy_measure=mean, uniform_energy=false,
                                target_stoichiometry=false, optimizer, preprocess=true, silent=true,
                                infval=100)
    nidx = idxs isa Number ? 1 : length(idxs)
    relative_yields = something(relative_yields, ones(nidx))

    # The relative-yield equalities pin ρ_j/ρ_i, so the targets hold a fixed multiple K of ρ_i and
    # their combined yield is K/(K+R). A floor on that yield is an upper bound on R.
    K = sum(relative_yields) / relative_yields[1]
    0 < minyield < 1 || throw(ArgumentError("`minyield` must lie in (0, 1)."))

    t = _designterms(M, idxs, omegas, relative_yields, preprocess)

    npars = size(t.M, 2)
    if npars > 1
        x = Variable(npars)
        constraints = Convex.Constraint[Convex.logsumexp(t.A * x + log.(t.s)) <=
                                        log(K * (1 - minyield) / minyield)]
        uniform_energy && _adduniform!(constraints, x, t.nμ, npars)
        if target_stoichiometry
            N, shares = _stoichiometry(t, relative_yields, maxdensity)
            _addstoichiometry!(constraints, x, t, N, shares)
        else
            push!(constraints,
                  Convex.logsumexp(t.M * x + log.(t.omegas) + log.(t.ns)) <= log(maxdensity))
        end
        isempty(t.rs) || push!(constraints, t.dMs * x == t.rs)

        problem = minimize(energy_measure(_bondenergies(x, t.nμ, npars)), constraints)
        Convex.solve!(problem, optimizer; silent)
        _checkstatus(problem.status, "minenergydesign")
        ξ = vec(x.value)
        residual = problem.optval
        target_stoichiometry && _checkstoichiometry(t, ξ, N, shares)
    else
        ξ = [0.0]
        residual = -Inf
    end

    return _restore(ξ, t.missing_pars, infval), residual
end

end # module CraftsConvexExt
