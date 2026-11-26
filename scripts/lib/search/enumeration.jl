### The bounded check and the structure enumeration of a rule set, and the designable hull LP.

# HiGHS's dual simplex without presolve, and its primal simplex with presolve for the rare LP the first gets
# wrong. See DECISIONS.md.
const HULL_OPTIMIZER = Convex.MOI.OptimizerWithAttributes(HiGHS.Optimizer, "presolve" => "off")
const HULL_FALLBACK = Convex.MOI.OptimizerWithAttributes(HiGHS.Optimizer, "simplex_strategy" => 4)

"""
    hull_lp(M, idxs)

Return `designable_hull(M, idxs; slacks=true)`, `(hull, slacks, status)`, solved with `HULL_OPTIMIZER`, or,
if that does not end `OPTIMAL`, with `HULL_FALLBACK`.
"""
function hull_lp(M, idxs)
    out = designable_hull(M, idxs; optimizer=HULL_OPTIMIZER, slacks=true)
    last(out) == Convex.MOI.OPTIMAL && return out
    return designable_hull(M, idxs; optimizer=HULL_FALLBACK, slacks=true)
end

"""
    BoundedStatus

Outcome of `enumerate_bounded`. `TooLarge` and `Unbounded` carry over to every rule set merged from one,
since a merge keeps every bond. `TooManyStructures` does not, since a merge can make distinct structures
into one.
"""
@enum BoundedStatus Unevaluated Bounded TooManyStructures TooLarge Unbounded

_inherited(status::BoundedStatus) = status == TooLarge || status == Unbounded

"""
    legacy_maxlength(rules::BindingRules)

Return the snake length the `isbounded` of Roly v0.3.0 searched up to: the number of states a chain of
`rules` can end in, a species, a binding site and a distinct twist, plus 2. See DECISIONS.md.
"""
function legacy_maxlength(rules::BindingRules)
    total = 0
    for i in 1:nspecies(rules)
        ps = species(rules, i)
        for k in 1:nsites(ps)
            site = bindingsite(ps, k)
            phases = 0
            for loc in Roly.compatible_speciessitelocs(rules, color(site))
                phases = max(phases, Roly._ndistincttwists(Roly.bindingsite(rules, loc), site))
            end
            total += phases
        end
    end
    return total + 2
end

"""
    enumerate_bounded(rules::BindingRules; maxsize=Inf, maxpolys=Inf, isbounded_check=true,
                      maxlength=legacy_maxlength(rules))

Return `(status, n, strs)`: `Unbounded` if `Roly.isbounded` proves the rules unbounded, `TooLarge` if a
structure of `maxsize` particles turns up, `TooManyStructures` if the enumeration reaches `maxpolys`, and
`Bounded` otherwise, with the number of structures `n` and the structures `strs`, sorted by number of
particles, or `0, nothing` unless `Bounded`.

`isbounded` searches snakes of up to `maxlength` particles, `nothing` for Roly's own default, and when it
cannot decide, the capped enumeration does. Without caps an undecided rule set is checked again without
`maxlength`, and throws if still undecided. `isbounded_check=false` skips the check, for a rule set
already known to be bounded.
"""
function enumerate_bounded(rules::BindingRules; maxsize=Inf, maxpolys=Inf, isbounded_check=true,
                           maxlength=legacy_maxlength(rules))
    if isbounded_check
        bounded = isbounded(rules; maxlength)
        if ismissing(bounded) && isinf(maxsize) && isinf(maxpolys)
            bounded = isnothing(maxlength) ? bounded : isbounded(rules)
            ismissing(bounded) &&
                throw(ArgumentError("isbounded could not decide on `rules`; pass `maxsize` or `maxpolys`"))
        end
        bounded === false && return Unbounded, 0, nothing
    end
    toolarge = false
    kept = Any[]
    # Boundedness is this function's own question, so polyenum is not to check it again.
    result = polyenum(rules; maxsize, maxpolys, checkbounded=false) do s, n
        n >= maxsize || (push!(kept, copy(s)); return ACCEPT)
        toolarge = true
        return BREAK
    end
    toolarge && return TooLarge, 0, nothing
    result.n >= maxpolys && return TooManyStructures, 0, nothing
    return Bounded, result.n, sort!([s for s in kept]; by=nparticles, alg=MergeSort)
end
