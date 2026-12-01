_reduction_g_degree(P::CohomologyQuotient) = numerator_degree(P, terminal_pole_order(P)) + 1

function _reduction_handoff_order(P::CohomologyQuotient, params)
    order = something(params.handoff_pole_order, terminal_pole_order(P))
    order >= terminal_pole_order(P) ||
        throw(ArgumentError("handoff pole order is below the terminal pole order"))
    return order
end

function _add_basis_cache_degrees!(degrees, P, d)
    for h in pole_orders(P)
        numerator = numerator_degree(P, h)
        numerator >= 0 && push!(degrees, numerator)
        denominator = numerator - (d - 1)
        denominator >= 0 && push!(degrees, denominator)
    end
    return degrees
end

"""
    controlled_reduction_cache

Give the minimal PolyExpCache needed for controlled reduction
as in Prop 1.15 of Costa's thesis.

n in this function is the number of variables minus one.

With `g = _reduction_g_degree(P)` and `s = length(S)`, the degrees needed are

FORWARD:
For h in pole_orders(P), numerator_degree(P, h) and numerator_degree(P, h) - (d - 1), when nonnegative
g
g - 1
g - s
g - s + 1
g + d - s
d

REVERSE:
d
g
g + d - s

fields
------
n - int
d - int
S - vector of ints
params - the ControlledReductionParamaters
P - cohomology quotient; defaults to the hypersurface quotient for n and d
"""
function controlled_reduction_cache(
    n,
    d,
    S,
    params,
    P = HypersurfaceQuotient(n, d);
    basis_cache = nothing,
)
    g = _reduction_g_degree(P)
    s = length(S)
    degsforward = [g, g - 1, g - s, g - s + 1, g + d - s, d]
    degsreverse = [d, g, g + d - s]

    if basis_cache === nothing
        _add_basis_cache_degrees!(degsforward, P, d)
        return PolyExpCache(n+1, params.termorder, degsforward, degsreverse)
    end
    for degree in degsforward
        generate_degree_forward(basis_cache, degree)
    end
    for degree in degsreverse
        generate_degree_reverse(basis_cache, degree)
    end
    return basis_cache
end
