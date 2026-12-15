"""
    abstract type CohomologyQuotient

A Griffiths–Dwork quotient model of cohomology indexed by pole order.
"""
abstract type CohomologyQuotient end

"""
    HypersurfaceQuotient(n, d)

The cohomology quotient for a degree-`d` hypersurface of dimension `n`.
"""
struct HypersurfaceQuotient <: CohomologyQuotient
    n::Int
    d::Int
end

"""
    pole_orders(P::HypersurfaceQuotient)

Return the pole orders that carry basis elements for the hypersurface `P`.
"""
pole_orders(P::HypersurfaceQuotient) = 1:P.n

"""
    terminal_pole_order(P::HypersurfaceQuotient)

Return the pole order where reduction of the hypersurface `P` stops.
"""
terminal_pole_order(P::HypersurfaceQuotient) = P.n

"""
    numerator_degree(P::HypersurfaceQuotient, m)

Return the degree of the numerator at pole order `m` for `P`.
"""
numerator_degree(P::HypersurfaceQuotient, m::Integer) = P.d * m - (P.n + 1)

"""
    pole_exponent(P::HypersurfaceQuotient, m)

Return the exponent of the hypersurface polynomial at pole order `m`.
"""
pole_exponent(::HypersurfaceQuotient, m::Integer) = m

"""
    reduction_scalar(P::HypersurfaceQuotient, m)

Return the exact Griffiths–Dwork scalar for the step from pole order `m + 1` to `m`.
"""
reduction_scalar(::HypersurfaceQuotient, m::Integer) = QQ(1, m)

"""
    CyclicCoverQuotient(n, d, r, j)

The cohomology quotient for character `j` of the cyclic cover of `P^n`
branched along a degree-`d` hypersurface, with `r | d` and `1 <= j < r`.
"""
struct CyclicCoverQuotient{R} <: CohomologyQuotient
    n::Int
    d::Int
    j::Int

    function CyclicCoverQuotient(n::Integer, d::Integer, r::Integer, j::Integer)
        r >= 2 || throw(ArgumentError("the cover degree must be at least two"))
        1 <= j < r || throw(ArgumentError("the character must be in 1:(r-1)"))
        if !iszero(rem(d, r))
            r == 2 && throw(ArgumentError("the branch degree must be even"))
            throw(ArgumentError("the branch degree must be divisible by the cover degree"))
        end
        return new{Int(r)}(Int(n), Int(d), Int(j))
    end
end

const DoubleCoverQuotient = CyclicCoverQuotient{2}
CyclicCoverQuotient{2}(n::Integer, d::Integer) = CyclicCoverQuotient(n, d, 2, 1)

_cover_degree(::CyclicCoverQuotient{R}) where {R} = R

pole_orders(P::CyclicCoverQuotient) = 1:terminal_pole_order(P)
terminal_pole_order(P::CyclicCoverQuotient) = P.n + 1
numerator_degree(P::CyclicCoverQuotient{R}, m::Integer) where {R} =
    P.d * (m - 1) + P.j * div(P.d, R) - (P.n + 1)
pole_exponent(P::CyclicCoverQuotient{R}, m::Integer) where {R} = R * (m - 1) + P.j
reduction_scalar(P::CyclicCoverQuotient{R}, m::Integer) where {R} =
    QQ(R, pole_exponent(P, m))

_cover_basis_prime_bound(P::CyclicCoverQuotient{R}) where {R} =
    widemul(R, terminal_pole_order(P)) - 1
