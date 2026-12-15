"""
    CyclicCover(F, r)

The zeta frontend for the cyclic cover `y^r = F` of projective space.
The homogeneous branch degree must be divisible by `r`.
"""
struct CyclicCover{F,R} <: ZetaFrontend
    F::F
    P::CyclicCoverQuotient{R}
end

function CyclicCover(F, r::Integer)
    n = nvars(parent(F)) - 1
    d = total_degree(F)
    return CyclicCover(F, CyclicCoverQuotient(n, d, r, 1))
end

CyclicCover{F,R}(f::F) where {F,R} = CyclicCover(f, R)

"""
    DoubleCover(F)

The zeta frontend for the double cover of projective space branched along `F`.
This is the `r = 2` case of [`CyclicCover`](@ref).
"""
const DoubleCover{F} = CyclicCover{F,2}

(::Type{DoubleCover})(f) = CyclicCover(f, 2)

polynomial(fe::CyclicCover) = fe.F
cohomology_quotient(fe::CyclicCover) = fe.P
weight(fe::CyclicCover) = fe.P.n

function check_input(fe::CyclicCover{F,R}) where {F,R}
    f = polynomial(fe)
    d = total_degree(f)
    d >= R && iszero(rem(d, R)) ||
        throw(ArgumentError("the branch degree must be positive and divisible by the cover degree"))
    is_homogeneous(f) || throw(ArgumentError("the branch polynomial must be homogeneous"))
    p = characteristic(parent(f))
    _is_prime_field_equation(f, p) ||
        throw(ArgumentError("the branch polynomial must be defined over a prime field"))
    !iszero(rem(R, p)) && !iszero(rem(d, p)) ||
        throw(ArgumentError("the characteristic must be prime to the cover and branch degrees"))
    bound = _cover_basis_prime_bound(fe.P)
    p > bound || throw(ArgumentError("the characteristic must be greater than $bound"))
    check_smoothness(f) || throw(ArgumentError("the branch hypersurface must be smooth"))
    return nothing
end

function check_input(fe::DoubleCover)
    F = polynomial(fe)
    iseven(total_degree(F)) || throw(ArgumentError("the branch degree must be even"))
    is_homogeneous(F) || throw(ArgumentError("the branch polynomial must be homogeneous"))
    p = characteristic(parent(F))
    p == 0 && throw(
        ArgumentError(
            "double covers must be defined over a finite field of odd characteristic",
        ),
    )
    p == 2 && throw(ArgumentError("double covers are not supported in characteristic 2"))
    return nothing
end

_reduction_allowed_policies(::CyclicCover) = (:depthfirst, :pchunk, :varbyvar)

reduction_prescale(fe::CyclicCover, m::Integer) = reduction_prescale(fe.P, m)

frobenius_series(fe::DoubleCover, N, m) =
    computeD_half_integral(N, pole_exponent(cohomology_quotient(fe), m))

function frobenius_term_pole_order(fe::DoubleCover, m, j)
    p = Int(characteristic(parent(polynomial(fe))))
    offset = Base.Checked.checked_add(m - 1, j)
    return Base.Checked.checked_add(Base.Checked.checked_mul(p, offset), p ÷ 2 + 1)
end
