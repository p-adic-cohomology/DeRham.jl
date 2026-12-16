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
    DoubleCover(F, P::DoubleCoverQuotient)

The zeta frontend for the double cover of projective space branched along `F`.
This is the `r = 2` case of [`CyclicCover`](@ref).
"""
const DoubleCover{F} = CyclicCover{F,2}

(::Type{DoubleCover})(f) = CyclicCover(f, 2)
(::Type{DoubleCover})(f, P::DoubleCoverQuotient) = CyclicCover(f, P)

polynomial(fe::CyclicCover) = fe.F
cohomology_quotient(fe::CyclicCover) = fe.P
weight(fe::CyclicCover) = fe.P.n

function check_input(fe::CyclicCover{F,R}; throw_on_nonsmooth = true) where {F,R}
    f = polynomial(fe)
    d = total_degree(f)
    d >= R && iszero(rem(d, R)) || throw(
        ArgumentError(
            "the branch degree must be positive and divisible by the cover degree",
        ),
    )
    is_homogeneous(f) || throw(ArgumentError("the branch polynomial must be homogeneous"))
    p = characteristic(parent(f))
    _is_prime_field_equation(f, p) ||
        throw(ArgumentError("the branch polynomial must be defined over a prime field"))
    !iszero(rem(R, p)) && !iszero(rem(d, p)) || throw(
        ArgumentError("the characteristic must be prime to the cover and branch degrees"),
    )
    bound = _cover_basis_prime_bound(fe.P)
    p > bound || throw(ArgumentError("the characteristic must be greater than $bound"))
    check_smoothness(f) && return nothing
    throw_on_nonsmooth && throw(ArgumentError("the branch hypersurface must be smooth"))
    return false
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

_reduction_allowed_policies(fe::CyclicCover) = _reduction_allowed_policies(typeof(fe))
_reduction_allowed_policies(::Type{<:CyclicCover}) = (:depthfirst, :pchunk, :varbyvar)

reduction_prescale(fe::CyclicCover, m::Integer) = reduction_prescale(fe.P, m)

function _character_frontend(fe::CyclicCover{F,R}, character::Integer) where {F,R}
    P = cohomology_quotient(fe)
    character == P.j && return fe
    return CyclicCover(polynomial(fe), CyclicCoverQuotient(P.n, P.d, R, character))
end

frobenius_series(fe::CyclicCover{F,R}, N, m) where {F,R} =
    computeD(N, pole_exponent(cohomology_quotient(fe), m), R)

_basis_character(fe::CyclicCover, column) = length(column) == 3 ? column[3] : fe.P.j
_frobenius_source(fe::CyclicCover, column) =
    _character_frontend(fe, _basis_character(fe, column))
_frobenius_source(fe::DoubleCover, column) = fe
_frobenius_cache_key(fe::CyclicCover, column) = (_basis_character(fe, column), column[2])
_frobenius_cache_key(::DoubleCover, column) = column[2]

_frobenius_target_character(P::CyclicCoverQuotient{R}, p::Integer) where {R} =
    Int(mod(widemul(p, P.j), R))

_frobenius_target(fe::DoubleCover, p) = fe
_frobenius_target(fe::CyclicCover, p) =
    _character_frontend(fe, _frobenius_target_character(cohomology_quotient(fe), p))

"""
    _cyclic_frobenius_pole(fe, m, i)

Return the character and pole order of the term containing `f(x^p)^i`
in the Frobenius expansion of a column of pole order `m`.
The exponent of `y` in that term is `p * (r*(m-1) + j + r*i)`.
"""
function _cyclic_frobenius_pole(fe::CyclicCover{F,R}, m, i) where {F,R}
    p = Int(characteristic(parent(polynomial(fe))))
    offset, target = divrem(widemul(p, fe.P.j), R)
    index = Base.Checked.checked_add(m - 1, i)
    pole = Base.Checked.checked_add(Base.Checked.checked_mul(p, index), Int(offset) + 1)
    return Int(target), pole
end

frobenius_term_pole_order(fe::CyclicCover, m, i) = _cyclic_frobenius_pole(fe, m, i)
frobenius_term_pole_order(fe::DoubleCover, m, i) = last(_cyclic_frobenius_pole(fe, m, i))
frobenius_term_pole_order(fe::CyclicCover, character, m, i) =
    _cyclic_frobenius_pole(_character_frontend(fe, character), m, i)

_frobenius_pole_order(fe::CyclicCover, m, i) = last(_cyclic_frobenius_pole(fe, m, i))
