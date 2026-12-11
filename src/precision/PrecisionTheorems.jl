"""
    PrecisionTheorem

A theorem used to choose the Frobenius series lengths and working precision.
Pass an instance to the `precision_theorem` keyword to select it explicitly.
"""
abstract type PrecisionTheorem end

"""
    AKRPrecision()

Choose Frobenius precision for a smooth projective hypersurface over a prime
field using Abbott–Kedlaya–Roe, Theorem 3.4.6. An explicit selection uses the
certified series selector without tabulated lower bounds.
"""
struct AKRPrecision <: PrecisionTheorem end

"""
    CostaPrecision()

Use the certified pole-denominator bound. It applies to homogeneous projective
hypersurfaces of degree greater than one and to double covers with positive
base dimension `n` and `p > 2n+1`. The defining degree must be prime to the
characteristic and the coefficient field must be prime.
"""
struct CostaPrecision <: PrecisionTheorem end

"""
    applies(theorem::PrecisionTheorem, fe, p, r_m)

Check the hypotheses of the precision theorem for the frontend `fe`, its prime
characteristic `p`, and the requested relative precisions in pole order.
"""
applies(theorem::PrecisionTheorem, fe::ZetaFrontend, p, r_m) =
    _precision_theorem_refusal(theorem, fe, p, r_m) === nothing

_precision_theorem_refusal(theorem::PrecisionTheorem, fe::ZetaFrontend, p, r_m) =
    _precision_theorem_refusal(theorem, fe, p)

_precision_theorem_refusal(::PrecisionTheorem, ::ZetaFrontend, p) =
    "is unavailable for this frontend"

_precision_theorem_refusal(::AKRPrecision, ::ZetaFrontend, p) =
    "requires a smooth projective hypersurface"

function _is_prime_field_equation(f, p)
    field = coefficient_ring(parent(f))
    return field isa Oscar.FinField && characteristic(field) == p && Oscar.order(field) == p
end

function _precision_theorem_refusal(::AKRPrecision, fe::ProjectiveHypersurface, p)
    f = polynomial(fe)
    (; n, d) = cohomology_quotient(fe)
    n >= 1 && d >= 1 && is_homogeneous(f) ||
        return "requires a homogeneous equation of positive degree and ambient dimension"
    _is_prime_field_equation(f, p) || return "requires an equation over the prime field"
    check_smoothness(f) || return "requires a smooth projective hypersurface"
    return nothing
end

function _precision_theorem_refusal(::CostaPrecision, fe::ProjectiveHypersurface, p)
    f = polynomial(fe)
    (; n, d) = cohomology_quotient(fe)
    n >= 1 || return "requires positive ambient dimension"
    p >= 2 || return "requires an equation over the prime field"
    d > 1 || return "requires defining degree greater than one"
    !iszero(rem(d, p)) || return "requires the defining degree to be prime to p"
    is_homogeneous(f) || return "requires a homogeneous equation"
    Oscar.order(coefficient_ring(parent(f))) == p ||
        return "requires an equation over the prime field"
    return nothing
end

function _precision_theorem_refusal(::CostaPrecision, fe::DoubleCover, p)
    (; n, d) = cohomology_quotient(fe)
    1 <= n < p ÷ 2 || return "requires positive base dimension n and p > 2n+1"
    d >= 2 && !iszero(rem(d, p)) ||
        return "requires branch degree at least two and prime to p"
    _is_prime_field_equation(polynomial(fe), p) ||
        return "requires a branch equation over the prime field"
    return nothing
end

_supports_sharp_pole_bound(fe::ZetaFrontend, p) =
    _precision_theorem_refusal(CostaPrecision(), fe, p) === nothing

function _resolve_precision_theorem(fe, p, r_m, choice)
    if choice === :auto
        costa = CostaPrecision()
        applies(costa, fe, p, r_m) && return costa
        fe isa DoubleCover &&
            throw(ArgumentError("automatic precision is unavailable for this double cover"))
        return AKRPrecision()
    end
    choice isa PrecisionTheorem ||
        throw(ArgumentError("precision_theorem must be :auto or a PrecisionTheorem instance"))
    refusal = _precision_theorem_refusal(choice, fe, p, r_m)
    refusal === nothing || throw(ArgumentError("$(nameof(typeof(choice))) $refusal"))
    return choice
end

function _precision_plan(::AKRPrecision, fe, p, polygon, r_m; use_default_table = false)
    (; n, d) = cohomology_quotient(fe)
    N_m = series_precision(p, n, d, r_m; use_default_table)
    N_m[N_m .== 0] .= 1
    return N_m, algorithm_precision(p, n, d, r_m, N_m)
end

function _precision_plan(::CostaPrecision, fe, p, polygon, r_m; use_default_table = true)
    (; n, d) = cohomology_quotient(fe)
    table = use_default_table && fe isa ProjectiveHypersurface ?
            series_precision_default(p, n, d) : nothing
    return _sharp_precision_plan(fe, p, polygon, r_m, table)
end
