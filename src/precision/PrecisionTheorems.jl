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
    AKRToricPrecision()

Use the Costa–Harvey–Kedlaya precision formulas for nondegenerate projective
hypersurfaces and cyclic covers over a prime field. Cyclic covers require smooth
branch degree prime to `p` and `p > r(n+1)-1` for base dimension `n` and
cover degree `r`. Both cases require
`p ≥ 2(w+1) + maximum(r_m)`, where `w` is the weight and `r_m` is the vector
of relative precisions in pole order.

At pole order `m` the column needs `r_m[m] + w - m + 1` absolute digits.
The final scale contributes `w - v_p(prescale)` digits, so the working
precision must supply `r_m[m] + v_p(prescale) - (m - 1)`. At the last
source pole `P`, the prescale has the valuation of `(P-1)!` for a projective
hypersurface. For a cyclic cover it is the valuation of the product of
`(r*t+j)/r` over `0 <= t < P-1` in the target character `j`.

A zero series length contributes zero to the precision bound. DeRham then
replaces zero lengths with one for its Frobenius pipeline.
The projective formulas follow ToricControlledReduction.
[`N_vector.cpp`](https://github.com/edgarcosta/ToricControlledReduction/blob/74cda9e8148cd8e9a3928fc15a558c9a70b67cc1/hypersurface/N_vector.cpp),
[`working_precision.cpp`](https://github.com/edgarcosta/ToricControlledReduction/blob/74cda9e8148cd8e9a3928fc15a558c9a70b67cc1/hypersurface/working_precision.cpp),
[`valuation_of_factorial.cpp`](https://github.com/edgarcosta/ToricControlledReduction/blob/74cda9e8148cd8e9a3928fc15a558c9a70b67cc1/tools/valuation_of_factorial.cpp).
"""
struct AKRToricPrecision <: PrecisionTheorem end

"""
    CostaPrecision()

Use the certified pole-denominator bound. It applies to smooth homogeneous
projective hypersurfaces of degree greater than one and to cyclic covers of
positive base dimension `n` with smooth homogeneous branch hypersurface and
`p > r(n+1)-1` for cover degree `r`. The defining degree must be prime to
the characteristic and the coefficient field must be prime.
"""
struct CostaPrecision <: PrecisionTheorem end

"""
    applies(theorem::PrecisionTheorem, fe, p, r_m)

Check the hypotheses of the precision theorem for the frontend `fe`, its prime
characteristic `p`, and the requested relative precisions in pole order.
"""
applies(theorem::PrecisionTheorem, fe::ZetaFrontend, p, r_m) =
    _precision_theorem_refusal(theorem, fe, p, r_m) === nothing

function _precision_theorem_refusal(theorem::PrecisionTheorem, fe::ZetaFrontend, p, r_m)
    refusal = _precision_theorem_refusal(theorem, fe, p)
    refusal === nothing || return refusal
    return _precision_theorem_request_refusal(theorem, fe, p, r_m)
end

_precision_theorem_request_refusal(::PrecisionTheorem, fe, p, r_m) = nothing

function _precision_theorem_request_refusal(
    ::Union{AKRPrecision,CostaPrecision},
    fe::ZetaFrontend,
    p,
    r_m,
)
    r_m isa AbstractVector{<:Integer} ||
        return "requires an integer vector of relative precisions"
    a = length(pole_orders(cohomology_quotient(fe)))
    try
        _validate_series_precision_request(Int(p), a, Int.(r_m))
    catch exception
        exception isa ArgumentError && return exception.msg
        exception isa InexactError &&
            return "requires characteristic and relative precisions representable as Int"
        rethrow()
    end
    return nothing
end

_precision_theorem_refusal(
    ::PrecisionTheorem,
    ::ZetaFrontend,
    p,
) = "is unavailable for this frontend"

_precision_theorem_refusal(
    ::AKRPrecision,
    ::ZetaFrontend,
    p,
) = "requires a smooth projective hypersurface"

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

_costa_domain_refusal(::ZetaFrontend, p) = "is unavailable for this frontend"

function _costa_domain_refusal(fe::ProjectiveHypersurface, p)
    f = polynomial(fe)
    (; n, d) = cohomology_quotient(fe)
    n >= 1 || return "requires positive ambient dimension"
    p >= 2 || return "requires an equation over the prime field"
    d > 1 || return "requires defining degree greater than one"
    !iszero(rem(d, p)) || return "requires the defining degree to be prime to p"
    is_homogeneous(f) || return "requires a homogeneous equation"
    _is_prime_field_equation(f, p) || return "requires an equation over the prime field"
    return nothing
end

function _costa_domain_refusal(fe::DoubleCover, p)
    (; n, d) = cohomology_quotient(fe)
    1 <= n < p ÷ 2 || return "requires positive base dimension n and p > 2n+1"
    d >= 2 && !iszero(rem(d, p)) ||
        return "requires branch degree at least two and prime to p"
    _is_prime_field_equation(polynomial(fe), p) ||
        return "requires a branch equation over the prime field"
    return nothing
end

function _costa_domain_refusal(fe::CyclicCover, p)
    P = cohomology_quotient(fe)
    P.n >= 1 && p > _cover_basis_prime_bound(P) ||
        return "requires positive base dimension n and p > r(n+1)-1"
    r = _cover_degree(P)
    P.d >= r && iszero(rem(P.d, r)) && !iszero(rem(P.d, p)) ||
        return "requires branch degree divisible by r and prime to p"
    _is_prime_field_equation(polynomial(fe), p) ||
        return "requires a branch equation over the prime field"
    return nothing
end

function _precision_theorem_refusal(::CostaPrecision, fe::ZetaFrontend, p)
    refusal = _costa_domain_refusal(fe, p)
    refusal === nothing || return refusal
    f = polynomial(fe)
    if fe isa CyclicCover && !is_homogeneous(f)
        return "requires a homogeneous branch equation"
    end
    check_smoothness(f) || return "requires a smooth defining hypersurface"
    return nothing
end

function _precision_theorem_refusal(
    ::AKRToricPrecision,
    fe::Union{ProjectiveHypersurface,CyclicCover},
    p,
)
    _is_prime_field_equation(polynomial(fe), p) || return "requires a prime field"
    weight(fe) >= 0 || return "requires nonnegative weight"
    if fe isa CyclicCover && !(p > _cover_basis_prime_bound(fe.P) && isodd(p))
        fe isa DoubleCover &&
            return "requires odd characteristic p > 2n+1 for a double cover of base dimension n"
        return "requires p > r(n+1)-1 for a cyclic cover of base dimension n"
    end
    return _toric_precision_model_refusal(fe, p)
end

function _precision_theorem_request_refusal(::AKRToricPrecision, fe, p, r_m)
    a = weight(fe) + 1
    r_m isa AbstractVector{<:Integer} && length(r_m) == a ||
        return "requires one relative precision per pole order"
    all(>=(0), r_m) || return "requires nonnegative relative precisions"
    minimum_prime = 2 * big(a) + maximum(r_m)
    p >= minimum_prime || return "requires p ≥ 2(w+1) + maximum(r_m) = $minimum_prime"
    return nothing
end

function _toric_precision_model_refusal(fe::ProjectiveHypersurface, p)
    f = polynomial(fe)
    d = cohomology_quotient(fe).d
    d > 0 && !iszero(rem(d, p)) && is_homogeneous(f) ||
        return "requires a homogeneous projective equation of positive degree prime to p"
    is_Ssmooth(f, Int[]) || return "requires a nondegenerate projective hypersurface"
    return nothing
end

function _toric_precision_model_refusal(fe::DoubleCover, p)
    f = polynomial(fe)
    d = cohomology_quotient(fe).d
    iseven(d) && d >= 2 && !iszero(rem(d, p)) && is_homogeneous(f) ||
        return "requires a homogeneous branch equation of positive even degree prime to p"
    check_smoothness(f) || return "requires a smooth branch hypersurface"
    return nothing
end

function _toric_precision_model_refusal(fe::CyclicCover, p)
    refusal = _costa_domain_refusal(fe, p)
    refusal === nothing || return refusal
    f = polynomial(fe)
    is_homogeneous(f) || return "requires a homogeneous branch equation"
    check_smoothness(f) || return "requires a smooth branch hypersurface"
    return nothing
end

"""
Check whether the automatic pipeline can use the Costa bound. The double-cover
frontend checks branch homogeneity, and reduction model setup checks smoothness.
"""
_supports_sharp_pole_bound(fe::ZetaFrontend, p) = _costa_domain_refusal(fe, p) === nothing

function _validate_precision_theorem_choice(
    theorem;
    precision_info = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
)
    theorem === :auto && return nothing
    theorem isa PrecisionTheorem || throw(
        ArgumentError("precision_theorem must be :auto or a PrecisionTheorem instance"),
    )
    if precision_info !== nothing ||
       series_precision !== nothing ||
       algorithm_precision !== nothing
        throw(
            ArgumentError(
                "precision_theorem cannot be combined with precision_info, series_precision, or algorithm_precision",
            ),
        )
    end
    return nothing
end

function _automatic_precision_theorem(fe, p)
    _supports_sharp_pole_bound(fe, p) && return CostaPrecision()
    if fe isa CyclicCover
        description = fe isa DoubleCover ? "double cover" : "cyclic cover"
        throw(ArgumentError("automatic precision is unavailable for this $description"))
    end
    return AKRPrecision()
end

struct _ModelCheckedPrecisionTheorem{T<:PrecisionTheorem}
    theorem::T
end

function _require_precision_theorem(theorem, refusal)
    refusal === nothing || throw(ArgumentError("$(nameof(typeof(theorem))) $refusal"))
    return theorem
end

function _check_precision_theorem_model(fe, p, theorem)
    theorem === :auto && return theorem
    _require_precision_theorem(theorem, _precision_theorem_refusal(theorem, fe, p))
    return _ModelCheckedPrecisionTheorem(theorem)
end

function _resolve_precision_theorem(fe, p, r_m, choice; verbose = 0)
    theorem = if choice === :auto
        _automatic_precision_theorem(fe, p)
    elseif choice isa _ModelCheckedPrecisionTheorem
        _require_precision_theorem(
            choice.theorem,
            _precision_theorem_request_refusal(choice.theorem, fe, p, r_m),
        )
    else
        _validate_precision_theorem_choice(choice)
        _require_precision_theorem(choice, _precision_theorem_refusal(choice, fe, p, r_m))
    end
    verbose > 0 && println("Using $(nameof(typeof(theorem))) for Frobenius precision")
    return theorem
end

function _precision_plan(::AKRPrecision, fe, p, polygon, r_m; use_default_table = false)
    (; n, d) = cohomology_quotient(fe)
    N_m = series_precision(p, n, d, r_m; use_default_table)
    N_m[N_m .== 0] .= 1
    return N_m, algorithm_precision(p, n, d, r_m, N_m)
end

function _precision_plan(
    ::AKRToricPrecision,
    fe,
    p,
    polygon,
    r_m;
    use_default_table = false,
)
    a = weight(fe) + 1
    N_m = [iszero(r) ? 0 : a + r - m for (m, r) in enumerate(r_m)]
    use_occupied_columns = fe isa CyclicCover && !(fe isa DoubleCover)
    M = maximum(eachindex(r_m); init = use_occupied_columns ? 1 : 0) do m
        if use_occupied_columns
            iszero(polygon.slopelengths[a-m+1]) && return 0
        elseif iszero(N_m[m])
            return 0
        end
        series_length = max(1, N_m[m])
        return maximum(
            (
                _prescaled_column_working_precision(source, p, m, r_m[m], series_length) for source in _precision_sources(fe, m)
            );
            init = 0,
        )
    end
    replace!(N_m, 0 => 1)
    return N_m, Int(M)
end

function _precision_plan(::CostaPrecision, fe, p, polygon, r_m; use_default_table = true)
    (; n, d) = cohomology_quotient(fe)
    table =
        use_default_table && fe isa ProjectiveHypersurface ?
        series_precision_default(p, n, d) : nothing
    return _sharp_precision_plan(fe, p, polygon, r_m, table)
end
