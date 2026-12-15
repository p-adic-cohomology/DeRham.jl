"""
    calculate_precision_information(fe, basis; precision_theorem = :auto,
                                    relative_precision = nothing, verbose = 0)

Return the Hodge polygon, relative precision requests, series lengths, and
working precision for the frontend `fe` or a projective defining polynomial.
Supply the cohomology basis as polynomials with poles. An explicit
`relative_precision` sets a lower bound on each automatic request.
`precision_theorem` accepts `:auto` or a [`PrecisionTheorem`](@ref) instance.
Positive verbosity reports the selected theorem.
"""
function calculate_precision_information(
    fe::ZetaFrontend,
    basis,
    verbose;
    relative_precision = nothing,
    precision_theorem = :auto,
)
    p = Int(characteristic(parent(polynomial(fe))))
    hodge_polygon, r_m = _automatic_relative_precision(fe, basis, p, verbose)
    if relative_precision !== nothing
        a = length(hodge_polygon.slopelengths)
        requested = _explicit_relative_precision(relative_precision, a)
        _validate_series_precision_request(p, a, requested)
        r_m = max.(r_m, requested)
    end
    N_m, M =
        _series_and_working_precision(fe, p, hodge_polygon, r_m; precision_theorem, verbose)
    return hodge_polygon, r_m, N_m, M
end

function _automatic_relative_precision(fe, basis, p, verbose)
    hodge_polygon = _hodge_polygon(basis, cohomology_quotient(fe))
    k = sum(hodge_polygon.slopelengths)
    (0 < verbose) &&
        println("There are $k basis total elements in H^$(weight(fe)) to be reduced")
    r_m = calculate_relative_precision(hodge_polygon, weight(fe), p)
    if fe isa DoubleCover
        for h in eachindex(r_m)
            if r_m[h] < 0 && iszero(hodge_polygon.slopelengths[end-h+1])
                r_m[h] = 0
            end
        end
    end
    return hodge_polygon, r_m
end

function _series_and_working_precision(
    fe::ZetaFrontend,
    p,
    polygon,
    r_m;
    use_default_table = true,
    precision_theorem = :auto,
    verbose = 0,
)
    theorem = _resolve_precision_theorem(fe, p, r_m, precision_theorem; verbose)
    use_table =
        use_default_table && (precision_theorem === :auto || theorem isa CostaPrecision)
    return _precision_plan(theorem, fe, p, polygon, r_m; use_default_table = use_table)
end

calculate_precision_information(f, basis, verbose; kwargs...) =
    calculate_precision_information(ProjectiveHypersurface(f), basis, verbose; kwargs...)

calculate_precision_information(f, basis; verbose = 0, kwargs...) =
    calculate_precision_information(f, basis, verbose; kwargs...)

"""
    _explicit_precision_information(P, polygon, weight, p; ...)

Build the uncertified precision tuple from explicit relative, series, and
algorithm precision inputs.
"""
function _explicit_precision_information(
    P::CohomologyQuotient,
    polygon,
    weight,
    p;
    relative_precision = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
)
    _reject_boolean_precision_values(:series_precision, series_precision)
    _reject_boolean_precision_values(:algorithm_precision, algorithm_precision)

    r_m = if relative_precision === nothing
        calculate_relative_precision(polygon, weight, p)
    else
        _explicit_relative_precision(relative_precision, length(polygon.slopelengths))
    end

    orders = collect(pole_orders(P))
    N_m = if series_precision === nothing
        throw(ArgumentError("series_precision is required"))
    elseif series_precision isa Integer
        fill(Int(series_precision), length(orders))
    elseif series_precision isa AbstractVector{<:Integer}
        length(series_precision) == length(orders) ||
            throw(ArgumentError("series_precision must have length $(length(orders))"))
        Int.(series_precision)
    else
        throw(ArgumentError("series_precision must be an integer or a vector of integers"))
    end
    N_m[N_m .== 0] .= 1

    algorithm_precision isa Integer ||
        throw(ArgumentError("algorithm_precision must be an integer"))
    M = Int(algorithm_precision)

    (polygon, r_m, N_m, M)
end

function _explicit_relative_precision(value, length_required)
    _reject_boolean_precision_values(:relative_precision, value)
    if value isa Integer
        return fill(Int(value), length_required)
    elseif value isa AbstractVector{<:Integer}
        length(value) == length_required ||
            throw(ArgumentError("relative_precision must have length $length_required"))
        return Int.(value)
    end
    throw(ArgumentError("relative_precision must be an integer or a vector of integers"))
end

function _reject_boolean_precision_values(name, value)
    if value isa Bool || (value isa AbstractVector && any(entry -> entry isa Bool, value))
        throw(ArgumentError("$name does not accept Bool values"))
    end
    return nothing
end

"""
    calculate_precision_information(f; basis = nothing, precision_theorem = :auto, ...)

Compute the precision information for a frontend or projective defining
polynomial. The cohomology basis is computed when omitted.
"""
function calculate_precision_information(f; basis = nothing, verbose = 0, kwargs...)
    Basis = basis === nothing ? get_basis_of_cohomology(f) : basis
    return calculate_precision_information(f, Basis, verbose; kwargs...)
end

precision_information_auto(f; kwargs...) = calculate_precision_information(f; kwargs...)

function precision_information_auto(f, field; kwargs...)
    input = polynomial(_precision_frontend(f))
    if characteristic(field) != characteristic(parent(input))
        error(
            "Field characteristic $(characteristic(field)) does not match polynomial base field characteristic $(characteristic(parent(input))).",
        )
    end
    return precision_information_auto(f; kwargs...)
end

_precision_frontend(fe::ZetaFrontend) = fe
_precision_frontend(f) = ProjectiveHypersurface(f)

function precision_information_user_r(f, r; kwargs...)
    fe = _precision_frontend(f)
    r_m = fill(Int(r), length(pole_orders(cohomology_quotient(fe))))
    return precision_information_user_r_m(fe, r_m; kwargs...)
end

function precision_information_user_r_m(
    f,
    r_m;
    basis = nothing,
    verbose = 0,
    precision_theorem = :auto,
)
    fe = _precision_frontend(f)
    p = Int(characteristic(parent(polynomial(fe))))
    Basis = basis === nothing ? get_basis_of_cohomology(fe) : basis
    polygon = _hodge_polygon(Basis, cohomology_quotient(fe))
    requested = _relative_precision_request(p, length(polygon.slopelengths), r_m)
    N_m, M = _series_and_working_precision(
        fe,
        p,
        polygon,
        requested;
        use_default_table = false,
        precision_theorem,
        verbose,
    )
    return polygon, requested, N_m, M
end

function _relative_precision_request(p, n, r_m)
    requested = [_relative_precision_int(x) for x in r_m]
    length(requested) == n ||
        throw(ArgumentError("r_m must have length $n for this basis."))
    _validate_series_precision_request(p, n, requested)
    return requested
end

function _relative_precision_int(x)
    try
        return Int(x)
    catch exception
        exception isa Union{InexactError,MethodError,OverflowError} || rethrow()
        throw(ArgumentError("relative precisions must be integers representable as Int"))
    end
end

function precision_information_max_auto_r(f, r; kwargs...)
    fe = _precision_frontend(f)
    r_m = fill(Int(r), length(pole_orders(cohomology_quotient(fe))))
    return precision_information_max_auto_r_m(fe, r_m; kwargs...)
end

function precision_information_max_auto_r_m(
    f,
    r_m;
    basis = nothing,
    verbose = 0,
    precision_theorem = :auto,
)
    fe = _precision_frontend(f)
    p = Int(characteristic(parent(polynomial(fe))))
    Basis = basis === nothing ? get_basis_of_cohomology(fe) : basis
    hodge_polygon, r_m_auto = _automatic_relative_precision(fe, Basis, p, verbose)
    r_m_user = _relative_precision_request(p, length(hodge_polygon.slopelengths), r_m)
    r_m_max = max.(r_m_auto, r_m_user)
    N_m, M = _series_and_working_precision(
        fe,
        p,
        hodge_polygon,
        r_m_max;
        precision_theorem,
        verbose,
    )
    return (hodge_polygon, r_m_max, N_m, M)
end

"""
    precision_information(f[, basis]; precision_theorem = :auto, ...)

Return the Frobenius precision data for a frontend or projective defining
polynomial. See [`calculate_precision_information`](@ref).
"""
precision_information(f, args...; kwargs...) =
    calculate_precision_information(f, args...; kwargs...)

"""
    print_precision_info(n,d,p)

Calcuates how much precision would be needed to compute
the zeta functino of a polynomial with
n+1 variables, of degree d, at the prime p
"""
function print_precision_info(n, d, p)
    R, vars = polynomial_ring(GF(p), n+1)

    # any hypersurface will do, all we care
    # about is the hodge polygon
    fermat_hypersurface = sum(vars .^ d)

    (hp, rel, ser, alg) = calculate_precision_information(fermat_hypersurface)

    println("Hodge Numbers: $(hp.slopelengths)")
    println("Relative precision: $rel")
    println("Series precision: $ser")
    println("Algorithm precision: $alg")
end

function pregen_precision_info(n, d, p)
    R, vars = polynomial_ring(GF(p), n+1)

    # any hypersurface will do, all we care
    # about is the hodge polygon
    fermat_hypersurface = sum(vars .^ d)

    (hp, rel, ser, alg) = calculate_precision_information(fermat_hypersurface)

    return alg
end
