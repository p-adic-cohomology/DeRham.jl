"""
    calculate_precision_information(fe,basis)

returns all the precision information
related to f

basis -- the basis of cohomology, in the format of
         polynomials with pole
"""
function calculate_precision_information(
    fe::ZetaFrontend,
    basis,
    verbose = 0;
    relative_precision = nothing,
)
    p = Int(characteristic(parent(polynomial(fe))))
    hodge_polygon, r_m = _automatic_relative_precision(fe, basis, p, verbose)
    if relative_precision !== nothing
        a = length(hodge_polygon.slopelengths)
        requested = _explicit_relative_precision(relative_precision, a)
        _validate_series_precision_request(p, a, requested)
        r_m = max.(r_m, requested)
    end
    N_m, M = _series_and_working_precision(fe, p, hodge_polygon, r_m)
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

_supports_sharp_pole_bound(::ZetaFrontend, p) = false

function _supports_sharp_pole_bound(fe::ProjectiveHypersurface, p)
    f = polynomial(fe)
    P = cohomology_quotient(fe)
    return P.n >= 1 &&
           p >= 2 &&
           P.d > 1 &&
           !iszero(rem(P.d, p)) &&
           is_homogeneous(f) &&
           Oscar.order(coefficient_ring(parent(f))) == p
end

function _supports_sharp_pole_bound(fe::DoubleCover, p)
    P = cohomology_quotient(fe)
    R = coefficient_ring(parent(polynomial(fe)))
    return 1 <= P.n < p ÷ 2 &&
           P.d >= 2 &&
           !iszero(rem(P.d, p)) &&
           R isa Oscar.FinField &&
           Oscar.order(R) == p
end

function _series_and_working_precision(
    fe::ZetaFrontend,
    p,
    polygon,
    r_m;
    use_default_table = true,
)
    (; n, d) = cohomology_quotient(fe)
    if _supports_sharp_pole_bound(fe, p)
        table = use_default_table ? series_precision_default(p, n, d) : nothing
        return _sharp_precision_plan(fe, p, polygon, r_m, table)
    end
    N_m = series_precision(p, n, d, r_m; use_default_table)
    N_m[N_m .== 0] .= 1
    return N_m, algorithm_precision(p, n, d, r_m, N_m)
end

function _series_and_working_precision(fe::DoubleCover, p, polygon, r_m)
    _supports_sharp_pole_bound(fe, p) ||
        throw(ArgumentError("automatic precision is unavailable for this double cover"))
    return _sharp_precision_plan(fe, p, polygon, r_m)
end

calculate_precision_information(f, basis, verbose = 0) =
    calculate_precision_information(ProjectiveHypersurface(f), basis, verbose)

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
    calculate_precision_information(f)

returns the precision information for a polynomial f
"""
function calculate_precision_information(f)
    Basis = get_basis_of_cohomology(f)

    calculate_precision_information(f, Basis)
end

function precision_information_auto(f; basis = nothing, verbose = 0)
    if basis === nothing
        return calculate_precision_information(f)
    end
    return calculate_precision_information(f, basis, verbose)
end

function precision_information_auto(f, field; basis = nothing, verbose = 0)
    if characteristic(field) != characteristic(parent(f))
        error(
            "Field characteristic $(characteristic(field)) does not match polynomial base field characteristic $(characteristic(parent(f))).",
        )
    end
    return precision_information_auto(f; basis = basis, verbose = verbose)
end

function precision_information_user_r(f, r; basis = nothing, verbose = 0)
    n = nvars(parent(f)) - 1
    r_m = fill(Int(r), n)
    return precision_information_user_r_m(f, r_m; basis = basis, verbose = verbose)
end

function precision_information_user_r_m(f, r_m; basis = nothing, verbose = 0)
    fe = ProjectiveHypersurface(f)
    p = Int(characteristic(parent(f)))
    Basis = basis === nothing ? get_basis_of_cohomology(f) : basis
    polygon = _hodge_polygon(Basis, cohomology_quotient(fe))
    requested = _projective_relative_request(p, polygon, r_m)
    N_m, M =
        _series_and_working_precision(fe, p, polygon, requested; use_default_table = false)
    return polygon, requested, N_m, M
end

function _projective_relative_request(p, polygon, r_m)
    requested = [Int(x) for x in r_m]
    n = length(polygon.slopelengths)
    length(requested) == n || error("r_m must have length $n for this basis.")
    _validate_series_precision_request(p, n, requested)
    return requested
end

function precision_information_max_auto_r(f, r; basis = nothing, verbose = 0)
    n = nvars(parent(f)) - 1
    r_m = fill(Int(r), n)
    return precision_information_max_auto_r_m(f, r_m; basis = basis, verbose = verbose)
end

function precision_information_max_auto_r_m(f, r_m; basis = nothing, verbose = 0)
    fe = ProjectiveHypersurface(f)
    p = Int(characteristic(parent(f)))
    Basis = basis === nothing ? get_basis_of_cohomology(f) : basis
    hodge_polygon, r_m_auto = _automatic_relative_precision(fe, Basis, p, verbose)
    r_m_user = _projective_relative_request(p, hodge_polygon, r_m)
    r_m_max = max.(r_m_auto, r_m_user)
    N_m, M = _series_and_working_precision(fe, p, hodge_polygon, r_m_max)
    return (hodge_polygon, r_m_max, N_m, M)
end

"""
   precision_information(f,basis)

returns all the precision information
related to f

basis -- the basis of cohomology, in the format of
         polynomials with pole
"""
precision_information(fe::ZetaFrontend, basis, verbose = 0) =
    calculate_precision_information(fe, basis, verbose)

precision_information(f, basis, verbose = 0) =
    precision_information(ProjectiveHypersurface(f), basis, verbose)

"""
    precision_information(f)

returns the precision information for a polynomial f

"""
function precision_information(f)
    n = nvars(parent(f)) - 1
    PR = parent(f)
    R = coefficient_ring(parent(f))

    params = default_params()

    d = total_degree(f)
    S = collect(0:n) #collect(0:d-1)
    cache = controlled_reduction_cache(n, d, S, params)
    basis = compute_monomial_bases(f, params, cache) # basis of cohomology
    Basis = []
    for i = 1:n
        for j in basis[i]
            push!(Basis, [j, i])
        end
    end

    precision_information(f, Basis)
end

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
