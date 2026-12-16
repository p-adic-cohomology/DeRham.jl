"""
    zeta_coefficients_from_frobenius(FM, weight, q, polygon, relative_precision, verbose)

Given the Frobenius matrix, computes the corresponding L-polynomial det(1-tq^{-1}FM)
returns an Oscar polynomial if as_poly=true, and the coefficients if as_poly=false

INPUTS:
* "FM" -- Frobenius matrix
* "weight" -- integer, motivic weight of the cohomology group
* "q" -- integer, characteristic of base field

"""

function zeta_coefficients_from_frobenius(
    FM,
    weight,
    q,
    polygon,
    relative_precision,
    verbose,
)
    @assert size(FM, 1) == size(FM, 2) "FM is not a square matrix"

    P, T = polynomial_ring(ZZ, "T")
    lift_to_int(s) = map_entries(entry -> lift(ZZ, entry), s)

    f = charpoly(P, lift_to_int(FM))
    cp_coeffs = collect(coefficients(f))
    return compute_Lpolynomial(weight, q, polygon, relative_precision, cp_coeffs, verbose)
end


function _default_reduction_selection(fe::ZetaFrontend, S)
    configuration = reduction_setup(fe, S, :default)
    return configuration.policy, configuration.S, configuration.selected_variable
end

function _default_reduction_selection(f, P, S)
    fe = ProjectiveHypersurface{typeof(f)}(f, P)
    return _default_reduction_selection(fe, S)
end

function _resolve_controlled_selection(fe::ZetaFrontend, S)
    (; n, d) = cohomology_quotient(fe)
    if S == [-1]
        last_index = fe isa CyclicCover ? min(n, d - 1) : n
        S = collect(0:last_index)
    end
    _validate_controlled_selection(n, S)
    length(S) <= d || error("Length of S must be <= $d")
    return S
end

function _maximum_frobenius_source_order(fe, Basis, N_m, P)
    maximum_order = terminal_pole_order(P)
    for basis_entry in Basis
        pole_order = Int(basis_entry[2])
        pole_order in eachindex(N_m) ||
            throw(ArgumentError("series precision is missing pole order $pole_order"))
        precision = Int(N_m[pole_order])
        precision > 0 || continue
        source = _frobenius_source(fe, basis_entry)
        maximum_order = max(
            maximum_order,
            Int(_frobenius_pole_order(source, pole_order, precision - 1)),
        )
    end
    return maximum_order
end

struct _RequestedRelativePrecision{T<:AbstractVector,B}
    values::T
    basis::B
    use_automatic_floor::Bool
end

struct _DenseHandoffRequest
    order::Int
    source_order::Int
end

function _dense_handoff_basis(f, P, params)
    degrees = _add_basis_cache_degrees!(Int[], P, P.d)
    cache = PolyExpCache(P.n + 1, params.termorder, degrees, ())
    basis = compute_monomial_bases(f, P, params, cache)
    basis === nothing && return nothing, nothing, cache
    flat_basis = Any[
        [monomial, order] for (order, monomials) in zip(pole_orders(P), basis) for
        monomial in monomials
    ]
    return basis, flat_basis, cache
end

"""
    zeta_coefficients(fe::ZetaFrontend; ...)

Computes the zeta coefficients for a supported ``ZetaFrontend`` over a finite
field. Supported frontends are ``ProjectiveHypersurface`` and ``CyclicCover``.
The degree-two cyclic-cover frontend is also available as ``DoubleCover``.
The returned vector contains the coefficients of the middle-cohomology
L-polynomial in descending powers of ``T``, as `ZZRingElem`s, with constant
coefficient `1` last. A nonsmooth frontend generally returns `false`. An
explicit dense handoff with `changef=false` raises `ArgumentError` when the
defining model fails its smoothness check.

Keyword arguments:
- `S=[-1]`: controls the S-smooth model used by the reduction. The default
  selects all ambient projective variable indices `0:n`. For a cyclic cover,
  including a double cover, with branch degree `d`, it
  selects `0:min(n, d - 1)`. On a projective hypersurface, `S=[]` with a
  controlled DepthFirst, PChunk, VarByVar, or SupportCone policy uses the
  [empty-selection dense handoff](@ref "Empty-selection dense handoff") for
  nondegenerate models.
- `verbose=0`: controls diagnostic output; zero prints nothing and larger
  values print progressively more detail.
- `changef=true`: if the input is not an S-smooth model, allows the algorithm
  to try a random change of variables to find one. The controlled
  model search returns `false` if it finds no suitable model.
- `givefrobmat=false`: if true, returns `(F, coeffs)`, the Frobenius matrix
  and the coefficient vector. The matrix uses a cohomology basis of the
  model chosen for reduction.
- `algorithm=:default`: selects the controlled-reduction algorithm; `:default`
  chooses automatically. Projective hypersurfaces also accept the experimental
  selectors `:akr`, `:akr_naive`, and `:akr_levelbylevel` (see
  [AKR pole reduction](@ref)). Cyclic covers default to `:depthfirst` and also
  support explicit CPU execution with `:varbyvar` and `S=[n]`, or `:pchunk`.
  Projective hypersurfaces also support the experimental CPU-only
  `:supportcone` policy.
- `controlled_reduction_method=:auto` prefers Costa's Proposition 1.18 on
  eligible nondegenerate projective hypersurfaces. With the default or
  DepthFirst policy, it chooses S-smooth reduction for plane curves of degree
  at least seven with all monomials of that degree present and characteristic
  at most eleven. With `changef=true`, the same policies choose S-smooth
  reduction for quartic surfaces of characteristic at most seven whose
  equations have at least 27 terms or require a change of coordinates for
  nondegenerate reduction.
  Use `:Ssmooth` for Proposition 1.15 or `:nondegenerate` to require Proposition 1.18.
  A non-default `S`, including `S=[]`, or an incompatible execution option
  selects `:Ssmooth` under `:auto`. With `changef=true`, the frontend can
  search for a nondegenerate model and compute the cohomology basis of that
  equation. With `changef=false`, a degenerate equation uses `:Ssmooth` in
  its original coordinates under `:auto`. An explicit `:nondegenerate`
  request raises `ArgumentError` when its model or options are inapplicable.
- `relative_precision`, `series_precision`, and `algorithm_precision`: precision
  inputs for non-hypersurface frontends. Hypersurface frontends reject these
  keywords. ``CyclicCover`` selects precision automatically over the prime
  field when `p > r(n+1)-1` and `p` does not divide the branch degree, for
  cover degree `r` and base dimension `n`. Supply both `series_precision` and
  `algorithm_precision` for an explicit, uncertified plan. Double covers
  over smaller odd primes require the explicit pair.
  `relative_precision` defaults to the Weil-bound formula and acts as a lower
  bound with the automatic plan. It accepts an integer for all pole orders
  or a vector with one entry for each pole order from `1` through `n+1`, in
  ascending order, including empty Hodge pieces. The automatic plan requires
  nonnegative integers.
  `series_precision` accepts an integer for all pole orders or a vector in
  ascending pole order. `algorithm_precision` is an integer. Boolean values
  are not accepted for any explicit precision keyword.
- `use_gpu=false`: enables GPU execution for supported operations.
- `use_threads=false`: enables threaded execution for supported operations.
- `dense_reduction=nothing` selects an experimental AKR method for
  projective hypersurfaces. It accepts `:akr`, `:akr_naive`, or
  `:akr_levelbylevel` (`:akr` aliases `:akr_naive`). An explicit method must
  match the AKR preset selected by `algorithm`.
- `handoff_pole_order=nothing` specifies the experimental intermediate pole
  order. A controlled policy requires this order when `dense_reduction` is
  specified and hands off to the dense method there. An AKR `algorithm` preset
  selects its dense method implicitly and can use this order as its first target
  before continuing to the terminal pole order. The order must lie between the
  quotient's terminal pole order and the maximum generated Frobenius pole order,
  inclusive. A preconfigured `context` permits only the terminal handoff order.
  See [Dense reduction handoff](@ref) for the stage inputs.
- `linear_recurrence_algorithm=:finitediff` selects finite differences or the
  experimental square-root method (`:sqrt`) for linear recurrence evaluation
  in CPU DepthFirst and PChunk reductions with `fastevaluation=true`.
- `sqrt_linear_recurrence_min_length=nothing` sets the minimum run length for the
  square-root method. Supply a positive integer to enable it for eligible runs
  at or above that length. A cutoff of `nothing` selects finite differences.

With a pre-generated `context` for a DepthFirst reduction of a projective
hypersurface, omitting `linear_recurrence_algorithm` or passing `nothing` inherits
the context's algorithm. Pass `:finitediff` explicitly to select finite
differences. Omitting `sqrt_linear_recurrence_min_length` inherits the context's
cutoff. Passing `nothing` explicitly resets the cutoff to the default and
selects finite differences.

The `termorder`, `vars_reversed`, `fastevaluation`, `always_use_bigints`,
`linear_recurrence_algorithm`, `sqrt_linear_recurrence_min_length`, `context`, and
`precision_info` keywords are internal or experimental and may change. Their
current defaults are `:invlex`, `false`, `true`, `false`, `:finitediff`, `nothing`,
`nothing`, and `nothing`, respectively.

The returned coefficients can be passed to [`L_polynomial`](@ref),
[`zeta_function`](@ref), and other coefficient-taking invariants.

`precision_theorem = :auto` selects the default Frobenius precision plan.
Pass a [`PrecisionTheorem`](@ref) instance to select a theorem explicitly.
An unmet hypothesis or a combination with `precision_info`, `series_precision`,
or `algorithm_precision` raises `ArgumentError`. Positive `verbose` reports
the theorem used.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> fe = DeRham.ProjectiveHypersurface(f);

julia> DeRham.zeta_coefficients(fe)
3-element Vector{ZZRingElem}:
 7
 1
 1
```
"""
function zeta_coefficients(fe::ZetaFrontend; precision_theorem = :auto, kwargs...)
    return _zeta_coefficients(fe, nothing; precision_theorem, kwargs...)
end

function _zeta_coefficients(
    fe::ZetaFrontend,
    relative_request;
    verbose = 0,
    givefrobmat = false,
    kwargs...,
)
    result = _zeta_frobenius(fe, relative_request; verbose, givefrobmat, kwargs...)
    result === false && return false
    (; FM, cohomology_weight, q, hodge_polygon, r_m) = result
    coefficients = if iszero(size(FM, 1))
        ZZRingElem[ZZ(1)]
    else
        zeta_coefficients_from_frobenius(FM, cohomology_weight, q, hodge_polygon, r_m, verbose)
    end
    return givefrobmat ? (FM, coefficients) : coefficients
end

function _validate_zeta_input(
    fe::ZetaFrontend,
    precision_theorem;
    precision_info = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
)
    _validate_precision_theorem_choice(
        precision_theorem;
        precision_info,
        series_precision,
        algorithm_precision,
    )
    if fe isa DoubleCover
        check_input(fe)
    elseif fe isa CyclicCover
        return check_input(fe; throw_on_nonsmooth = precision_theorem !== :auto)
    end
    return nothing
end

"""
    _validate_zeta_request(fe, relative_request = nothing; kwargs...)

Check the input and options shared by the zeta and Frobenius pipelines. For a
cyclic cover, resolve the precision theorem and reduction setup on the given
model. Projective execution resolves its model before checking the
model-dependent setup.
"""
function _validate_zeta_request(
    fe::ZetaFrontend,
    relative_request = nothing;
    S = [-1],
    verbose = 0,
    changef = true,
    givefrobmat = false,
    algorithm = :default,
    termorder = :invlex,
    vars_reversed = false,
    fastevaluation = true,
    always_use_bigints = false,
    use_gpu = false,
    use_threads = false,
    controlled_reduction_method = :auto,
    linear_recurrence_algorithm = nothing,
    sqrt_linear_recurrence_min_length = _UNSPECIFIED_SQRT_LINEAR_RECURRENCE_MIN_LENGTH,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    context = nothing,
    precision_info = nothing,
    relative_precision = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
    precision_theorem = :auto,
)
    _validate_zeta_input(
        fe,
        precision_theorem;
        precision_info,
        series_precision,
        algorithm_precision,
    ) === false && return false
    expected_source_order = nothing
    if handoff_pole_order isa _DenseHandoffRequest
        expected_source_order = handoff_pole_order.source_order
        handoff_pole_order = handoff_pole_order.order
    end
    _validate_reduction_setup(
        fe,
        algorithm;
        use_gpu,
        context,
        controlled = handoff_pole_order === nothing,
    )
    linear_recurrence_algorithm, sqrt_linear_recurrence_min_length =
        _resolve_linear_recurrence_options(
            context,
            linear_recurrence_algorithm,
            sqrt_linear_recurrence_min_length,
        )
    use_explicit_precision = false
    if fe isa ProjectiveHypersurface
        if relative_precision !== nothing ||
           series_precision !== nothing ||
           algorithm_precision !== nothing
            throw(
                ArgumentError(
                    "explicit precision keywords are not supported for $(typeof(fe))",
                ),
            )
        end
    else
        precision_info === nothing ||
            throw(ArgumentError("precision_info is not accepted for $(typeof(fe))"))
        if relative_request !== nothing && relative_precision !== nothing
            throw(
                ArgumentError(
                    "provide relative precision as either a positional argument or a keyword",
                ),
            )
        end
        use_explicit_precision =
            series_precision !== nothing ||
            algorithm_precision !== nothing ||
            (
                precision_theorem === :auto && !(
                    fe isa CyclicCover && _supports_sharp_pole_bound(
                        fe,
                        Int(characteristic(parent(polynomial(fe)))),
                    )
                )
            )
        if use_explicit_precision
            series_precision === nothing &&
                throw(ArgumentError("series_precision is required for $(typeof(fe))"))
            algorithm_precision === nothing &&
                throw(ArgumentError("algorithm_precision is required for $(typeof(fe))"))
        end
    end

    fe isa CyclicCover || check_input(fe)
    reduction_options = (;
        use_gpu,
        use_threads,
        always_use_bigints,
        fastevaluation,
        context,
        dense_reduction,
        handoff_pole_order,
    )
    request = (;
        S,
        verbose,
        changef,
        givefrobmat,
        algorithm,
        termorder,
        vars_reversed,
        controlled_reduction_method,
        linear_recurrence_algorithm,
        sqrt_linear_recurrence_min_length,
        reduction_options,
        precision_info,
        relative_precision,
        series_precision,
        algorithm_precision,
        precision_theorem,
        use_explicit_precision,
        expected_source_order,
    )
    setup = fe isa CyclicCover ? _zeta_reduction_setup(fe, request) : nothing
    return (; request..., setup)
end

function _zeta_reduction_setup(fe, request)
    (;
        S,
        algorithm,
        controlled_reduction_method,
        changef,
        verbose,
        linear_recurrence_algorithm,
        reduction_options,
        precision_theorem,
    ) = request
    (; dense_reduction, handoff_pole_order, context) = reduction_options
    fe, controlled_reduction_method = _select_controlled_reduction_method(
        fe,
        controlled_reduction_method,
        S,
        algorithm,
        changef,
        verbose,
        linear_recurrence_algorithm,
        reduction_options,
    )
    p = Int64(characteristic(parent(polynomial(fe))))
    precision_theorem = _check_precision_theorem_model(fe, p, precision_theorem)
    if handoff_pole_order === nothing
        S =
            controlled_reduction_method === :nondegenerate ? Int[] :
            _resolve_controlled_selection(fe, S)
        configuration = reduction_setup(
            fe,
            S,
            algorithm;
            reduction_options...,
            controlled_reduction_method,
        )
        handoff_order = configuration.handoff_pole_order
    else
        configuration = nothing
        _, handoff_order = _resolve_dense_reduction_options(
            fe,
            algorithm,
            dense_reduction,
            handoff_pole_order,
            cohomology_quotient(fe);
            context,
        )
    end
    return (;
        fe,
        p,
        S,
        precision_theorem,
        controlled_reduction_method,
        configuration,
        handoff_order,
    )
end

function _zeta_frobenius(fe::ZetaFrontend, relative_request; kwargs...)
    request = _validate_zeta_request(fe, relative_request; kwargs...)
    request === false && return false
    (;
        verbose,
        changef,
        givefrobmat,
        algorithm,
        termorder,
        vars_reversed,
        linear_recurrence_algorithm,
        sqrt_linear_recurrence_min_length,
        reduction_options,
        precision_info,
        relative_precision,
        series_precision,
        algorithm_precision,
        use_explicit_precision,
        expected_source_order,
    ) = request
    (;
        use_gpu,
        use_threads,
        always_use_bigints,
        fastevaluation,
        context,
        handoff_pole_order,
    ) = reduction_options
    setup = request.setup === nothing ? _zeta_reduction_setup(fe, request) : request.setup
    (;
        fe,
        p,
        S,
        precision_theorem,
        controlled_reduction_method,
        configuration,
        handoff_order,
    ) = setup
    f = polynomial(fe)
    P = cohomology_quotient(fe)
    PR = parent(f)
    q = p
    (; n, d) = P
    basis_params = (; termorder, verbose)

    (0 < verbose) && println("p = $p")
    (9 < verbose) && println("Working with a degree $d hypersurface in P^$n")

    cyclic_layout = nothing
    if handoff_order === nothing
        basis_S = configuration.S
        if fe isa CyclicCover && !(fe isa DoubleCover)
            cyclic_layout = _cyclic_cover_layout(fe, basis_S, basis_params)
            cyclic_bases = _cyclic_cover_bases(f, cyclic_layout, basis_params)
            Basis = _cyclic_cover_columns(cyclic_bases)
        else
            cache = controlled_reduction_cache(n, d, basis_S, basis_params, P)
            bases = get_basis_of_cohomology_twoflavors(f, P, basis_S, basis_params, cache)
            bases === false && return false
            basis, Basis = bases
        end
    else
        basis, Basis, cache = _dense_handoff_basis(f, P, basis_params)
        if basis === nothing
            check_smoothness(f) && throw(
                ArgumentError("cannot compute a cohomology basis for the dense handoff"),
            )
            changef && return false
            throw(ArgumentError("f is not smooth"))
        end
    end

    #println("Basis of cohomology is $Basis")
    (9 < verbose) && println("Basis of cohomology is $Basis")

    if precision_info !== nothing
        (hodge_polygon, r_m, N_m, M) = precision_info
    elseif use_explicit_precision
        hodge_polygon = _hodge_polygon(Basis, P)
        (hodge_polygon, r_m, N_m, M) = _explicit_precision_information(
            P,
            hodge_polygon,
            weight(fe),
            p;
            relative_precision = relative_request === nothing ? relative_precision :
                                 relative_request.values,
            series_precision = series_precision,
            algorithm_precision = algorithm_precision,
        )
        if relative_request !== nothing && relative_request.use_automatic_floor
            r_m = max.(r_m, calculate_relative_precision(hodge_polygon, weight(fe), p))
        end
    elseif relative_request !== nothing
        precision_information_for_request =
            relative_request.use_automatic_floor ? precision_information_max_auto_r_m :
            precision_information_user_r_m
        (hodge_polygon, r_m, N_m, M) = precision_information_for_request(
            fe,
            relative_request.values;
            basis = something(relative_request.basis, Basis),
            precision_theorem,
            verbose,
        )
    else
        (hodge_polygon, r_m, N_m, M) = calculate_precision_information(
            fe,
            Basis,
            verbose;
            relative_precision,
            precision_theorem,
        )
    end
    if controlled_reduction_method === :nondegenerate && !isempty(Basis)
        M = _nondegenerate_working_precision(fe, p, hodge_polygon, r_m, N_m, M)
    end

    if handoff_pole_order !== nothing
        max_source_order_bound = _maximum_frobenius_source_order(fe, Basis, N_m, P)
        handoff_order <= max_source_order_bound || throw(
            ArgumentError("handoff_pole_order exceeds the Frobenius source pole order"),
        )
        if expected_source_order !== nothing &&
           expected_source_order != max_source_order_bound
            throw(
                ArgumentError(
                    "handoff_source_order=$expected_source_order must match the maximum Frobenius source pole order $max_source_order_bound",
                ),
            )
        end
        dense_only = handoff_order == max_source_order_bound
        dense_only || (S = _resolve_controlled_selection(fe, S))
        configuration = reduction_setup(
            fe,
            S,
            algorithm;
            reduction_options...,
            controlled_reduction_method,
            dense_only,
        )
    end
    if handoff_order !== nothing && configuration.policy !== :dense_handoff
        controlled_reduction_cache(
            n,
            d,
            configuration.S,
            basis_params,
            P;
            basis_cache = cache,
        )
    end

    algorithm = configuration.policy
    dense_method = configuration.dense_reduction
    S = configuration.S
    if configuration.selected_variable !== nothing
        selected_variable = configuration.selected_variable
        vars = gens(PR)
        new_vars = copy(vars)
        for j = 0:n
            if j == selected_variable
                new_vars[selected_variable+1] = vars[n+1]
            end
        end
        new_vars[n+1] = vars[selected_variable+1]
    end

    # vars_reversed = false
    params = ZetaFunctionParams(
        verbose,
        givefrobmat,
        algorithm,
        termorder,
        vars_reversed,
        fastevaluation,
        always_use_bigints,
        use_gpu,
        use_threads,
        linear_recurrence_algorithm,
        sqrt_linear_recurrence_min_length,
        dense_method,
        handoff_order,
    )

    (1 < verbose) && println("N_m=$N_m")

    (9 < verbose) && println(
        "We work modulo $p^$M, and compute up to the $N_m-th term of the Frobenius power series",
    )

    residue = _precision_residue_modulus(p, M, always_use_bigints)

    precisionring, = residue_ring(ZZ, residue)
    precisionringpoly, pvars = polynomial_ring(precisionring, ["x$i" for i = 0:n])

    if cyclic_layout !== nothing
        FM = _cyclic_cover_frobenius_matrix(
            f,
            cyclic_layout,
            cyclic_bases,
            p,
            M,
            N_m,
            changef,
            params,
            precisionringpoly,
            configuration,
        )
        FM === false && return false
        return (; FM, cohomology_weight = weight(fe), q, hodge_polygon, r_m)
    end

    if configuration.controlled_reduction_method === :nondegenerate
        f_changed = false
        maps =
            isempty(Basis) ? nothing :
            NondegenerateReductionMaps(f, M, precisionring, params, cache)
        model_setup = (; lifted = nothing, right_inverse = maps)
    elseif (0 < verbose)
        println("Computing reduction setup...")
        @time f_changed, f, model_setup = _find_reduction_model(
            Val(algorithm),
            f,
            P,
            p,
            M,
            S,
            params,
            changef,
            cache,
            precisionringpoly,
        )
    else
        f_changed, f, model_setup = _find_reduction_model(
            Val(algorithm),
            f,
            P,
            p,
            M,
            S,
            params,
            changef,
            cache,
            precisionringpoly,
        )
    end

    # For large examples, force a GC here; Julia's GC doesn't seem to automatically cause the
    # garbage collector to run if GPU allocations become too much.
    if 5 <= n
        if (0 < verbose)
            println("collecting garbage...")
            @time GC.gc()
        else
            GC.gc()
        end
    end

    if (f == false)
        (0 < verbose) && println("f is not smooth (or not S-smooth) and we're done. ")
        return false
    end

    (; lifted, right_inverse) = model_setup

    # recomputes basis if f is different
    if f_changed
        (0 < verbose) && println("New model is $f")
        fe = typeof(fe)(f)
        f = polynomial(fe)
        P = cohomology_quotient(fe)
        basis = compute_monomial_bases(f, P, params, cache) # basis of cohomology
        Basis = []
        for (i, m) in enumerate(pole_orders(P))
            for j in basis[i]
                push!(Basis, [j, m])
            end
        end
        (9 < verbose) && println("New basis of cohomology is $Basis")
    end

    cohomology_weight = weight(fe)
    if isempty(Basis)
        FM = matrix_space(precisionring, 0, 0)()
        return (; FM, cohomology_weight, q, hodge_polygon, r_m)
    end

    for i = 1:length(Basis)
        Basis[i][1] = liftCoefficients(precisionring, precisionringpoly, Basis[i][1])
    end

    (9 < verbose) && println("Basis of cohomology is $Basis")


    fLift =
        lifted === nothing ? liftCoefficients(precisionring, precisionringpoly, f) : lifted
    if (0 < verbose)
        println("\nApplying Frobenius to basis elements")
        @time FBasis = applyFrobeniusToBasis(Basis, fe, N_m, p, params)
    else
        FBasis = applyFrobeniusToBasis(Basis, fe, N_m, p, params)
    end

    (0 < verbose) && println("\nStarting pole reduction...")
    Reductions = _reduce_frobenius_transform(
        FBasis,
        N_m,
        fLift,
        fe,
        right_inverse,
        p,
        params,
        cache,
        context,
        configuration,
    )
    (2 < verbose) && println(Reductions)

    FM = compute_frobenius_matrix(fe, p, N_m, Reductions, Basis, basis, M, params, cache)
    (9 < verbose) && println("The Frobenius matrix is $FM")
    return (; FM, cohomology_weight, q, hodge_polygon, r_m)
end

"""
    zeta_coefficients(f; S=[-1], verbose=0, changef=true, givefrobmat=false,
                      algorithm=:default, use_gpu=false, use_threads=false)

Computes the zeta coefficients for the projective hypersurface defined by the
homogeneous Oscar polynomial ``f`` over a finite field of characteristic ``p``.
This polynomial convenience method wraps ``f`` in a ``ProjectiveHypersurface``
and forwards the options to the frontend method. For descriptions of its keyword
options, see [`zeta_coefficients`](@ref). The returned vector contains
the coefficients of the middle-cohomology L-polynomial in descending powers of
``T``, as `ZZRingElem`s, with constant coefficient `1` last. A nonsmooth
polynomial generally yields `false`. An explicit dense handoff with
`changef=false` raises `ArgumentError` when the defining model fails its
smoothness check. See the frontend method for the handling of `changef` and
the supported precision options.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> DeRham.zeta_coefficients(f)
3-element Vector{ZZRingElem}:
 7
 1
 1
```
"""
function zeta_coefficients(
    f;
    S = [-1],
    verbose = 0,
    changef = true,
    givefrobmat = false,
    algorithm = :default,
    termorder = :invlex,
    vars_reversed = false,
    fastevaluation = true,
    always_use_bigints = false,
    use_gpu = false,
    use_threads = false,
    controlled_reduction_method = :auto,
    linear_recurrence_algorithm = nothing,
    sqrt_linear_recurrence_min_length = _UNSPECIFIED_SQRT_LINEAR_RECURRENCE_MIN_LENGTH,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    context = nothing,
    precision_info = nothing,
    relative_precision = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
    precision_theorem = :auto,
)
    return zeta_coefficients(
        ProjectiveHypersurface(f);
        S = S,
        verbose = verbose,
        changef = changef,
        givefrobmat = givefrobmat,
        algorithm = algorithm,
        termorder = termorder,
        vars_reversed = vars_reversed,
        fastevaluation = fastevaluation,
        always_use_bigints = always_use_bigints,
        use_gpu = use_gpu,
        use_threads = use_threads,
        controlled_reduction_method = controlled_reduction_method,
        linear_recurrence_algorithm = linear_recurrence_algorithm,
        sqrt_linear_recurrence_min_length = sqrt_linear_recurrence_min_length,
        dense_reduction = dense_reduction,
        handoff_pole_order = handoff_pole_order,
        context = context,
        precision_info = precision_info,
        relative_precision = relative_precision,
        series_precision = series_precision,
        algorithm_precision = algorithm_precision,
        precision_theorem,
    )
end

_frontend_with_polynomial(fe::ZetaFrontend, f) = typeof(fe)(f)
_frontend_with_polynomial(::ProjectiveHypersurface, f) = ProjectiveHypersurface(f)
_frontend_with_polynomial(fe::CyclicCover, f) = CyclicCover(f, _cover_degree(fe.P))

"""
a wrapper to zeta_coefficients

INPUTS:
* "f" -- Oscar polynomial (should be homogeneous) over the integers
* "p" -- a prime number, integer

"""
function zeta_coefficients(
    fe::ZetaFrontend,
    p;
    S = [-1],
    verbose = 0,
    changef = true,
    givefrobmat = false,
    algorithm = :default,
    termorder = :invlex,
    vars_reversed = false,
    fastevaluation = false,
    always_use_bigints = false,
    use_gpu = false,
    use_threads = false,
    controlled_reduction_method = :auto,
    linear_recurrence_algorithm = nothing,
    sqrt_linear_recurrence_min_length = _UNSPECIFIED_SQRT_LINEAR_RECURRENCE_MIN_LENGTH,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    context = nothing,
    precision_info = nothing,
    relative_precision = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
    precision_theorem = :auto,
)
    _validate_precision_theorem_choice(
        precision_theorem;
        precision_info,
        series_precision,
        algorithm_precision,
    )
    @assert is_prime(p) "p must be prime"
    f = polynomial(fe)
    PR = parent(f)
    _, hom = change_base_ring(GF(p), PR)
    return zeta_coefficients(
        _frontend_with_polynomial(fe, hom(f));
        S = S,
        verbose = verbose,
        changef = changef,
        givefrobmat = givefrobmat,
        algorithm = algorithm,
        termorder = termorder,
        vars_reversed = vars_reversed,
        fastevaluation = fastevaluation,
        always_use_bigints = always_use_bigints,
        use_gpu = use_gpu,
        use_threads = use_threads,
        controlled_reduction_method = controlled_reduction_method,
        linear_recurrence_algorithm = linear_recurrence_algorithm,
        sqrt_linear_recurrence_min_length = sqrt_linear_recurrence_min_length,
        dense_reduction = dense_reduction,
        handoff_pole_order = handoff_pole_order,
        context = context,
        precision_info,
        relative_precision = relative_precision,
        series_precision = series_precision,
        algorithm_precision = algorithm_precision,
        precision_theorem,
    )
end

function zeta_coefficients(
    f,
    p;
    S = [-1],
    verbose = 0,
    changef = true,
    givefrobmat = false,
    algorithm = :default,
    termorder = :invlex,
    vars_reversed = false,
    fastevaluation = false,
    always_use_bigints = false,
    use_gpu = false,
    use_threads = false,
    controlled_reduction_method = :auto,
    linear_recurrence_algorithm = nothing,
    sqrt_linear_recurrence_min_length = _UNSPECIFIED_SQRT_LINEAR_RECURRENCE_MIN_LENGTH,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    context = nothing,
    precision_info = nothing,
    relative_precision = nothing,
    series_precision = nothing,
    algorithm_precision = nothing,
    precision_theorem = :auto,
)
    return zeta_coefficients(
        ProjectiveHypersurface(f),
        p;
        S = S,
        verbose = verbose,
        changef = changef,
        givefrobmat = givefrobmat,
        algorithm = algorithm,
        termorder = termorder,
        vars_reversed = vars_reversed,
        fastevaluation = fastevaluation,
        always_use_bigints = always_use_bigints,
        use_gpu = use_gpu,
        use_threads = use_threads,
        controlled_reduction_method = controlled_reduction_method,
        linear_recurrence_algorithm = linear_recurrence_algorithm,
        sqrt_linear_recurrence_min_length = sqrt_linear_recurrence_min_length,
        dense_reduction = dense_reduction,
        handoff_pole_order = handoff_pole_order,
        context = context,
        precision_info,
        relative_precision = relative_precision,
        series_precision = series_precision,
        algorithm_precision = algorithm_precision,
        precision_theorem,
    )
end


"""
    zeta_coefficients_with_precision(f, r::Integer; basis=nothing, verbose=0, kwargs...)

Compute the zeta coefficients for the hypersurface defined by ``f``, using ``r``
as a requested relative ``p``-adic precision for the Frobenius matrix. This
scalar overload applies the same request to every Hodge-filtered piece. The
intermediate Frobenius matrix, or the returned matrix when `givefrobmat=true`,
is computed to at least that relative precision for proven algorithms and may
use greater precision when needed for the zeta coefficients to be correct.
For an experimental algorithm, including an explicit dense handoff, the request
sets the working precision calculation. The resulting accuracy is uncertified.

- `f`: homogeneous polynomial over a finite field.
- `r`: requested relative precision, repeated across the Hodge-filtered pieces.
- `basis`: optional cohomology basis; the package computes one by default.
- `verbose`: diagnostic verbosity.
- `kwargs...`: keywords forwarded to [`zeta_coefficients`](@ref), including
  `controlled_reduction_method` and `precision_theorem`.

Returns the descending `ZZRingElem` coefficient vector, or `false` when no
smooth model is found. An explicit dense handoff with `changef=false` raises
`ArgumentError` when the defining model fails its smoothness check. An unmet
hypothesis of an explicitly selected precision theorem raises `ArgumentError`.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> length(DeRham.zeta_coefficients_with_precision(f, 1))
3
```
"""
function zeta_coefficients_with_precision(
    fe::ZetaFrontend,
    r::Integer;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    r_m = fill(Int(r), length(pole_orders(cohomology_quotient(fe))))
    return zeta_coefficients_with_precision(
        fe,
        r_m;
        basis = basis,
        verbose = verbose,
        kwargs...,
    )
end

function zeta_coefficients_with_precision(
    f,
    r::Integer;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    return zeta_coefficients_with_precision(
        ProjectiveHypersurface(f),
        r;
        basis = basis,
        verbose = verbose,
        kwargs...,
    )
end

"""
    zeta_coefficients_with_precision(f, r_m::AbstractVector; basis=nothing, verbose=0, kwargs...)

Vector-precision overload of [`zeta_coefficients_with_precision`](@ref).
`r_m` gives one requested relative precision for the Frobenius matrix on each
Hodge-filtered piece and must have the length required by the basis. The
intermediate Frobenius matrix, or the returned matrix when `givefrobmat=true`,
is computed to at least each requested relative precision for proven algorithms
and may use greater precision when needed for the zeta coefficients to be
correct. For an experimental algorithm, including an explicit dense handoff,
the requests set the working precision calculation. The resulting accuracy is
uncertified. The return value and other keywords match the scalar overload.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> length(DeRham.zeta_coefficients_with_precision(f, [1, 1]))
3
```
"""
function zeta_coefficients_with_precision(
    fe::ZetaFrontend,
    r::AbstractVector;
    basis = nothing,
    verbose = 0,
    handoff_pole_order = nothing,
    precision_theorem = :auto,
    kwargs...,
)
    if precision_theorem === :auto &&
       fe isa ProjectiveHypersurface &&
       (handoff_pole_order === nothing || basis !== nothing)
        precision_info = precision_information_max_auto_r_m(fe, r; basis, verbose)
        return zeta_coefficients(fe; precision_info, verbose, handoff_pole_order, kwargs...)
    end
    request = _RequestedRelativePrecision(r, basis, true)
    return _zeta_coefficients(
        fe,
        request;
        precision_theorem,
        verbose,
        handoff_pole_order,
        kwargs...,
    )
end

function zeta_coefficients_with_precision(
    f,
    r::AbstractVector;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    return zeta_coefficients_with_precision(
        ProjectiveHypersurface(f),
        r;
        basis = basis,
        verbose = verbose,
        kwargs...,
    )
end

"""
    zeta_coefficients_with_precision(f, hodge_numbers, r_m, N_m, M; basis=nothing, verbose=0, kwargs...)

Advanced overload that supplies the Hodge numbers and the algorithm's
precision data directly. These parameters are tied to the current algorithm
and may change; prefer one of the ``r`` overloads unless you need to reproduce
the current precision calculation. Returns the same value as
[`zeta_coefficients`](@ref). This overload requires `precision_theorem = :auto`.
"""
function zeta_coefficients_with_precision(
    fe::ZetaFrontend,
    hodge_numbers::AbstractVector,
    r_m::AbstractVector,
    N_m::AbstractVector,
    M::Integer;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    precision_info = (SlopesPolygon(hodge_numbers), r_m, N_m, M)
    return zeta_coefficients(
        fe;
        precision_info = precision_info,
        verbose = verbose,
        kwargs...,
    )
end

function zeta_coefficients_with_precision(
    f,
    hodge_numbers::AbstractVector,
    r_m::AbstractVector,
    N_m::AbstractVector,
    M::Integer;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    return zeta_coefficients_with_precision(
        ProjectiveHypersurface(f),
        hodge_numbers,
        r_m,
        N_m,
        M;
        basis = basis,
        verbose = verbose,
        kwargs...,
    )
end
