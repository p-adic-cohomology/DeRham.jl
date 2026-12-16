"""
    frobenius_matrix_with_precision(
        f, r::Integer; basis=nothing, verbose=0, precision_theorem=:auto, kwargs...
    )

Compute the Frobenius matrix for a projective hypersurface or cyclic cover to
the requested relative ``p``-adic precision ``r``. The scalar request is applied
to every Hodge-filtered piece. With a proven algorithm the returned matrix
meets at least this relative precision for each piece. See
[Dense reduction handoff](@ref) for the precision status of the experimental
options.
The matrix is expressed in a cohomology basis of the model used for
reduction. With `changef=true`, the selected method can change the model.

A request of zero returns the Hodge-bound zero matrix and requires
`p` at least the number of pole orders, with both `dense_reduction` and
`handoff_pole_order` set to `nothing`. An explicitly selected precision theorem
must apply to the selected model. A cyclic cover using `:auto` must also
meet the automatic precision theorem's requirements.

- `f`: a frontend or homogeneous polynomial defining the projective hypersurface.
- `r`: requested relative ``p``-adic precision for each Hodge-filtered piece.
- `basis`: optional cohomology basis for computing the precision requirements.
- `verbose`: diagnostic verbosity, forwarded to the computation.
- `controlled_reduction_method=:auto` selects the method as in
  [`zeta_coefficients`](@ref). An explicit `:nondegenerate` request requires
  an eligible model and execution options.
- `precision_theorem=:auto` selects the default precision theorem. Pass a
  [`PrecisionTheorem`](@ref) instance to select a theorem explicitly.
- `kwargs...`: additional keywords forwarded to [`zeta_coefficients`](@ref)
  when `r > 0`.

Returns the Frobenius matrix, or `false` if the input does not meet the
required smoothness condition when using automatic precision. An unmet
hypothesis of an explicitly selected precision theorem raises `ArgumentError`.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> size(DeRham.frobenius_matrix_with_precision(f, 2))
(2, 2)
```
"""
function frobenius_matrix_with_precision(
    fe::ZetaFrontend,
    r::Integer;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    r_m = fill(Int(r), length(pole_orders(cohomology_quotient(fe))))
    return frobenius_matrix_with_precision(
        fe,
        r_m;
        basis = basis,
        verbose = verbose,
        kwargs...,
    )
end

"""
    frobenius_matrix_with_precision(
        f, r_m::AbstractVector; basis=nothing, verbose=0, precision_theorem=:auto, kwargs...
    )

Vector-precision overload of [`frobenius_matrix_with_precision`](@ref).
Let `a` be the number of pole orders. The vector `r_m` has `a` entries in
ascending pole order. Entry `r_m[m]` requests the relative ``p``-adic
precision for pole order `m`, including orders with no basis columns.
With a proven algorithm the returned matrix meets at least these relative
precisions. See [Dense reduction handoff](@ref) for the precision status
of the experimental options. Any zero entry requires
`p ≥ a`. An all-zero request returns the Hodge-bound
zero matrix and requires both `dense_reduction` and `handoff_pole_order`
to be `nothing`. Cyclic covers and explicitly selected precision theorems
have the same requirements as in the scalar overload. The matrix is
expressed in a cohomology basis of the model used for reduction, which may
change with `changef=true`.

- `f`: a frontend or homogeneous polynomial defining the projective hypersurface.
- `r_m`: vector of requested relative precisions, one per Hodge-filtered piece.
- `basis`: optional cohomology basis for computing the precision requirements.
- `verbose`: diagnostic verbosity, forwarded to the computation.
- `controlled_reduction_method=:auto`: same method selection as the scalar overload.
- `precision_theorem=:auto`: same theorem selection as the scalar overload.
- `kwargs...`: additional keywords forwarded to [`zeta_coefficients`](@ref)
  when any entry of `r_m` is positive.

"""
function frobenius_matrix_with_precision(
    fe::ZetaFrontend,
    r::AbstractVector;
    basis = nothing,
    verbose = 0,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    controlled_reduction_method = :auto,
    precision_theorem = :auto,
    kwargs...,
)
    _validate_precision_theorem_choice(
        precision_theorem;
        precision_info = get(kwargs, :precision_info, nothing),
        series_precision = get(kwargs, :series_precision, nothing),
        algorithm_precision = get(kwargs, :algorithm_precision, nothing),
    )
    if fe isa CyclicCover && !(fe isa DoubleCover)
        check_input(fe; throw_on_nonsmooth = precision_theorem !== :auto) === false &&
            return false
    else
        check_input(fe)
    end
    f = polynomial(fe)
    p = Int(characteristic(parent(f)))
    P = cohomology_quotient(fe)
    r_m = _relative_precision_request(p, length(pole_orders(P)), r)
    if all(iszero, r_m)
        (dense_reduction === nothing && handoff_pole_order === nothing) || throw(
            ArgumentError(
                "all-zero relative precision requires dense_reduction=nothing and handoff_pole_order=nothing",
            ),
        )
        if controlled_reduction_method !== :Ssmooth &&
           (controlled_reduction_method !== :auto || precision_theorem !== :auto)
            options = (;
                use_gpu = get(kwargs, :use_gpu, false),
                use_threads = get(kwargs, :use_threads, false),
                context = get(kwargs, :context, nothing),
                dense_reduction,
                handoff_pole_order,
            )
            linear_recurrence_algorithm, _ = _resolve_linear_recurrence_options(
                options.context,
                get(kwargs, :linear_recurrence_algorithm, nothing),
                get(
                    kwargs,
                    :sqrt_linear_recurrence_min_length,
                    _UNSPECIFIED_SQRT_LINEAR_RECURRENCE_MIN_LENGTH,
                ),
            )
            fe, _ = _select_controlled_reduction_method(
                fe,
                controlled_reduction_method,
                get(kwargs, :S, [-1]),
                get(kwargs, :algorithm, :default),
                get(kwargs, :changef, true),
                verbose,
                linear_recurrence_algorithm,
                options,
            )
            f = polynomial(fe)
        end
        if precision_theorem !== :auto || fe isa CyclicCover
            _resolve_precision_theorem(fe, p, r_m, precision_theorem; verbose)
        end
        check_smoothness(f) || return false
        cohomology_basis = basis === nothing ? get_basis_of_cohomology(fe) : basis
        hodge_polygon = _hodge_polygon(cohomology_basis, P)
        hodge_numbers = hodge_polygon.slopelengths
        first_nonzero_piece = findfirst(x -> x > 0, hodge_numbers)
        absolute_precision = first_nonzero_piece === nothing ? 1 : first_nonzero_piece
        precision_ring, = residue_ring(ZZ, BigInt(p)^absolute_precision)
        dimension = sum(hodge_numbers)
        frobenius_matrix = zero_matrix(precision_ring, dimension, dimension)
        return frobenius_matrix
    end
    options = (;
        givefrobmat = true,
        verbose = verbose,
        dense_reduction = dense_reduction,
        handoff_pole_order = handoff_pole_order,
        controlled_reduction_method,
        kwargs...,
    )
    result = if precision_theorem === :auto && fe isa ProjectiveHypersurface
        precision_info = precision_information_user_r_m(fe, r_m; basis, verbose)
        _zeta_frobenius(fe, nothing; precision_info, options...)
    else
        request = _RequestedRelativePrecision(r_m, basis, false)
        _zeta_frobenius(fe, request; precision_theorem, options...)
    end
    return result === false ? false : result.FM
end

frobenius_matrix_with_precision(f, r::Union{Integer,AbstractVector}; kwargs...) =
    frobenius_matrix_with_precision(ProjectiveHypersurface(f), r; kwargs...)
