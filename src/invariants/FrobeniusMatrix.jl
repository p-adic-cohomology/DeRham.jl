"""
    frobenius_matrix_with_precision(
        f, r::Integer; basis=nothing, verbose=0, kwargs...
    )

Compute the Frobenius matrix for the smooth hypersurface defined by ``f`` to
the requested relative ``p``-adic precision ``r``. The scalar request is applied
to every Hodge-filtered piece. With a proven algorithm the returned matrix
meets at least this relative precision for each piece. See
[Dense reduction handoff](@ref) for the precision status of the experimental
options.
Unless `basis` is supplied,
the matrix is expressed in the internal cohomology basis computed by
`get_basis_of_cohomology(f)`;
that helper and its basis ordering are not public API.

A request of zero returns the Hodge-bound zero matrix and requires
`p ≥ nvars(parent(f)) - 1` and both `dense_reduction` and
`handoff_pole_order` to be `nothing`.

- `f`: homogeneous polynomial defining the hypersurface.
- `r`: requested relative ``p``-adic precision for each Hodge-filtered piece.
- `basis`: optional basis to use instead of computing the default basis.
- `verbose`: diagnostic verbosity, forwarded to the computation.
- `controlled_reduction_method=:auto` selects the method as in
  [`zeta_coefficients`](@ref). An explicit `:nondegenerate` request requires
  an eligible model and execution options.
- `kwargs...`: additional keywords forwarded to [`zeta_coefficients`](@ref)
  when `r > 0`.

Returns the Frobenius matrix, or `false` if the input does not meet the
required smoothness condition.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> size(DeRham.frobenius_matrix_with_precision(f, 2))
(2, 2)
```
"""
function frobenius_matrix_with_precision(
    f,
    r::Integer;
    basis = nothing,
    verbose = 0,
    kwargs...,
)
    r_m = fill(Int(r), nvars(parent(f)) - 1)
    return frobenius_matrix_with_precision(
        f,
        r_m;
        basis = basis,
        verbose = verbose,
        kwargs...,
    )
end

"""
    frobenius_matrix_with_precision(
        f, r_m::AbstractVector; basis=nothing, verbose=0, kwargs...
    )

Vector-precision overload of [`frobenius_matrix_with_precision`](@ref).
Let `n = nvars(parent(f)) - 1`. The vector `r_m` has `n` entries in
ascending pole order. Entry `r_m[m]` requests the relative ``p``-adic
precision for pole order `m`, including orders with no basis columns.
With a proven algorithm the returned matrix meets at least these relative
precisions. See [Dense reduction handoff](@ref) for the precision status
of the experimental options. Any zero entry requires
`p ≥ nvars(parent(f)) - 1`. An all-zero request returns the Hodge-bound
zero matrix and requires both `dense_reduction` and `handoff_pole_order`
to be `nothing`. The matrix is expressed in that basis, which defaults
to DeRham's internal `get_basis_of_cohomology(f)` basis.

- `f`: homogeneous polynomial defining the hypersurface.
- `r_m`: vector of requested relative precisions, one per Hodge-filtered piece.
- `basis`: optional basis to use instead of computing the default basis.
- `verbose`: diagnostic verbosity, forwarded to the computation.
- `controlled_reduction_method=:auto`: same method selection as the scalar overload.
- `kwargs...`: additional keywords forwarded to [`zeta_coefficients`](@ref)
  when any entry of `r_m` is positive.

"""
function frobenius_matrix_with_precision(
    f,
    r::AbstractVector;
    basis = nothing,
    verbose = 0,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    controlled_reduction_method = :auto,
    kwargs...,
)
    p = Int(characteristic(parent(f)))
    n = nvars(parent(f)) - 1
    r_m = [Int(x) for x in r]
    _validate_series_precision_request(p, n, r_m)
    if all(iszero, r_m)
        (dense_reduction === nothing && handoff_pole_order === nothing) || throw(
            ArgumentError(
                "all-zero relative precision requires dense_reduction=nothing and handoff_pole_order=nothing",
            ),
        )
        if controlled_reduction_method !== :auto && controlled_reduction_method !== :Ssmooth
            options = (;
                use_gpu = get(kwargs, :use_gpu, false),
                use_threads = get(kwargs, :use_threads, false),
                context = get(kwargs, :context, nothing),
                dense_reduction,
                handoff_pole_order,
            )
            model, _ = _select_controlled_reduction_method(
                ProjectiveHypersurface(f),
                controlled_reduction_method,
                get(kwargs, :S, [-1]),
                get(kwargs, :algorithm, :default),
                get(kwargs, :changef, true),
                verbose,
                something(get(kwargs, :linear_recurrence_algorithm, nothing), :finitediff),
                options,
            )
            f = polynomial(model)
        end
        check_smoothness(f) || return false
        cohomology_basis = basis === nothing ? get_basis_of_cohomology(f) : basis
        hodge_polygon = _hodge_polygon(cohomology_basis, n)
        hodge_numbers = hodge_polygon.slopelengths
        first_nonzero_piece = findfirst(x -> x > 0, hodge_numbers)
        absolute_precision = first_nonzero_piece === nothing ? 1 : first_nonzero_piece
        precision_ring, = residue_ring(ZZ, BigInt(p)^absolute_precision)
        dimension = sum(hodge_numbers)
        frobenius_matrix = zero_matrix(precision_ring, dimension, dimension)
        return frobenius_matrix
    end
    precision_info =
        precision_information_user_r_m(f, r_m; basis = basis, verbose = verbose)
    result = zeta_coefficients(
        f;
        precision_info = precision_info,
        givefrobmat = true,
        verbose = verbose,
        dense_reduction = dense_reduction,
        handoff_pole_order = handoff_pole_order,
        controlled_reduction_method,
        kwargs...,
    )
    if result == false
        return false
    end
    return result[1]
end
