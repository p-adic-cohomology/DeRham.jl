"""
    computeT(fe, Basis, M, params, cache; source_order=terminal_pole_order(cohomology_quotient(fe)))

Compute the T matrix of Costa's thesis for numerators at `source_order`.
It includes a row for each cohomology basis vector and incorporates the
pole-dependent prescale at the starting order.

fields
------
fe - zeta frontend
Basis - output of compute_monomial_bases
M - algorithm precision
params - the ControlledReductionParamaters
cache - the GradedExpCache used for this controlled reduction
"""
function computeT(
    fe::ZetaFrontend,
    Basis,
    M,
    params,
    cache;
    source_order = terminal_pole_order(cohomology_quotient(fe)),
)
    projection = _cohomology_projection_context(fe, Basis, M, params, cache)
    return _compute_projection_matrix(projection, source_order)
end

function _cohomology_projection_context(
    fe,
    basis_by_order,
    M,
    params,
    cache;
    max_cached_order = 0,
)
    f = polynomial(fe)
    p = characteristic(parent(f))
    n = nvars(parent(f)) - 1
    ring, = residue_ring(ZZ, p^M)
    polynomial_ring_at_precision, = polynomial_ring(ring, ["x$i" for i = 0:n])
    standard_reductions =
        iszero(max_cached_order) ? nothing :
        Dict{Int,Tuple{MatElem,Vector{elem_type(polynomial_ring_at_precision)}}}()
    return (;
        fe,
        basis_by_order,
        M,
        params,
        cache,
        standard_reductions,
        max_cached_order,
        ring,
        polynomial_ring_at_precision,
    )
end

function _compute_projection_matrix(projection, source_order)
    P = cohomology_quotient(projection.fe)
    source_order in pole_orders(P) ||
        throw(ArgumentError("source pole order is outside the cohomology quotient"))
    exponents = projection.cache[numerator_degree(P, source_order)]
    monomials = gen_mon(exponents, projection.polynomial_ring_at_precision)
    return _project_numerators!(projection, monomials, source_order)
end

function _project_numerators!(projection, numerators, source_order)
    (; fe, basis_by_order, M, params, cache, standard_reductions, max_cached_order) =
        projection
    precisionring = projection.ring
    precisionringpoly = projection.polynomial_ring_at_precision
    f = polynomial(fe)
    P = cohomology_quotient(fe)
    n, d = nvars(parent(f)) - 1, total_degree(f)
    len = length(numerators)
    T = zero_matrix(precisionring, 0, len)

    for m in reverse(pole_orders(P))
        l = numerator_degree(P, m)
        basis = basis_by_order[m]
        len_basis = length(basis)
        if m > source_order
            T = vcat(zero_matrix(precisionring, len_basis, len), T)
            continue
        end
        scale = _residue_ring_rational(precisionring, reduction_prescale(fe, BigInt(m)))
        if l >= 0
            exp_vec = cache[l]
            if (l-(d-1)) >= 0
                function build_standard_reduction()
                    cofactor_monomials = compute_monomials(
                        n+1,
                        l-(d-1),
                        precisionringpoly,
                        params.termorder,
                        cache,
                    )
                    inverse = last(
                        monomial_change_basis_inverse_lifted(f, l, basis, M, params, cache),
                    )
                    return inverse, cofactor_monomials
                end
                change_basis_inverse, monomials_domain =
                    if standard_reductions === nothing || m > max_cached_order
                        build_standard_reduction()
                    else
                        get!(build_standard_reduction, standard_reductions, m)
                    end
                len_domain = length(monomials_domain)
                tmp = zero_matrix(precisionring, len_basis, len)

                for j = 1:len # indexing over monomials
                    row_vec = convert_p_to_m([numerators[j]], exp_vec)
                    vec = change_basis_inverse * transpose(row_vec)

                    for k = 1:len_basis
                        tmp[k, j] = scale * vec[k, 1]
                    end

                    # standard reduction step applying Griffiths-Dwork relation
                    term = 0
                    for t = 1:(len_domain*(n+1))
                        t_partial = ceil(Int, t/len_domain)
                        t_domain = t%(len_domain)
                        if t_domain == 0
                            t_domain = len_domain
                        end
                        term =
                            term +
                            vec[t+len_basis, 1] *
                            derivative(monomials_domain[t_domain], t_partial)
                    end
                    numerators[j] = term
                end
                T = vcat(tmp, T)
            else
                tmp = zero_matrix(precisionring, len_basis, len)
                for j = 1:len # indexing over monomials
                    for k = 1:length(basis)
                        tmp[k, j] =
                            scale * coeff(
                                numerators[j],
                                liftCoefficients(
                                    precisionring,
                                    precisionringpoly,
                                    basis[k],
                                ),
                            )
                    end
                end
                T = vcat(tmp, T)
            end
        end
    end

    return T
end

computeT(f::MPolyRingElem, Basis, M, params, cache) =
    computeT(ProjectiveHypersurface(f), Basis, M, params, cache)

function _precomputed_dense_reduction(
    fe::ZetaFrontend,
    Basis,
    M,
    params,
    cache;
    source_order = terminal_pole_order(cohomology_quotient(fe)),
)
    projection = _cohomology_projection_context(fe, Basis, M, params, cache)
    return _precomputed_dense_reduction(projection, source_order)
end

function _precomputed_dense_reduction(projection, source_order)
    T = _compute_projection_matrix(projection, source_order)
    return PrecomputedDenseReduction(
        T,
        source_order,
        projection.fe,
        projection.cache;
        vars_reversed = false,
    )
end

function _project_single_numerator(projection, numerator, order)
    order in pole_orders(cohomology_quotient(projection.fe)) ||
        throw(ArgumentError("source pole order is outside the cohomology quotient"))
    PR = projection.polynomial_ring_at_precision
    if parent(numerator) !== PR
        numerator = liftCoefficients(projection.ring, PR, numerator, false)
    end
    return _project_numerators!(projection, [numerator], order)
end

function _project_numerator(T, numerator, ev, R, VS, vars_reversed)
    coefficients = convert_p_to_m([numerator], ev; vars_reversed = vars_reversed)
    column = VS()
    for i in eachindex(ev)
        column[i, 1] = R(coefficients[i])
    end
    return T * column
end

_projection_ring(reduction::PrecomputedDenseReduction) = base_ring(reduction.matrix)
_projection_rows(reduction::PrecomputedDenseReduction) = nrows(reduction.matrix)

function _project_precomputed_numerator(reduction::PrecomputedDenseReduction, numerator)
    R = _projection_ring(reduction)
    ev = reduction.column_exponents
    return _project_numerator(
        reduction.matrix,
        numerator,
        ev,
        R,
        matrix_space(R, length(ev), 1),
        false,
    )
end

function _check_projection_order(reduction::PrecomputedDenseReduction, source_order)
    source_order == reduction.source_order || throw(
        ArgumentError("precomputed dense reduction starts at $(reduction.source_order)"),
    )
    return nothing
end

function _check_projection_model(reduction::PrecomputedDenseReduction, fe)
    typeof(fe) === typeof(reduction.frontend) && polynomial(fe) == reduction.model ||
        throw(ArgumentError("the projection frontend must match its defining model"))
    return nothing
end

"""
    _rescale_frobenius_column(fe, p, e, N, projected, output_ring; final_scale=nothing)

Remove the source-column prescale from the sum of the pole-order projections.
Applying the common p-adic division after summation preserves cancellation
between contributions. The common exponent is `weight(fe)` minus the p-adic
valuation of the prescale at the last original Frobenius pole order.
"""
function _rescale_frobenius_column(
    fe,
    p,
    e,
    N,
    projected,
    output_ring;
    final_scale = nothing,
)
    R = base_ring(projected)
    pole_order = _frobenius_pole_order(fe, e, N - 1)
    ff = reduction_prescale(_frobenius_target(fe, p), BigInt(pole_order))
    if final_scale === nothing
        val_ff = valuation(ff, p)
        final_val = weight(fe) - val_ff
    else
        final_val = final_scale
        val_ff = weight(fe) - final_val
    end
    inverse_ff = inv(_residue_ring_rational(R, ff / ZZ(p)^val_ff))

    output = zero_matrix(output_ring, length(projected), 1)
    for i = 1:length(projected)
        ele = inverse_ff * projected[i]
        if final_val >= 0
            output[i, 1] = output_ring(lift(ZZ, ele)) * p^final_val
        else
            lifted = divexact(lift(ZZ, ele), ZZ(p)^(-final_val))
            output[i, 1] = output_ring(lifted)
        end
    end
    return output
end

"""
    reduce_order_n_to_basis(fe, p, e, precision, VS, term, T, R, cache, ev; kwargs...)

Project a terminal-pole numerator to cohomology and rescale its Frobenius column.
"""
function reduce_order_n_to_basis(
    fe::ZetaFrontend,
    p,
    e,
    precision,
    VS,
    term,
    T,
    R,
    cache,
    ev;
    output_ring = R,
    final_scale = nothing,
)
    precision == 0 && return zero_matrix(output_ring, nrows(T), 1)
    projected = _project_numerator(T, term[1], ev, R, VS, cache.vars_reversed)
    return _rescale_frobenius_column(
        fe,
        p,
        e,
        precision,
        projected,
        output_ring;
        final_scale = final_scale,
    )
end

function dense_reduce(
    reduction::PrecomputedDenseReduction,
    input,
    source_order::Integer,
    target_order::Symbol,
    context::NamedTuple,
)
    _check_projection_order(reduction, source_order)
    target_order === :basis ||
        throw(ArgumentError("precomputed dense reduction targets the cohomology basis"))
    fe = context.fe
    _check_projection_model(reduction, fe)
    numerator = if input isa MPolyRingElem
        input
    else
        poly, order = input
        _check_projection_order(reduction, order)
        poly
    end
    P = cohomology_quotient(fe)
    cache = context.cache
    cache.n == P.n + 1 || throw(
        ArgumentError("the projection cache must match the frontend's variable count"),
    )
    numerator isa MPolyRingElem && nvars(parent(numerator)) == cache.n || throw(
        ArgumentError("the projection numerator must match the cache's variable count"),
    )
    source_order in pole_orders(P) ||
        throw(ArgumentError("source pole order is outside the cohomology quotient"))
    degree = numerator_degree(P, reduction.source_order)
    _validate_dense_numerator_degree(numerator, degree)
    cache[degree] == reduction.source_exponents ||
        throw(ArgumentError("the projection cache must match the source monomial layout"))
    _validate_projection_columns(reduction, cache.n)
    return _project_precomputed_numerator(reduction, numerator)
end

function _validate_projection_columns(reduction::PrecomputedDenseReduction, n)
    length(reduction.column_exponents) == ncols(reduction.matrix) ||
        throw(ArgumentError("the projection matrix must match the column exponent layout"))
    for exponent in reduction.column_exponents
        _validate_projection_exponent_length(exponent, n)
    end
    return nothing
end

function _frobenius_column_scale_exponents(fe::ZetaFrontend, p, N_m, Basis)
    scale_exponents = Int[]
    for i = 1:length(Basis)
        column = Basis[i]
        e = column[2]
        N = N_m[e]
        if N == 0
            push!(scale_exponents, 0)
        else
            source = _frobenius_source(fe, column)
            pole_order = _frobenius_pole_order(source, e, N - 1)
            target = _frobenius_target(source, p)
            push!(scale_exponents, _frobenius_column_scale_exponent(target, p, pole_order))
        end
    end
    scale_exponents
end

function _frobenius_output_ring(p, base_modulus, scale_exponent)
    output_modulus = BigInt(base_modulus)
    if scale_exponent >= 0
        output_modulus *= BigInt(p)^scale_exponent
    else
        output_modulus, remainder = divrem(output_modulus, BigInt(p)^(-scale_exponent))
        iszero(remainder) || error("Frobenius precision is not p-adic")
    end
    output_modulus > 1 || error("Frobenius precision must be positive")
    output_ring, = residue_ring(ZZ, output_modulus)
    output_ring
end

_frobenius_matrix_base_ring(FM::MatElem) = base_ring(FM)
_frobenius_matrix_base_ring(FM::AbstractMatrix) = parent(FM[1, 1])
_as_frobenius_matrix(FM::MatElem) = FM
_as_frobenius_matrix(FM::AbstractMatrix) = matrix(_frobenius_matrix_base_ring(FM), FM)

function _cyclic_cover_frobenius_matrix(
    f,
    layout,
    bases,
    p,
    M,
    N_m,
    changef,
    params,
    precisionringpoly,
    setup,
)
    changed, model, inverses = _find_Ssmooth_model(f, params, changef) do candidate
        map(layout) do (; quotient, cache)
            _, _, model_setup = _find_reduction_model(
                Val(setup.policy),
                candidate,
                quotient,
                p,
                M,
                setup.S,
                params,
                false,
                cache,
                precisionringpoly,
            )
            return model_setup.right_inverse
        end
    end
    model === false && return false
    if changed
        (0 < params.verbose) && println("New model is $model")
        bases = _cyclic_cover_bases(model, layout, params)
    end

    working_ring = base_ring(precisionringpoly)
    offsets = cumsum(vcat(0, [length(part.columns) for part in bases]))
    dimension = last(offsets)
    iszero(dimension) && return zero_matrix(working_ring, 0, 0)
    f_lifted = liftCoefficients(working_ring, precisionringpoly, model)
    targets = [_frobenius_target_character(part.quotient, p) for part in layout]
    blocks = map(eachindex(layout)) do j
        isempty(bases[j].columns) && return nothing
        source = CyclicCover(model, layout[j].quotient)
        target = targets[j]
        target_layout = layout[target]
        target_fe = CyclicCover(model, target_layout.quotient)
        target_setup = reduction_setup(
            target_fe,
            setup.S,
            setup.policy;
            use_threads = setup.use_threads,
            always_use_bigints = setup.always_use_bigints,
            fastevaluation = setup.fastevaluation,
        )
        columns = [
            Any[liftCoefficients(working_ring, precisionringpoly, b[1]), b[2], b[3]]
            for b in bases[j].columns
        ]
        terms = applyFrobeniusToBasis(columns, source, N_m, p, params)
        reduced = _reduce_frobenius_transform(
            terms,
            N_m,
            f_lifted,
            target_fe,
            inverses[target],
            p,
            params,
            target_layout.cache,
            nothing,
            target_setup,
        )
        return compute_frobenius_matrix(
            target_fe,
            p,
            N_m,
            reduced,
            columns,
            bases[target].basis,
            M,
            params,
            target_layout.cache;
            source,
        )
    end

    output_modulus = maximum(modulus(base_ring(block)) for block in blocks if block !== nothing)
    output_ring, = residue_ring(ZZ, output_modulus)
    FM = zero_matrix(output_ring, dimension, dimension)
    for (j, block) in enumerate(blocks)
        block === nothing && continue
        row_offset, column_offset = offsets[targets[j]], offsets[j]
        for col = 1:ncols(block), row = 1:nrows(block)
            FM[row_offset+row, column_offset+col] = output_ring(lift(ZZ, block[row, col]))
        end
    end
    return FM
end

function _prepare_frobenius_projection(
    fe::ZetaFrontend,
    N_m,
    Reductions,
    Basis,
    basis_by_order,
    M,
    params,
    cache,
)
    source_order = 0
    highest_lower_order = 0
    source_count = 0
    for i in eachindex(Reductions)
        iszero(N_m[Basis[i][2]]) && continue
        for (numerator, order) in Reductions[i]
            iszero(numerator) && continue
            if order > source_order
                highest_lower_order = source_order
                source_order = Int(order)
                source_count = 1
            elseif order == source_order
                source_count += 1
            elseif highest_lower_order < order < source_order
                highest_lower_order = Int(order)
            end
        end
    end
    iszero(source_order) && return nothing
    terminal_order = terminal_pole_order(cohomology_quotient(fe))
    terminal_only = source_order == terminal_order && iszero(highest_lower_order)
    direct_projection = params.dense_reduction !== nothing || !terminal_only
    max_cached_order =
        direct_projection && source_count > 1 ? source_order : highest_lower_order
    projection = _cohomology_projection_context(
        fe,
        basis_by_order,
        M,
        params,
        cache;
        max_cached_order,
    )
    reduction = if direct_projection
        nothing
    elseif 0 < params.verbose
        println("Computing T matrix...")
        @time _precomputed_dense_reduction(projection, source_order)
    else
        _precomputed_dense_reduction(projection, source_order)
    end
    (9 < params.verbose && reduction !== nothing) &&
        println("T matrix is $(reduction.matrix)")
    return (; projection, source_order, reduction)
end

function compute_frobenius_matrix(
    fe::ZetaFrontend,
    p,
    N_m,
    Reductions,
    Basis,
    basis_by_order,
    M,
    params,
    cache;
    source = fe,
)
    prepared = _prepare_frobenius_projection(
        fe,
        N_m,
        Reductions,
        Basis,
        basis_by_order,
        M,
        params,
        cache,
    )
    rows = sum(m -> length(basis_by_order[m]), pole_orders(cohomology_quotient(fe)))
    if prepared === nothing
        base_modulus = BigInt(p)^M
        scale_exponents = _frobenius_column_scale_exponents(source, p, N_m, Basis)
        output_ring = _frobenius_output_ring(p, base_modulus, maximum(scale_exponents))
        for i in eachindex(Reductions)
            iszero(N_m[Basis[i][2]]) && continue
            _frobenius_output_ring(p, base_modulus, scale_exponents[i])
        end
        return zero_matrix(output_ring, rows, length(Reductions))
    end
    (; projection, source_order, reduction) = prepared
    project(numerator, order) =
        reduction !== nothing && order == source_order ?
        _project_precomputed_numerator(reduction, numerator) :
        _project_single_numerator(projection, numerator, order)
    return _assemble_frobenius_matrix(
        source,
        p,
        N_m,
        Reductions,
        Basis,
        params,
        projection.ring,
        rows,
        project,
    )
end

function _assemble_frobenius_matrix(fe, p, N_m, Reductions, Basis, params, R, rows, project)
    (9 < params.verbose) && println("Terms after pole reduction: $Reductions")
    scale_exponents = _frobenius_column_scale_exponents(fe, p, N_m, Basis)
    output_ring = _frobenius_output_ring(p, modulus(R), maximum(scale_exponents))
    frob_mat = zero_matrix(output_ring, rows, length(Reductions))
    for i in eachindex(Reductions)
        e = Basis[i][2]
        N = N_m[e]
        N == 0 && continue

        scale = scale_exponents[i]
        column_ring = _frobenius_output_ring(p, modulus(R), scale)
        projected = nothing
        for (numerator, order) in Reductions[i]
            iszero(numerator) && continue
            contribution = project(numerator, order)
            projected = projected === nothing ? contribution : projected + contribution
        end
        projected === nothing && continue
        column = _rescale_frobenius_column(
            _frobenius_source(fe, Basis[i]),
            p,
            e,
            N,
            projected,
            column_ring;
            final_scale = scale,
        )
        for row = 1:rows
            frob_mat[row, i] = output_ring(lift(ZZ, column[row, 1]))
        end
    end

    return frob_mat
end

function compute_frobenius_matrix(
    fe::ZetaFrontend,
    p,
    N_m,
    Reductions,
    reduction::PrecomputedDenseReduction,
    Basis,
    params,
    cache,
)
    _check_projection_model(reduction, fe)
    _validate_projection_columns(reduction, nvars(parent(polynomial(fe))))
    function project(numerator, order)
        _check_projection_order(reduction, order)
        return _project_precomputed_numerator(reduction, numerator)
    end
    return _assemble_frobenius_matrix(
        fe,
        p,
        N_m,
        Reductions,
        Basis,
        params,
        _projection_ring(reduction),
        _projection_rows(reduction),
        project,
    )
end

function compute_frobenius_matrix(
    fe::ZetaFrontend,
    p,
    N_m,
    Reductions,
    T,
    Basis,
    params,
    cache,
)
    reduction = PrecomputedDenseReduction(
        T,
        terminal_pole_order(cohomology_quotient(fe)),
        fe,
        cache,
    )
    return compute_frobenius_matrix(fe, p, N_m, Reductions, reduction, Basis, params, cache)
end

#end
