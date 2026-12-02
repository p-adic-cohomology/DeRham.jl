"""
    AKRNaiveDenseReduction()

Experimental dense reduction that applies each AKR pole-reduction chain
independently.
"""
struct AKRNaiveDenseReduction <: AbstractDenseReduction end

"""
    AKRLevelByLevelDenseReduction()

Experimental dense reduction that combines terms at each pole order before
applying the next AKR reduction step.
"""
struct AKRLevelByLevelDenseReduction <: AbstractDenseReduction end

function _dense_reduction_strategy(method::Symbol)
    method === :akr_naive && return AKRNaiveDenseReduction()
    method === :akr_levelbylevel && return AKRLevelByLevelDenseReduction()
    throw(ArgumentError("unsupported dense reduction method $method"))
end

struct _AKRReductionMap{T<:Integer}
    cofactor_length::Int
    reduced_length::Int
    offsets::Vector{Int}
    positions::Vector{Int}
    factors::Vector{T}
    derivative_positions::Vector{Int}
    derivative_factors::Vector{T}
end

const _AKR_REDUCTION_MAP_CACHE_BYTES = 64 * 1024^2

struct _AKRModelInverse{F,N}
    polynomial::F
    prime::BigInt
    inverse::_SparseJacobianRightInverse{N}
end

struct _AKRPerPoleCache{T,F} <: AbstractVector{T}
    polynomial::F
    prime::BigInt
    S::Tuple{Vararg{Int}}
    termorder::Symbol
    inverses::Vector{T}
end

Base.size(cache::_AKRPerPoleCache) = size(cache.inverses)
Base.getindex(cache::_AKRPerPoleCache, i::Int) = cache.inverses[i]
Base.IndexStyle(::Type{<:_AKRPerPoleCache}) = IndexLinear()

mutable struct _AKRRelationTable{T<:Integer,N,F}
    const model::_AKRModelInverse{F,N}
    cutoff::Int
    modulus::BigInt
    relations::Dict{NTuple{N,Int},Vector{Tuple{Int,NTuple{N,Int},BigInt}}}
    reduction_maps::Dict{Tuple{Int,Symbol},_AKRReductionMap{T}}
    rejected_maps::Set{Tuple{Int,Symbol}}
    cached_map_bytes::Int
end

function _AKRRelationTable(model::_AKRModelInverse{F,N}, always_use_bigints) where {F,N}
    inverse = model.inverse
    T = always_use_bigints || inverse.modulus > typemax(UInt64) ? BigInt : UInt64
    return _AKRRelationTable{T,N,F}(
        model,
        inverse.cutoff,
        inverse.modulus,
        inverse.relations,
        Dict{Tuple{Int,Symbol},_AKRReductionMap{T}}(),
        Set{Tuple{Int,Symbol}}(),
        0,
    )
end

function _build_akr_relation_table(f, p, M; always_use_bigints = false)
    inverse = _build_sparse_jacobian_right_inverse(f, p, M)
    if inverse === nothing
        cutoff = nvars(parent(f)) * (total_degree(f) - 2) + 1
        throw(
            ArgumentError(
                "the Jacobian ideal does not reach every degree-$cutoff monomial; the input may be singular or $p may be bad",
            ),
        )
    end
    model = _AKRModelInverse(deepcopy(f), BigInt(p), inverse)
    return _AKRRelationTable(model, always_use_bigints)
end

function _check_akr_cache_model(model, prime, f, p)
    parent(model) === parent(f) && model == f ||
        throw(ArgumentError("AKR relations must match the defining model and working ring"))
    prime == p || throw(ArgumentError("AKR relations must match the characteristic"))
    return nothing
end

function _akr_cutoff_split(exponent, cutoff, ::Val{N}) where {N}
    left = cutoff
    h = ntuple(Val(N)) do i
        part = min(left, exponent[i])
        left -= part
        part
    end
    left == 0 || error("failed to split a monomial at the AKR Jacobian cutoff")
    shift = ntuple(i -> exponent[i] - h[i], Val(N))
    return h, shift
end

function _build_akr_reduction_map(
    table::_AKRRelationTable{T,N},
    m,
    f,
    termorder,
) where {T,N}
    ordering = _graded_monomial_order(termorder)
    d = total_degree(f)
    degree = d * m - N
    degree >= table.cutoff || error("AKR pole order is below the Jacobian cutoff")
    cofactor_degree = degree - d + 1
    source_length = binomial(degree + N - 1, N - 1)
    cofactor_length = binomial(cofactor_degree + N - 1, N - 1)
    offsets = Vector{Int}(undef, source_length + 1)
    positions = Int[]
    factors = T[]
    exponent = Vector{Int}(undef, N)

    for j = 1:source_length
        _graded_exponent_at!(exponent, degree, j, ordering)
        offsets[j] = length(positions) + 1
        h, shift = _akr_cutoff_split(exponent, table.cutoff, Val(N))
        for (i, cofactor, factor) in table.relations[h]
            shifted = ntuple(l -> shift[l] + cofactor[l], Val(N))
            index = _graded_monomial_index(shifted, cofactor_degree, ordering)
            push!(positions, (i - 1) * cofactor_length + index)
            push!(factors, convert(T, factor))
        end
    end
    offsets[end] = length(positions) + 1

    derivative_positions = Int[]
    derivative_factors = T[]
    reduced_length = 0
    if T === UInt64
        reduced_degree = cofactor_degree - 1
        reduced_length = binomial(reduced_degree + N - 1, N - 1)
        derivative_positions = zeros(Int, N * cofactor_length)
        derivative_factors = zeros(T, N * cofactor_length)
        for j = 1:cofactor_length
            _graded_exponent_at!(exponent, cofactor_degree, j, ordering)
            for i = 1:N
                exponent[i] == 0 && continue
                reduced_exponent = ntuple(l -> exponent[l] - (l == i), Val(N))
                position = (i - 1) * cofactor_length + j
                derivative_positions[position] =
                    _graded_monomial_index(reduced_exponent, reduced_degree, ordering)
                derivative_factors[position] = T(exponent[i])
            end
        end
    end

    return _AKRReductionMap{T}(
        cofactor_length,
        reduced_length,
        offsets,
        positions,
        factors,
        derivative_positions,
        derivative_factors,
    )
end

"""
Compute the payload size of a pole-order map within the available bytes.
The greedy cutoff split fixes every exponent before the last nonzero
coordinate of the cutoff monomial. Additional degree can go in that
coordinate or later.
"""
function _akr_reduction_map_bytes(
    table::_AKRRelationTable{T,N},
    degree,
    d,
    available,
) where {T,N}
    source_length = binomial(degree + N - 1, N - 1)
    source_length < div(available, sizeof(Int)) || return nothing
    bytes = (source_length + 1) * sizeof(Int)
    if T === UInt64
        cofactor_length = binomial(degree - d + N, N - 1)
        bytes_per_monomial = N * (sizeof(Int) + sizeof(T))
        cofactor_length <= div(available - bytes, bytes_per_monomial) || return nothing
        bytes += cofactor_length * bytes_per_monomial
    end

    bytes_per_entry = sizeof(Int) + Base.elsize(Vector{T})
    for (h, relation) in table.relations
        isempty(relation) && continue
        trailing = N - something(findlast(!iszero, h), 1)
        extensions = binomial(degree - table.cutoff + trailing, trailing)
        entry_count = length(relation)
        extensions <= div(div(available - bytes, bytes_per_entry), entry_count) ||
            return nothing
        bytes += extensions * entry_count * bytes_per_entry
    end
    return bytes
end

"""
Reuse pole-order maps whose combined array payload fits the cache budget.
Remember maps that exceed the remaining budget, which decreases as maps are added.
BigInt factors share the lifted coefficients in the cutoff relation table.
"""
function _akr_reduction_map(table::_AKRRelationTable{T,N}, m, f, termorder) where {T,N}
    key = (m, termorder)
    cached = get(table.reduction_maps, key, nothing)
    cached === nothing || return cached
    key in table.rejected_maps && return nothing

    d = total_degree(f)
    degree = d * m - N
    degree >= table.cutoff || error("AKR pole order is below the Jacobian cutoff")
    available = _AKR_REDUCTION_MAP_CACHE_BYTES - table.cached_map_bytes
    map_bytes = _akr_reduction_map_bytes(table, degree, d, available)
    if map_bytes === nothing
        push!(table.rejected_maps, key)
        return nothing
    end
    reduction_map = _build_akr_reduction_map(table, m, f, termorder)
    table.reduction_maps[key] = reduction_map
    table.cached_map_bytes += map_bytes
    return reduction_map
end

_akr_residue_uint64(value::UInt64) = value
_akr_residue_uint64(value) = UInt64(lift(ZZ, value))

_akr_residue(value, ::Type{UInt64}) = _akr_residue_uint64(value)
_akr_residue(value, ::Type{BigInt}) = BigInt(lift(ZZ, value))

function _akr_initial_residues(g)
    residues = zeros(UInt64, length(g))
    for i in eachindex(g)
        coefficient = g[i]
        iszero(coefficient) && continue
        residues[i] = _akr_residue_uint64(coefficient)
    end
    return residues
end

_akr_add_product(a::UInt64, b::UInt64, c::UInt64, modulus::UInt64) =
    UInt64(rem(UInt128(a) + UInt128(b) * UInt128(c), UInt128(modulus)))
_akr_add_product(a::BigInt, b::BigInt, c::BigInt, modulus::BigInt) = mod(a + b * c, modulus)

_akr_scale_factor(factor, power, modulus::UInt64) =
    UInt64(rem(UInt128(UInt64(factor)) * UInt128(power), UInt128(modulus)))
_akr_scale_factor(factor, power, ::BigInt) = factor * power

function _akr_apply_uncached(g, m, f, table::_AKRRelationTable{T,N}, termorder) where {T,N}
    ordering = _graded_monomial_order(termorder)
    d = total_degree(f)
    degree = d * m - N
    output_degree = degree - d
    result = zeros(T, binomial(output_degree + N - 1, N - 1))
    modulus = convert(T, table.modulus)
    exponent = Vector{Int}(undef, N)

    for j in eachindex(g)
        iszero(g[j]) && continue
        coefficient = _akr_residue(g[j], T)
        _graded_exponent_at!(exponent, degree, j, ordering)
        h, shift = _akr_cutoff_split(exponent, table.cutoff, Val(N))
        for (i, cofactor, factor) in table.relations[h]
            shifted = ntuple(k -> shift[k] + cofactor[k], Val(N))
            power = shifted[i]
            power == 0 && continue
            target = ntuple(k -> shifted[k] - (k == i), Val(N))
            position = _graded_monomial_index(target, output_degree, ordering)
            scaled_factor = _akr_scale_factor(factor, power, modulus)
            result[position] =
                _akr_add_product(result[position], coefficient, scaled_factor, modulus)
        end
    end
    return result
end

function _akr_cofactor_residues(g, reduction_map::_AKRReductionMap{UInt64}, modulus::UInt64)
    accumulators = zeros(UInt64, length(reduction_map.derivative_positions))
    for j in eachindex(g)
        value = g[j]
        iszero(value) && continue
        coefficient = _akr_residue_uint64(value)
        for k = reduction_map.offsets[j]:(reduction_map.offsets[j+1]-1)
            position = reduction_map.positions[k]
            accumulators[position] = _akr_add_product(
                accumulators[position],
                coefficient,
                reduction_map.factors[k],
                modulus,
            )
        end
    end
    return accumulators
end

function _akr_residues_to_ring(values, f)
    R = coefficient_ring(parent(f))
    result = fill(R(0), length(values))
    for i in eachindex(values)
        result[i] = R(values[i])
    end
    return result
end

function _akr_derivative_residues(
    cofactor_vector,
    reduction_map::_AKRReductionMap{UInt64},
    modulus::UInt64,
)
    reduced = zeros(UInt64, reduction_map.reduced_length)
    for i in eachindex(cofactor_vector)
        position = reduction_map.derivative_positions[i]
        position == 0 && continue
        coefficient = cofactor_vector[i]
        coefficient == 0 && continue
        reduced[position] = _akr_add_product(
            reduced[position],
            coefficient,
            reduction_map.derivative_factors[i],
            modulus,
        )
    end
    return reduced
end

function _akr_has_at_most_one_term(g)
    first_nonzero = findfirst(!iszero, g)
    return first_nonzero === nothing || findnext(!iszero, g, first_nonzero + 1) === nothing
end

function _akr_reduce_level_residues(
    g,
    m,
    f,
    table::_AKRRelationTable{UInt64},
    termorder,
    modulus,
)
    if _akr_has_at_most_one_term(g)
        return _akr_apply_uncached(g, m, f, table, termorder)
    end
    reduction_map = _akr_reduction_map(table, m, f, termorder)
    reduction_map === nothing && return _akr_apply_uncached(g, m, f, table, termorder)
    cofactors = _akr_cofactor_residues(g, reduction_map, modulus)
    return _akr_derivative_residues(cofactors, reduction_map, modulus)
end

function _akr_cofactor_vector(
    g,
    f,
    table::_AKRRelationTable{BigInt,N},
    reduction_map,
) where {N}
    R = coefficient_ring(parent(f))
    cofactor_vector = fill(R(0), N * reduction_map.cofactor_length)

    for j = 1:(length(reduction_map.offsets)-1)
        iszero(g[j]) && continue
        for k = reduction_map.offsets[j]:(reduction_map.offsets[j+1]-1)
            position = reduction_map.positions[k]
            cofactor_vector[position] += g[j] * R(reduction_map.factors[k])
        end
    end
    return cofactor_vector
end

_akr_cofactor_vector(g, m, f, picache::AbstractVector, params) = picache[m] * g

function _akr_pseudoinverse_derivative(gtemp, m, f, S, params)
    n = nvars(parent(f)) - 1
    d = total_degree(f)
    PR = parent(f)
    R = coefficient_ring(parent(f))
    l = d * m - n - 1
    blocks = _controlled_cofactor_blocks(n, d, l, S)
    last(last(blocks).columns) == length(gtemp) ||
        error("AKR cofactor blocks have the wrong length")
    vars = gens(PR)
    reduced = PR()

    for block in blocks
        component = vector_to_polynomial(
            gtemp[block.columns],
            n,
            block.degree,
            PR,
            params.termorder,
        )
        if !block.selected
            component = vars[block.variable] * component
        end
        reduced += derivative(component, block.variable)
    end

    reduced_vector = polynomial_to_vector(reduced, n + 1, params.termorder)
    if size(reduced_vector)[1] == 0
        reduced_vector = fill(R(0), binomial(d * (m - 1) - 1, n))
    end
    return reduced_vector
end

function _reducechain_akr_naive(
    g,
    m,
    f,
    p,
    picache,
    S,
    params;
    target_order = nvars(parent(f)) - 1,
)
    if picache isa _AKRRelationTable{UInt64}
        current = _akr_initial_residues(g)
        modulus = UInt64(picache.modulus)
        while m > target_order
            current = _akr_reduce_level_residues(
                current,
                m,
                f,
                picache,
                params.termorder,
                modulus,
            )
            m -= 1
        end
        return _akr_residues_to_ring(current, f)
    end

    while m > target_order
        g = _reduce_akr_level(g, m, f, picache, params, S)
        m = m - 1
    end

    return g
end

function _add_akr_numerator!(numerators, order, numerator)
    iszero(numerator) && return nothing
    order = Int(order)
    numerators[order] =
        haskey(numerators, order) ? numerators[order] + numerator : numerator
    return nothing
end

function _ordered_akr_terms(numerators, PR, target_order)
    isempty(numerators) && return [[PR(), target_order]]
    return [[numerators[order], order] for order in sort!(collect(keys(numerators)))]
end

function _reducepoly_akr_naive(pol, S, f, p, picache, params; target_order = nothing)
    n = nvars(parent(f)) - 1
    d = total_degree(f)
    PR = parent(f)
    target_order === nothing && (target_order = n)
    target_order >= n ||
        throw(ArgumentError("target order is below the terminal pole order"))
    result_by_order = Dict{Int,typeof(f)}()
    reduced_coefficients = nothing

    for (numerator, order) in pol
        if order <= target_order
            _add_akr_numerator!(result_by_order, order, numerator)
            continue
        end
        for monomial in Oscar.terms(numerator)
            g = polynomial_to_vector(monomial, n + 1, params.termorder)
            reduced = _reducechain_akr_naive(
                g,
                Int(order),
                f,
                p,
                picache,
                S,
                params;
                target_order = target_order,
            )
            if reduced_coefficients === nothing
                reduced_coefficients = reduced
            else
                for i in eachindex(reduced)
                    iszero(reduced[i]) && continue
                    reduced_coefficients[i] += reduced[i]
                end
            end
        end
    end

    if reduced_coefficients !== nothing
        reduced_poly = vector_to_polynomial(
            reduced_coefficients,
            n,
            d * target_order - n - 1,
            PR,
            params.termorder,
        )
        _add_akr_numerator!(result_by_order, target_order, reduced_poly)
    end
    return _ordered_akr_terms(result_by_order, PR, target_order)
end

_akr_cutoff_eligible(n, d, S, p) = length(S) == n + 1 && all(in(S), 0:n) && mod(d, p) != 0

function _find_reduction_model(
    ::Union{Val{:akr},Val{:akr_naive},Val{:akr_levelbylevel}},
    f,
    P,
    p,
    M,
    S,
    params,
    changef,
    cache,
    precision_poly,
)
    if !_akr_cutoff_eligible(P.n, P.d, S, p)
        return _find_reduction_model(
            Val(:controlled),
            f,
            P,
            p,
            M,
            S,
            params,
            changef,
            cache,
            precision_poly,
        )
    end
    lifted = liftCoefficients(base_ring(precision_poly), precision_poly, f)
    right_inverse = _build_sparse_jacobian_right_inverse(lifted, p, M)
    if right_inverse === nothing
        changef && return false, false, nothing
        throw(ArgumentError("f is not smooth"))
    end
    model_inverse = _AKRModelInverse(deepcopy(lifted), BigInt(p), right_inverse)
    return false, f, (; lifted, right_inverse = model_inverse)
end

function _find_reduction_model(
    ::Val{:dense_handoff},
    f,
    P,
    p,
    M,
    S,
    params,
    changef,
    cache,
    precision_poly,
)
    dense_S = 0:P.n
    if _akr_cutoff_eligible(P.n, P.d, dense_S, p)
        return _find_reduction_model(
            Val(params.dense_reduction),
            f,
            P,
            p,
            M,
            dense_S,
            params,
            changef,
            cache,
            precision_poly,
        )
    end

    partials = [derivative(f, i) for i = 1:(P.n+1)]
    needs_reduction = params.handoff_pole_order != terminal_pole_order(P)
    full_rank = needs_reduction && Oscar.dim(Oscar.ideal(parent(f), partials)) == 0
    if !full_rank
        if Oscar.dim(Oscar.ideal(parent(f), [f; partials])) != 0
            changef && return false, false, nothing
            throw(ArgumentError("f is not smooth"))
        end
        needs_reduction && throw(
            ArgumentError("dense handoff requires a full-rank Jacobian reduction map"),
        )
    end
    return false, f, (; lifted = nothing, right_inverse = nothing)
end

function _build_akr_picache(
    highm,
    n,
    d,
    S,
    f,
    inverse::_AKRModelInverse,
    cache,
    params,
    p;
    target_order = n,
)
    target_order >= n ||
        throw(ArgumentError("target order is below the terminal pole order"))
    highm <= target_order && return nothing
    _check_akr_cache_model(inverse.polynomial, inverse.prime, f, p)
    _akr_cutoff_eligible(n, d, S, p) ||
        throw(ArgumentError("AKR cutoff relations require all projective variables"))
    return _AKRRelationTable(inverse, params.always_use_bigints)
end

function _build_akr_picache(
    highm,
    n,
    d,
    S,
    f,
    pseudoInverseMat,
    cache,
    params,
    p;
    target_order = n,
)
    target_order >= n ||
        throw(ArgumentError("target order is below the terminal pole order"))
    highm <= target_order && return nothing
    M = factor(modulus(base_ring(parent(f))))[p]
    if _akr_cutoff_eligible(n, d, S, p)
        return _build_akr_relation_table(
            f,
            p,
            M;
            always_use_bigints = params.always_use_bigints,
        )
    end
    cache.termorder == params.termorder && !cache.vars_reversed ||
        throw(ArgumentError("AKR exponent cache must match the reduction term order"))
    R = base_ring(parent(f))
    matrix_type =
        pseudoInverseMat === nothing ? Oscar.dense_matrix_type(R) : typeof(pseudoInverseMat)
    picache = Vector{matrix_type}(undef, highm)
    pseudoInverseMat === nothing || (picache[n] = pseudoInverseMat)
    for i = max(n+1, target_order+1):highm
        l = d*i - n - 1
        generate_degree_forward(cache, l)
        generate_degree_forward(cache, l-(d-1))
        generate_degree_forward(cache, l-d)
        pi_new = pseudo_inverse_controlled_lifted(f, S, l, M, params, cache)
        MS = matrix_space(R, nrows(pi_new), ncols(pi_new))
        pseudo_inverse_mat = MS()
        for i = 1:nrows(pi_new)
            for j = 1:ncols(pi_new)
                pseudo_inverse_mat[i, j] = ZZ(pi_new[i, j])
            end
        end
        picache[i] = pseudo_inverse_mat
    end
    return _AKRPerPoleCache(
        deepcopy(f),
        BigInt(p),
        Tuple(Int.(S)),
        params.termorder,
        picache,
    )
end

function _prepare_akr_reduction_context(
    highm,
    target_order,
    terminal_order,
    S,
    f,
    inverse,
    p,
    cache,
    params,
)
    picache = _build_akr_picache(
        highm,
        terminal_order,
        total_degree(f),
        S,
        f,
        inverse,
        cache,
        params,
        p;
        target_order,
    )
    return (; S, f, p, picache, params, terminal_order)
end

function _highest_akr_pole_order(FT, target_order; nonzero_only = false)
    orders = (
        Int(order) for column in FT for
        (numerator, order) in column if !nonzero_only || !iszero(numerator)
    )
    return maximum(orders; init = target_order)
end

function _prepare_dense_handoff_context(
    ::Union{AKRNaiveDenseReduction,AKRLevelByLevelDenseReduction},
    reductions,
    handoff_order,
    f,
    P,
    right_inverse,
    p,
    cache,
    params,
)
    terminal_order = terminal_pole_order(P)
    highest_order = _highest_akr_pole_order(reductions, terminal_order; nonzero_only = true)
    dense_inverse = right_inverse isa _AKRModelInverse ? right_inverse : nothing
    return _prepare_akr_reduction_context(
        min(highest_order, handoff_order),
        terminal_order,
        terminal_order,
        0:P.n,
        f,
        dense_inverse,
        p,
        cache,
        params,
    )
end

function _reducetransform_akr(
    reduction,
    FT,
    S,
    f,
    pseudoInverseMat,
    p,
    cache,
    params;
    target_order = nvars(parent(f)) - 1,
)
    n = nvars(parent(f)) - 1
    source_order = _highest_akr_pole_order(FT, target_order)
    cache_order = _highest_akr_pole_order(FT, target_order; nonzero_only = true)
    if 0 < params.verbose
        println("Building AKR relation table/cache")
        @time context = _prepare_akr_reduction_context(
            cache_order,
            target_order,
            n,
            S,
            f,
            pseudoInverseMat,
            p,
            cache,
            params,
        )
    else
        context = _prepare_akr_reduction_context(
            cache_order,
            target_order,
            n,
            S,
            f,
            pseudoInverseMat,
            p,
            cache,
            params,
        )
    end

    result = similar(FT)
    reduction_loop_start = time_ns()
    for i = 1:length(FT)
        pol = FT[i]
        if 0 < params.verbose
            println("Reducing vector $i")
            @time reduced =
                dense_reduce(reduction, pol, source_order, target_order, context)
        else
            reduced = dense_reduce(reduction, pol, source_order, target_order, context)
        end
        result[i] = reduced
    end
    0 < params.verbose &&
        println("AKR reduction loop: ", (time_ns() - reduction_loop_start) / 1e9, " s")

    return result
end

"""
    _reduce_akr_level(g, m, f, picache, params, S = 0:(nvars(parent(f)) - 1))

Apply one AKR reduction step to the combined coefficient vector at pole order
`m`, returning the coefficient vector for pole order `m - 1`.
The pseudo-inverse path uses `S` to recover the cofactor blocks. Pass the same
zero-based selection that built the inverse when it uses a proper subset.
"""
function _reduce_akr_level(g, m, f, picache, params, S = 0:(nvars(parent(f))-1))
    if picache isa _AKRRelationTable{UInt64}
        modulus = UInt64(picache.modulus)
        residues = _akr_initial_residues(g)
        reduced =
            _akr_reduce_level_residues(residues, m, f, picache, params.termorder, modulus)
        return _akr_residues_to_ring(reduced, f)
    end

    gtemp = if picache isa _AKRRelationTable{BigInt}
        reduction_map =
            _akr_has_at_most_one_term(g) ? nothing :
            _akr_reduction_map(picache, m, f, params.termorder)
        if reduction_map === nothing
            reduced = _akr_apply_uncached(g, m, f, picache, params.termorder)
            return _akr_residues_to_ring(reduced, f)
        end
        _akr_cofactor_vector(g, f, picache, reduction_map)
    else
        _akr_cofactor_vector(g, m, f, picache, params)
    end
    return _akr_pseudoinverse_derivative(gtemp, m, f, S, params)
end

_akr_add_residues(a::UInt64, b::UInt64, modulus::UInt64) =
    UInt64(rem(UInt128(a) + UInt128(b), UInt128(modulus)))
_akr_add_residues(a::BigInt, b::BigInt, modulus::BigInt) = mod(a + b, modulus)

function _akr_store_residue!(level, exponent, residue)
    if iszero(residue)
        delete!(level, exponent)
    else
        level[exponent] = residue
    end
    return nothing
end

function _akr_add_numerator!(
    level::Dict{NTuple{N,Int},T},
    numerator,
    modulus::T,
) where {N,T}
    exponents = Vector{Int}(undef, N)
    zero_residue = zero(T)
    for j = 1:length(numerator)
        residue = _akr_residue(coeff(numerator, j), T)
        iszero(residue) && continue
        exponent_vector!(exponents, numerator, j)
        exponent = ntuple(i -> exponents[i], Val(N))
        value = _akr_add_residues(get(level, exponent, zero_residue), residue, modulus)
        _akr_store_residue!(level, exponent, value)
    end
    return nothing
end

"""
Accumulate the derivatives of shifted Jacobian cofactors in a monomial dictionary,
scaled by the source coefficient in the working residue ring.
"""
function _accumulate_shifted_jacobian_derivatives!(
    lower::Dict{NTuple{N,Int},T},
    coefficient::T,
    shift::NTuple{N,Int},
    cofactors,
    modulus::T,
) where {N,T}
    zero_residue = zero(T)
    for (i, cofactor, factor) in cofactors
        power = shift[i] + cofactor[i]
        iszero(power) && continue
        target = ntuple(j -> shift[j] + cofactor[j] - (j == i), Val(N))
        scaled_factor = _akr_scale_factor(factor, power, modulus)
        value = _akr_add_product(
            get(lower, target, zero_residue),
            coefficient,
            scaled_factor,
            modulus,
        )
        _akr_store_residue!(lower, target, value)
    end
    return nothing
end

function _akr_sparse_polynomial(level, PR)
    builder = MPolyBuildCtx(PR)
    R = coefficient_ring(PR)
    for (exponent, residue) in level
        push_term!(builder, R(residue), collect(exponent))
    end
    return finish(builder)
end

"""
Reduce the support at each pole order with the lifted cutoff relations. A
derivative can populate a pole order absent from the input. The target
dictionary includes any input terms already at that pole.
"""
function _reducepoly_akr_levelbylevel(
    pol,
    S,
    f,
    p,
    table::_AKRRelationTable{T,N},
    params;
    target_order = N - 1,
) where {T,N}
    target_order >= N - 1 ||
        throw(ArgumentError("target order is below the terminal pole order"))
    modulus = convert(T, table.modulus)
    layers = Dict{Int,Dict{NTuple{N,Int},T}}()
    result_by_order = Dict{Int,typeof(f)}()
    for (numerator, m) in pol
        iszero(numerator) && continue
        if m < target_order
            _add_akr_numerator!(result_by_order, m, numerator)
        else
            level = get!(Dict{NTuple{N,Int},T}, layers, Int(m))
            _akr_add_numerator!(level, numerator, modulus)
        end
    end

    highm = maximum(keys(layers); init = target_order)
    for lower_order = (highm-1):-1:target_order
        level = pop!(layers, lower_order + 1, nothing)
        level === nothing && continue
        isempty(level) && continue
        lower = get!(Dict{NTuple{N,Int},T}, layers, lower_order)
        for (exponent, coefficient) in level
            h, shift = _akr_cutoff_split(exponent, table.cutoff, Val(N))
            _accumulate_shifted_jacobian_derivatives!(
                lower,
                coefficient,
                shift,
                table.relations[h],
                modulus,
            )
        end
    end

    PR = parent(f)
    target = get(layers, target_order, nothing)
    if target !== nothing && !isempty(target)
        result_by_order[target_order] = _akr_sparse_polynomial(target, PR)
    end
    return _ordered_akr_terms(result_by_order, PR, target_order)
end

"""
    _reducepoly_akr_levelbylevel(pol, S, f, p, picache, params; target_order=nothing)

Collect numerators by pole order. Reduce each order above the target together,
and preserve the orders at or below the target in the result.
"""
function _reducepoly_akr_levelbylevel(pol, S, f, p, picache, params; target_order = nothing)
    n = nvars(parent(f)) - 1
    d = total_degree(f)
    PR = parent(f)
    R = coefficient_ring(PR)
    target_order === nothing && (target_order = n)
    target_order >= n ||
        throw(ArgumentError("target order is below the terminal pole order"))
    input_by_order = Dict{Int,typeof(f)}()
    result_by_order = Dict{Int,typeof(f)}()
    for (numerator, order) in pol
        numerators = order <= target_order ? result_by_order : input_by_order
        _add_akr_numerator!(numerators, order, numerator)
    end

    isempty(input_by_order) && return _ordered_akr_terms(result_by_order, PR, target_order)
    highm = maximum(keys(input_by_order))
    degree = d * highm - n - 1

    g = fill(R(0), binomial(degree + n, n))
    for m = highm:-1:(target_order+1)
        if haskey(input_by_order, m) && !iszero(input_by_order[m])
            g .+= polynomial_to_vector(input_by_order[m], n + 1, params.termorder)
        end
        g = _reduce_akr_level(g, m, f, picache, params, S)
    end

    result = vector_to_polynomial(g, n, d * target_order - n - 1, PR, params.termorder)
    _add_akr_numerator!(result_by_order, target_order, result)
    return _ordered_akr_terms(result_by_order, PR, target_order)
end

function _validate_akr_cache(picache::_AKRRelationTable, context, P)
    model = picache.model
    _check_akr_cache_model(model.polynomial, model.prime, context.f, context.p)
    picache.modulus == BigInt(modulus(base_ring(parent(context.f)))) ||
        throw(ArgumentError("AKR relations must match the working modulus"))
    _akr_cutoff_eligible(P.n, P.d, context.S, context.p) ||
        throw(ArgumentError("AKR cutoff relations require all projective variables"))
    return nothing
end

function _validate_akr_cache(picache::_AKRPerPoleCache, context, P)
    _check_akr_cache_model(picache.polynomial, picache.prime, context.f, context.p)
    _validate_controlled_selection(P.n, context.S)
    issetequal(picache.S, context.S) ||
        throw(ArgumentError("AKR relations must match the selected variables"))
    picache.termorder == context.params.termorder ||
        throw(ArgumentError("AKR relations must match the term order"))
    return nothing
end

_validate_akr_cache(::Nothing, context, P) = nothing
_validate_akr_cache(picache, context, P) =
    throw(ArgumentError("AKR needs a relation cache prepared for the working model"))

_require_akr_cache_orders(::_AKRRelationTable, orders) = nothing
_require_akr_cache_orders(::Nothing, orders) =
    throw(ArgumentError("AKR relation cache is missing pole order $(first(orders))"))

function _require_akr_cache_orders(picache::_AKRPerPoleCache, orders)
    for order in orders
        isassigned(picache.inverses, order) ||
            throw(ArgumentError("AKR relation cache is missing pole order $order"))
    end
    return nothing
end

function _validated_akr_terms(pol, m_src, m_tgt, context)
    m_tgt >= context.terminal_order ||
        throw(ArgumentError("target order is below the terminal pole order"))
    m_src >= m_tgt || throw(ArgumentError("source order must be at least the target order"))
    PR = parent(context.f)
    P = HypersurfaceQuotient(nvars(PR) - 1, total_degree(context.f))
    _validate_akr_cache(context.picache, context, P)
    return (_validate_akr_term(term, m_src, m_tgt, PR, P, context.picache) for term in pol)
end

function _validate_akr_term((numerator, pole_order), m_src, m_tgt, PR, P, picache)
    numerator isa MPolyRingElem && parent(numerator) === PR ||
        throw(ArgumentError("AKR input numerators must use the working polynomial ring"))
    order = Int(pole_order)
    order <= m_src ||
        throw(ArgumentError("input contains a term above the source pole order"))
    _validate_dense_numerator_degree(numerator, numerator_degree(P, widen(order)))
    if order > m_tgt && !iszero(numerator)
        _require_akr_cache_orders(picache, (Int(m_tgt)+1):order)
    end
    return numerator, order
end

function dense_reduce(
    reduction::AKRNaiveDenseReduction,
    pol,
    m_src::Integer,
    m_tgt::Integer,
    context::NamedTuple,
)
    return _reducepoly_akr_naive(
        _validated_akr_terms(pol, m_src, m_tgt, context),
        context.S,
        context.f,
        context.p,
        context.picache,
        context.params;
        target_order = Int(m_tgt),
    )
end

function dense_reduce(
    reduction::AKRLevelByLevelDenseReduction,
    pol,
    m_src::Integer,
    m_tgt::Integer,
    context::NamedTuple,
)
    return _reducepoly_akr_levelbylevel(
        _validated_akr_terms(pol, m_src, m_tgt, context),
        context.S,
        context.f,
        context.p,
        context.picache,
        context.params;
        target_order = Int(m_tgt),
    )
end
