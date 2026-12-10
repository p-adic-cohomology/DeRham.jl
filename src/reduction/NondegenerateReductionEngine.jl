"""
A CPU reduction engine whose flat chain coordinates lie in Ψ₀ ⊕ ⋯ ⊕ Ψₙ.
A key `(u, m)` has `|u| = d*m - n - 1`, so a block Ψᵢ represents
`(m+i-1)! * x^u * aᵢ * Ω/f^(m+i)`.

Symbolic coefficients are built once per direction. Chunks with the same
destination exponent and direction also reuse the specialized recurrence
coefficients across Frobenius columns.
"""
mutable struct NondegenerateReductionEngine{F,M,D,V,C,B} <: AbstractReductionEngine
    polynomial::F
    maps::M
    directions::D
    geometry::ReductionEngineGeometry
    fastevaluation::Bool
    recurrences::C
    direction_maps::B
    live::Dict{Int,MatrixReductionChainState{V}}
    next_identifier::Int
end

const _NONDEGENERATE_RECURRENCE_CACHE_BYTES = 16 * 1024^2

"""
Size the cache by the estimated storage of its dense coefficient matrices.
Large FLINT residues can occupy an extra GMP header and limbs per entry.
A recurrence larger than the budget is constructed on demand.
"""
function _nondegenerate_recurrence_cache(maps, ::Val{N}) where {N}
    decomposition = first(maps.pieces).decomposition
    M = typeof(decomposition)
    dimension = sum(length, maps.blocks)
    word_bits = 8 * sizeof(UInt)
    modulus_bits = ndigits(BigInt(modulus(base_ring(decomposition))); base = 2)
    words_per_entry = if M === ZZModMatrix && modulus_bits > word_bits - 2
        4 + cld(modulus_bits, word_bits)
    else
        1
    end
    coefficient_bytes = (N + 1) * dimension^2 * words_per_entry * sizeof(UInt)
    return LRU{Tuple{NTuple{N,Int},NTuple{N,Int}},PolynomialMatrixRecurrence{M}}(
        maxsize = _NONDEGENERATE_RECURRENCE_CACHE_BYTES ÷ coefficient_bytes,
    )
end

function _nondegenerate_direction_cache(maps, ::Val{N}) where {N}
    M = typeof(first(maps.pieces).decomposition)
    return Dict{NTuple{N,Int},NondegenerateDirection{N,M}}()
end

function NondegenerateReductionEngine(f, maps, directions, fastevaluation = true)
    (; n, d) = maps.quotient
    geometry = ReductionEngineGeometry(0, cld(n+1, d))
    scalar = typeof(data(zero(base_ring(parent(f)))))
    live = Dict{Int,MatrixReductionChainState{Vector{scalar}}}()
    return NondegenerateReductionEngine(
        f,
        maps,
        directions,
        geometry,
        fastevaluation,
        _nondegenerate_recurrence_cache(maps, Val(n + 1)),
        _nondegenerate_direction_cache(maps, Val(n + 1)),
        live,
        1,
    )
end

reduction_engine_geometry(engine::NondegenerateReductionEngine) = engine.geometry

function _nondegenerate_chain_state(engine::NondegenerateReductionEngine, chain)
    state = get(engine.live, chain.identifier, nothing)
    state === nothing && throw(ArgumentError("the chain is not live in this engine"))
    state.key == chain.key || throw(ArgumentError("the chain handle is stale"))
    return state
end

function reduction_chain_key(
    engine::NondegenerateReductionEngine,
    chain::ReductionChainHandle,
)
    return _nondegenerate_chain_state(engine, chain).key
end

function _nondegenerate_input_keys(
    engine::NondegenerateReductionEngine{F},
    column,
) where {F}
    P = engine.maps.quotient
    terminal = engine.geometry.terminal_order
    terms_by_key = Dict{ReductionChainKey,Vector{Tuple{F,Int}}}()
    for (numerator, pole) in column
        order = Int(pole)
        level = min(P.n, order - terminal)
        for monomial in terms(numerator)
            level >= 0 ||
                throw(ArgumentError("a term is below the nondegenerate terminal pole"))
            u = tweak(exponent_vector(monomial, 1), P.d * level)
            key = ReductionChainKey(u, order - level)
            push!(get!(terms_by_key, key, Tuple{F,Int}[]), (monomial, order))
        end
    end

    keys_by_order = Dict{Int,Vector{NamedTuple}}()
    for key in sort!(collect(keys(terms_by_key)); by = key -> (-key.order, key.u))
        input = (; key = (key.u, key.order), terms = terms_by_key[key])
        push!(get!(keys_by_order, key.order, NamedTuple[]), input)
    end
    return sort!(collect(keys_by_order); by = first, rev = true)
end

function materialize(
    engine::NondegenerateReductionEngine,
    key::ReductionChainKey,
    input = nothing,
)
    key.order >= engine.geometry.terminal_order ||
        throw(ArgumentError("cannot materialize a chain below the terminal order"))
    (; maps) = engine
    P = maps.quotient
    length(key.u) == P.n + 1 &&
    all(>=(0), key.u) &&
    sum(key.u) == numerator_degree(P, key.order) ||
        throw(ArgumentError("the chain exponent must have degree d*m - n - 1"))
    ring = base_ring(parent(engine.polynomial))
    coordinates = zero_matrix(ring, sum(length, maps.blocks), 1)
    if input !== nothing
        u = collect(key.u)
        for (monomial, order) in input.terms
            level = order - key.order
            0 <= level <= P.n ||
                throw(ArgumentError("the term is outside the chain's graded pieces"))
            degree = P.d * level
            h = zero_matrix(ring, length(maps.cache[degree]), 1)
            exponent = exponent_vector(monomial, 1) - u
            all(>=(0), exponent) && sum(exponent) == degree ||
                throw(ArgumentError("the term is outside the chain's monomial factor"))
            row = iszero(level) ? 1 : maps.cache[degree, :reverse][exponent]
            h[row, 1] = coeff(monomial, 1)
            contribution = nondegenerate_iterated_reduction(maps, h, level, key.u)
            my_add!(coordinates, coordinates, contribution)
        end
    end
    vector = [data(coordinates[row, 1]) for row = 1:nrows(coordinates)]
    identifier = engine.next_identifier
    engine.next_identifier += 1
    engine.live[identifier] = MatrixReductionChainState(key, vector)
    return ReductionChainHandle(key, identifier)
end

function reduce!(
    engine::NondegenerateReductionEngine,
    chain::ReductionChainHandle,
    v,
    k::Integer,
)
    state = _nondegenerate_chain_state(engine, chain)
    key = state.key
    k >= 1 || throw(ArgumentError("a reduction chunk must have positive length"))
    key.order - k >= engine.geometry.terminal_order ||
        throw(ArgumentError("a reduction chunk cannot pass the terminal order"))
    engine.directions(key.u, k, v) ||
        throw(ArgumentError("the reduction direction is outside V_S(u, k)"))

    direction = ntuple(i -> Int(v[i]), length(key.u))
    next_u = ntuple(i -> key.u[i] - Int(k)*direction[i], length(key.u))
    recurrence = get!(engine.recurrences, (next_u, direction)) do
        symbolic = get!(engine.direction_maps, direction) do
            nondegenerate_direction(engine.maps, direction)
        end
        nondegenerate_step_polynomial(symbolic, next_u)
    end
    vector = _copy_reduction_vector(state.vector)
    if engine.fastevaluation && k > length(recurrence.coefficients)
        finitediff_prodeval_polynomial!(recurrence, 0, k-1, vector)
    else
        _horner_prodeval_polynomial!(recurrence, 0, Int(k)-1, vector)
    end
    next_key = ReductionChainKey(next_u, key.order - Int(k))
    state.key = next_key
    state.vector = vector
    chain.key = next_key
    return chain
end

function _add_nondegenerate_vectors!(destination, source, coefficient_matrix)
    if destination isa Vector{ZZRingElem}
        m = modulus(base_ring(coefficient_matrix))
        for i in eachindex(destination, source)
            destination[i] = mod(destination[i] + source[i], m)
        end
    else
        _combine_matrix_vectors!(destination, source, coefficient_matrix)
    end
    return destination
end

function combine!(engine::NondegenerateReductionEngine, order::Integer)
    identifiers = sort!([
        identifier for (identifier, state) in engine.live if state.key.order == order
    ])
    survivors = ReductionChainHandle[]
    by_exponent = Dict{Tuple,Int}()
    coefficient_matrix = first(engine.maps.pieces).decomposition
    for identifier in identifiers
        state = engine.live[identifier]
        existing = get(by_exponent, state.key.u, nothing)
        if existing === nothing
            by_exponent[state.key.u] = identifier
            push!(survivors, ReductionChainHandle(state.key, identifier))
        else
            _add_nondegenerate_vectors!(
                engine.live[existing].vector,
                state.vector,
                coefficient_matrix,
            )
            delete!(engine.live, identifier)
        end
    end
    return survivors
end

"""
Finish at base pole `ceil((n+1)/d)`, the least base pole with a nonnegative
numerator degree. The top nonzero graded block has index at most
`n+1-ceil((n+1)/d)` because the quotient by the regular sequence `J_∅`
vanishes above degree `(d-1)*(n+1)`. Thus the ordinary pole orders are at
most `n+1`. Return numerator/pole pairs in the existing factorial-prescaled
convention so the level-by-level dense handoff can reduce pole `n+1` to `n`.
"""
function finish!(engine::NondegenerateReductionEngine, chain::ReductionChainHandle)
    state = _nondegenerate_chain_state(engine, chain)
    key = state.key
    key.order == engine.geometry.terminal_order ||
        throw(ArgumentError("only terminal chains can be finished"))
    P = parent(engine.polynomial)
    ring = base_ring(P)
    terms = Tuple{typeof(engine.polynomial),Int}[]
    for (l, (piece, rows)) in enumerate(zip(engine.maps.pieces, engine.maps.blocks))
        isempty(rows) && continue
        builder = MPolyBuildCtx(P)
        for (row, exponent) in zip(rows, piece.basis)
            coefficient = state.vector[row]
            iszero(coefficient) && continue
            push_term!(
                builder,
                ring(coefficient),
                [key.u[i] + exponent[i] for i in eachindex(exponent)],
            )
        end
        numerator = finish(builder)
        iszero(numerator) || push!(terms, (numerator, key.order + l - 1))
    end
    delete!(engine.live, chain.identifier)
    return terms
end

function _nondegenerate_policy(algorithm, f, d, p)
    if algorithm === :depthfirst
        return DepthFirstPolicy(d, Int[])
    elseif algorithm === :varbyvar
        return VarByVarPolicy(d)
    elseif algorithm === :pchunk
        return PChunkPolicy(d, Int[], p)
    elseif algorithm === :supportcone
        return SupportConePolicy(_supportcone_planner(f), d, Int[])
    end
    throw(
        ArgumentError("algorithm=$algorithm is not available for nondegenerate reduction"),
    )
end

function _reduce_frobenius_transform(
    FT,
    N_m,
    f,
    fe::ProjectiveHypersurface,
    maps::NondegenerateReductionMaps,
    p,
    params,
    cache,
    context,
    setup::ReductionSetup,
)
    P = maps.quotient
    directions = ReductionDirectionSet(reduction_directions(fe, Int[]))
    engine = NondegenerateReductionEngine(f, maps, directions, params.fastevaluation)
    policy = _nondegenerate_policy(setup.policy, f, P.d, p)
    result = similar(FT)
    terminal = engine.geometry.terminal_order
    target = terminal_pole_order(P)
    for i in eachindex(FT)
        builders = [MPolyBuildCtx(parent(f)) for _ in maps.blocks]
        on_terminal =
            terms -> begin
                for (numerator, order) in terms
                    builder = builders[order-terminal+1]
                    for j = 1:length(numerator)
                        push_term!(builder, coeff(numerator, j), exponent_vector(numerator, j))
                    end
                end
            end
        keys_by_order = _nondegenerate_input_keys(engine, FT[i])
        run_reduction_policy!(policy, engine, keys_by_order, directions, on_terminal)
        numerators = Dict{Int,typeof(f)}()
        for (l, builder) in enumerate(builders)
            _add_akr_numerator!(numerators, terminal + l - 1, finish(builder))
        end
        result[i] = _ordered_akr_terms(numerators, parent(f), target)
    end
    _highest_akr_pole_order(result, target) <= target && return result
    return _reduce_handoff_terms!(
        result,
        _EMPTY_SELECTION_DENSE_METHOD,
        P.n + 1,
        f,
        P,
        nothing,
        p,
        cache,
        params,
    )
end
