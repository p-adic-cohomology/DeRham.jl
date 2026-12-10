"""
Lifted graded decompositions and the block layout of Ψ₀ ⊕ ⋯ ⊕ Ψₙ.
The last decomposition can include an empty Ψₙ₊₁ for reducing products of
degree `d*(n+1)`.
"""
struct NondegenerateReductionMaps{G}
    quotient::HypersurfaceQuotient
    pieces::G
    blocks::Vector{UnitRange{Int}}
    cache::PolyExpCache
end

function NondegenerateReductionMaps(f, precision, ring, params, cache)
    n = nvars(parent(f)) - 1
    d = total_degree(f)
    pieces = nondegenerate_graded_pieces(
        f,
        precision,
        ring,
        params,
        cache;
        include_next_degree = true,
    )
    offset = 0
    blocks = map(pieces) do piece
        width = length(piece.basis)
        block = (offset+1):(offset+width)
        offset += width
        return block
    end
    return NondegenerateReductionMaps(HypersurfaceQuotient(n, d), pieces, blocks, cache)
end

function _nondegenerate_shifted_basis(maps, source, v)
    monomials = maps.pieces[source+1].basis
    degree = maps.quotient.d * (source + 1)
    cache = maps.cache
    ring = base_ring(maps.pieces[source+2].decomposition)
    shifted = zero_matrix(ring, length(cache[degree]), length(monomials))
    lookup = cache[degree, :reverse]
    direction = collect(v)
    for (j, exponent) in enumerate(monomials)
        shifted[lookup[exponent+direction], j] = 1
    end
    return shifted
end

function _store_nondegenerate_projection!(destination, piece, coordinates, rows, columns)
    isempty(rows) && return destination
    projection = nondegenerate_pi(piece, coordinates)
    for (j, column) in enumerate(columns), (i, row) in enumerate(rows)
        destination[row, column] = projection[i, j]
    end
    return destination
end

"""
    nondegenerate_iterated_reduction(maps, h, level, u)

Apply ρ̃ to columns of homogeneous polynomials of degree `d*level`.
Project each level into Ψₗ and reduce the remaining cofactor contribution
with ρₗ,ᵤ into the next lower polynomial degree.
"""
function nondegenerate_iterated_reduction(maps::NondegenerateReductionMaps, h, level, u)
    columns = 1:ncols(h)
    result = zero_matrix(base_ring(h), sum(length, maps.blocks), length(columns))
    for l = level:-1:0
        piece = maps.pieces[l+1]
        coordinates = nondegenerate_decompose(piece, h)
        _store_nondegenerate_projection!(
            result,
            piece,
            coordinates,
            maps.blocks[l+1],
            columns,
        )
        l == 0 && break
        h = nondegenerate_rho(piece, coordinates, u)
    end
    return result
end

"""
The coefficients of Sᵤ,ᵥ as a polynomial in the components of u for a fixed
direction v (Costa, Proposition 1.18). Each column of `coefficients` corresponds
to one exponent in `powers`. Its rows store the matrix entries at `positions`,
shared across all powers. This omits entries that vanish in every coefficient.
"""
struct NondegenerateDirection{N,M}
    v::NTuple{N,Int}
    powers::Vector{NTuple{N,Int}}
    positions::Vector{CartesianIndex{2}}
    coefficients::M
    dimension::Int
end

function _store_nondegenerate_direction_projection!(
    terms::Dict{K,Vector{Pair{CartesianIndex{2},T}}},
    power,
    piece,
    coordinates,
    rows,
    columns,
) where {K,T}
    offset = length(piece.cofactor_terms)
    for (j, column) in enumerate(columns), (i, row) in enumerate(rows)
        value = coordinates[offset+i, j]
        iszero(value) && continue
        entries = get!(Vector{Pair{CartesianIndex{2},T}}, terms, power)
        push!(entries, CartesianIndex(row, column) => value)
    end
    return nothing
end

function _nondegenerate_affine_descent(piece, coordinates, ::Val{N}) where {N}
    ring = base_ring(coordinates)
    lower =
        ntuple(_ -> zero_matrix(ring, piece.cofactor_dimension, ncols(coordinates)), N + 1)
    for (row, (variable, monomial, shift)) in enumerate(piece.cofactor_terms)
        weight = ring(shift)
        slope = lower[variable+1]
        for j = 1:ncols(coordinates)
            value = coordinates[row, j]
            iszero(value) && continue
            lower[1][monomial, j] += weight * value
            slope[monomial, j] += value
        end
    end
    return lower
end

"""
    nondegenerate_direction(maps, v)

Expand the successive affine cofactor descents of Proposition 1.18 once for
direction `v` of degree `d`. From Ψᵢ, at level `l`, the projection into
Ψₗ has degree at most `i + 1 - l` in u. The factorial normalization absorbs
all Griffiths–Dwork denominators, so the coefficients lie in the working ring.
"""
function nondegenerate_direction(
    maps::NondegenerateReductionMaps,
    v::NTuple{N,Int},
) where {N}
    (; n, d) = maps.quotient
    N == n + 1 && all(>=(0), v) ||
        throw(ArgumentError("a reduction step requires nonnegative exponent vectors"))
    sum(v) == d || throw(ArgumentError("the reduction direction must have degree $d"))
    ring = base_ring(first(maps.pieces).decomposition)
    terms = Dict{typeof(v),Vector{Pair{CartesianIndex{2},typeof(zero(ring))}}}()
    constant = ntuple(_ -> 0, Val(N))
    for source = 0:n
        columns = maps.blocks[source+1]
        isempty(columns) && continue
        piece = maps.pieces[source+2]
        degree = d * (source + 1)
        lookup = maps.cache[degree, :reverse]
        direction = collect(v)
        shifted_columns =
            [lookup[exponent+direction] for exponent in maps.pieces[source+1].basis]
        polynomial = Dict(constant => piece.decomposition[:, shifted_columns])
        for l = (source+1):-1:0
            piece = maps.pieces[l+1]
            for (power, coordinates) in polynomial
                _store_nondegenerate_direction_projection!(
                    terms,
                    power,
                    piece,
                    coordinates,
                    maps.blocks[l+1],
                    columns,
                )
            end
            l == 0 && break
            descended = empty(polynomial)
            for (power, coordinates) in polynomial
                lower = _nondegenerate_affine_descent(piece, coordinates, Val(N))
                for (variable, coefficient) in enumerate(lower)
                    iszero(coefficient) && continue
                    key = ntuple(i -> power[i] + Int(i == variable - 1), Val(N))
                    if haskey(descended, key)
                        my_add!(descended[key], descended[key], coefficient)
                    else
                        descended[key] = coefficient
                    end
                end
            end
            next_piece = maps.pieces[l]
            for (power, h) in descended
                descended[power] = nondegenerate_decompose(next_piece, h)
            end
            polynomial = descended
        end
    end
    powers = sort!(collect(keys(terms)))
    positions = sort!(
        unique!(
            CartesianIndex{2}[
                pos for entries in Base.values(terms) for (pos, _) in entries
            ],
        ),
    )
    indices = Dict(pos => i for (i, pos) in enumerate(positions))
    coefficients = zero_matrix(ring, length(positions), length(powers))
    for (j, power) in enumerate(powers), (pos, value) in terms[power]
        coefficients[indices[pos], j] = value
    end
    return NondegenerateDirection(
        v,
        powers,
        positions,
        coefficients,
        sum(length, maps.blocks),
    )
end

"""
    nondegenerate_step_polynomial(direction, u)

Specialize the symbolic coefficients at u + y*v to obtain a polynomial
matrix recurrence in y. Apply the same matrix of symbolic coefficients to
all powers of y at once.
"""
function nondegenerate_step_polynomial(direction::NondegenerateDirection{N}, u) where {N}
    length(u) == N && all(>=(0), u) ||
        throw(ArgumentError("a reduction step requires nonnegative exponent vectors"))
    ring = base_ring(direction.coefficients)
    base = map(ring, u)
    slope = map(ring, direction.v)
    weights = zero_matrix(ring, length(direction.powers), N + 1)
    values = fill(zero(ring), N + 1)
    for (row, power) in enumerate(direction.powers)
        values[1] = one(ring)
        degree = 0
        for i in eachindex(power), _ = 1:power[i]
            values[degree+2] = slope[i] * values[degree+1]
            for j = (degree+1):-1:2
                values[j] = base[i]*values[j] + slope[i]*values[j-1]
            end
            values[1] *= base[i]
            degree += 1
        end
        for j = 1:(degree+1)
            weights[row, j] = values[j]
        end
    end
    specialized = direction.coefficients * weights
    coefficients = map(1:(N+1)) do j
        value = zero_matrix(ring, direction.dimension, direction.dimension)
        for (i, pos) in enumerate(direction.positions)
            value[pos.I...] = specialized[i, j]
        end
        return value
    end
    return PolynomialMatrixRecurrence(coefficients)
end
