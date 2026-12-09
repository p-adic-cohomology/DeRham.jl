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

function _nondegenerate_descend_polynomial(piece, coordinates, u, v)
    lower = [nondegenerate_rho(piece, column, u) for column in coordinates]
    for j = 1:(length(coordinates)-1)
        slope = nondegenerate_rho(piece, coordinates[j], v; derivative_term = false)
        my_add!(lower[j+1], lower[j+1], slope)
    end
    push!(lower, nondegenerate_rho(piece, last(coordinates), v; derivative_term = false))
    return lower
end

"""
    nondegenerate_step_polynomial(maps, u, v)

Build the polynomial matrix Sᵤ₊ᵧᵥ,ᵥ of Costa's Proposition 1.18 for one
base exponent and direction of degree `d`. The block from Ψᵢ to Ψⱼ
is zero for `j > i + 1` and has degree at most `i + 1 - j` otherwise.

The input at base pole `m + 1` represents
`x^(u+v) * Σᵢ (m+i)! * aᵢ * Ω/f^(m+i+1)`.
The output at base pole `m` represents
`x^u * Σⱼ (m+j-1)! * sⱼ * Ω/f^(m+j)`.
The factorials absorb the denominators of the successive
Griffiths–Dwork steps, so the matrix is built entirely over the working ring.
"""
function nondegenerate_step_polynomial(maps::NondegenerateReductionMaps, u, v)
    (; n, d) = maps.quotient
    length(u) == length(v) == n + 1 && all(>=(0), u) && all(>=(0), v) ||
        throw(ArgumentError("a reduction step requires nonnegative exponent vectors"))
    sum(v) == d || throw(ArgumentError("the reduction direction must have degree $d"))
    ring = base_ring(first(maps.pieces).decomposition)
    dimension = sum(length, maps.blocks)
    coefficients = [zero_matrix(ring, dimension, dimension) for _ = 0:(n+1)]
    for source = 0:n
        columns = maps.blocks[source+1]
        isempty(columns) && continue
        polynomial = [_nondegenerate_shifted_basis(maps, source, v)]
        for l = (source+1):-1:0
            piece = maps.pieces[l+1]
            coordinates = [nondegenerate_decompose(piece, h) for h in polynomial]
            rows = maps.blocks[l+1]
            for j in eachindex(coordinates)
                _store_nondegenerate_projection!(
                    coefficients[j],
                    piece,
                    coordinates[j],
                    rows,
                    columns,
                )
            end
            l == 0 && break
            polynomial = _nondegenerate_descend_polynomial(piece, coordinates, u, v)
        end
    end
    return PolynomialMatrixRecurrence(coefficients)
end
