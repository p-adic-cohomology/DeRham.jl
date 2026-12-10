"""
Coordinates for one degree-`d*l` piece of the quotient by
`J_∅ = (xᵢ ∂ᵢf)`. The first rows of `decomposition` are indexed by
`cofactor_terms`, with entries `(variable, monomial_index, exponent + 1)`.
The remaining rows give coordinates in the monomial basis of Ψₗ. For a diagonal equation, `source_rows` records
the unique input row for each output coordinate.
"""
struct NondegenerateGradedPiece{M}
    basis::Vector{Vector{Int}}
    cofactor_terms::Vector{NTuple{3,Int}}
    cofactor_dimension::Int
    decomposition::M
    source_rows::Vector{Int}
end

"""
    nondegenerate_graded_pieces(f, precision, ring, params, cache; include_next_degree=false)

Construct the monomial bases of Ψ₀ through Ψₙ and lift the corresponding
decomposition maps to the working ring. Select independent columns of the
controlled map over the residue field. The standard monomials for the
nonpivot rows complete those columns to a basis whose inverse can be Hensel lifted.
When `include_next_degree` is true, also construct the degree-`d*(n+1)`
decomposition if Ψₙ is nonempty. The quotient piece in that degree is zero.
"""
function nondegenerate_graded_pieces(
    f,
    precision,
    ring,
    params,
    cache;
    include_next_degree::Bool = false,
)
    is_Ssmooth(f, Int[]) || throw(ArgumentError("f is not nondegenerate"))
    n = nvars(parent(f)) - 1
    d = total_degree(f)
    field = base_ring(parent(f))
    integer_ring, _ = polynomial_ring(ZZ, ["x$i" for i = 0:n])
    lifted = liftCoefficients(ZZ, integer_ring, f)
    if _is_diagonal_hypersurface(f, n + 1, d)
        inverse_partials = map(gens(integer_ring)) do x
            return inv(ring(d * coeff(lifted, x^d)))
        end
        graded_piece =
            l -> _nondegenerate_diagonal_piece(inverse_partials, d, l, ring, cache)
    else
        graded_piece =
            l -> _nondegenerate_graded_piece(
                lifted,
                field,
                d*l,
                precision,
                ring,
                params,
                cache,
            )
    end
    pieces = [graded_piece(l) for l = 0:n]
    if include_next_degree && !isempty(last(pieces).basis)
        push!(pieces, graded_piece(n + 1))
    end
    return pieces
end

function _nondegenerate_graded_piece(f, field, degree, precision, ring, params, cache)
    if degree == 0
        unit = matrix(ring, 1, 1, [1])
        return NondegenerateGradedPiece(cache[0], NTuple{3,Int}[], 0, unit, Int[])
    end

    d = total_degree(f)
    generate_degree_forward(cache, degree - d)
    generate_degree_forward(cache, degree - d + 1)
    generate_degree_forward(cache, degree)
    generate_degree_reverse(cache, degree)
    target_monomials = cache[degree]
    cofactor_monomials = cache[degree-d]
    cofactor_dimension = length(cofactor_monomials)
    controlled = compute_controlled_matrix(f, degree, Int[], ZZ, parent(f), params, cache)
    reduced = matrix(field, controlled)
    independent = pivot_columns(reduced)
    pivot_rows = pivot_columns(transpose(reduced[:, independent]))
    complement = setdiff(eachindex(target_monomials), pivot_rows)
    monomial_columns = zero_matrix(ZZ, length(target_monomials), length(complement))
    for (j, i) in enumerate(complement)
        monomial_columns[i, j] = 1
    end

    change_of_basis = hcat(controlled[:, independent], monomial_columns)
    invertible, inverse =
        Oscar.is_invertible_with_inverse(matrix(field, change_of_basis); side = :right)
    invertible || throw(ArgumentError("matrix from f is not right invertible"))
    p = characteristic(field)
    lifted = henselLift(p, precision, change_of_basis, map(x -> lift(ZZ, x), inverse))
    decomposition = map(x -> ring(lift(ZZ, x)), lifted)

    cofactor_terms = map(independent) do column
        variable, exponent_index = fldmod1(column, cofactor_dimension)
        return (variable, exponent_index, cofactor_monomials[exponent_index][variable] + 1)
    end
    return NondegenerateGradedPiece(
        target_monomials[complement],
        cofactor_terms,
        cofactor_dimension,
        decomposition,
        Int[],
    )
end

"""
For a diagonal equation each column of the controlled map is a unit times
one monomial. Select the first column for each such monomial in controlled-map
order, followed by the standard monomials that are outside its image.
"""
function _nondegenerate_diagonal_piece(inverse_partials, d, l, ring, cache)
    l == 0 && return NondegenerateGradedPiece(
        cache[0],
        NTuple{3,Int}[],
        0,
        matrix(ring, 1, 1, [1]),
        Int[],
    )
    degree = d * l
    generate_degree_forward(cache, degree - d)
    generate_degree_forward(cache, degree)
    generate_degree_reverse(cache, degree)
    target_monomials = cache[degree]
    cofactors = cache[degree-d]
    lookup = cache[degree, :reverse]
    seen = falses(length(target_monomials))
    source_rows = Int[]
    cofactor_terms = NTuple{3,Int}[]
    decomposition = zero_matrix(ring, length(target_monomials), length(target_monomials))
    for variable in eachindex(inverse_partials), (i, exponent) in enumerate(cofactors)
        shifted = copy(exponent)
        shifted[variable] += d
        column = lookup[shifted]
        seen[column] && continue
        seen[column] = true
        push!(source_rows, column)
        push!(cofactor_terms, (variable, i, exponent[variable] + 1))
        decomposition[length(source_rows), column] = inverse_partials[variable]
    end
    complement = findall(!, seen)
    for column in complement
        push!(source_rows, column)
        decomposition[length(source_rows), column] = one(ring)
    end
    return NondegenerateGradedPiece(
        target_monomials[complement],
        cofactor_terms,
        length(cofactors),
        decomposition,
        source_rows,
    )
end

"""
    nondegenerate_decompose(piece, h)

Apply the lifted splitting to columns of homogeneous polynomial coefficients.
The result contains the selected cofactor coordinates followed by the
coordinates in Ψₗ.
"""
function nondegenerate_decompose(piece::NondegenerateGradedPiece, h)
    isempty(piece.source_rows) && return piece.decomposition * h
    result = zero_matrix(base_ring(h), length(piece.source_rows), ncols(h))
    for (row, source) in enumerate(piece.source_rows), j = 1:ncols(h)
        value = h[source, j]
        iszero(value) && continue
        result[row, j] = piece.decomposition[row, source] * value
    end
    return result
end

"""
    nondegenerate_pi(piece, coordinates)

Return πₗ as the basis coordinates of the decomposed columns.
"""
function nondegenerate_pi(piece::NondegenerateGradedPiece, coordinates)
    first_basis_row = length(piece.cofactor_terms) + 1
    return coordinates[first_basis_row:nrows(coordinates), :]
end

"""
    nondegenerate_rho(piece, coordinates, u; derivative_term=true)

Return ρₗ,ᵤ on decomposed columns in the degree-`d*(l-1)` monomial basis.
A cofactor monomial of exponent `a` in slot `i` contributes its coefficient
times `u[i] + 1 + a[i]`. With `u = v` and `derivative_term=false`, return
the coefficient of `y` in ρₗ,ᵤ₊ᵧᵥ on the same columns.
"""
function nondegenerate_rho(
    piece::NondegenerateGradedPiece,
    coordinates,
    u;
    derivative_term::Bool = true,
)
    ring = base_ring(coordinates)
    result = zero_matrix(ring, piece.cofactor_dimension, ncols(coordinates))
    for (row, (variable, monomial, shift)) in enumerate(piece.cofactor_terms)
        weight = ring(u[variable] + (derivative_term ? shift : 0))
        iszero(weight) && continue
        for j = 1:ncols(coordinates)
            result[monomial, j] += weight * coordinates[row, j]
        end
    end
    return result
end
