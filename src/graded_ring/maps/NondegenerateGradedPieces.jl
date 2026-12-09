"""
Coordinates for one degree-`d*l` piece of the quotient by
`J_∅ = (xᵢ ∂ᵢf)`. The first rows of `decomposition` are indexed by
`cofactor_terms`, with entries `(variable, monomial_index, exponent + 1)`.
The remaining rows give coordinates in the monomial basis of Ψₗ.
"""
struct NondegenerateGradedPiece{M}
    basis::Vector{Vector{Int}}
    cofactor_terms::Vector{NTuple{3,Int}}
    cofactor_dimension::Int
    decomposition::M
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
    pieces = [
        _nondegenerate_graded_piece(lifted, field, d*l, precision, ring, params, cache)
        for l = 0:n
    ]
    if include_next_degree && !isempty(last(pieces).basis)
        push!(
            pieces,
            _nondegenerate_graded_piece(
                lifted,
                field,
                d*(n+1),
                precision,
                ring,
                params,
                cache,
            ),
        )
    end
    return pieces
end

function _nondegenerate_graded_piece(f, field, degree, precision, ring, params, cache)
    if degree == 0
        unit = matrix(ring, 1, 1, [1])
        return NondegenerateGradedPiece(cache[0], NTuple{3,Int}[], 0, unit)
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
    )
end

"""
    nondegenerate_decompose(piece, h)

Apply the lifted splitting to columns of homogeneous polynomial coefficients.
The result contains the selected cofactor coordinates followed by the
coordinates in Ψₗ.
"""
nondegenerate_decompose(piece::NondegenerateGradedPiece, h) = piece.decomposition * h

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
