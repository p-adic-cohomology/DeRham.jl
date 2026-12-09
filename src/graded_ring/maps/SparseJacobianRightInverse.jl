struct _SparseJacobianRightInverse{N}
    cutoff::Int
    modulus::BigInt
    relations::Dict{NTuple{N,Int},Vector{Tuple{Int,NTuple{N,Int},BigInt}}}
end

struct _SparseJacobianRelation{N}
    basis_terms::Vector{Tuple{Int,BigInt}}
    cofactors::Vector{Tuple{Int,NTuple{N,Int},BigInt}}
end

function _sparse_jacobian_relation_axpy!(
    row,
    row_index,
    multiple,
    pivot,
    modulus,
    column_rows,
)
    for (j, value) in pivot
        old = get(row, j, big(0))
        a = mod(old - multiple * value, modulus)
        if iszero(a)
            delete!(row, j)
            j > 0 && delete!(column_rows[j], row_index)
        else
            if iszero(old) && j > 0
                push!(column_rows[j], row_index)
            end
            row[j] = a
        end
    end
    return row
end

"""
Each row uses positive keys for target monomials and negative keys for the
weights of the gradient generators. The target part equals the weighted sum
of the generators modulo `modulus`. Elimination transforms both parts
together. In a quotient degree the unpivoted columns give a monomial
complement, provided all active rows reduce to zero in the target columns.
"""
function _sparse_jacobian_elimination(
    f,
    p,
    modulus,
    degree,
    ::Val{N},
    ::Val{FullRank},
) where {N,FullRank}
    monomials = NTuple{N,Int}[Tuple(e) for e in gen_exp_vec(N, degree, :lex)]
    monomial_indices = Dict(u => i for (i, u) in enumerate(monomials))
    cofactor_degree = degree - total_degree(f) + 1
    cofactor_monomials =
        cofactor_degree < 0 ? NTuple{N,Int}[] :
        NTuple{N,Int}[Tuple(e) for e in gen_exp_vec(N, cofactor_degree, :lex)]
    generators = [(i, g) for i = 1:N for g in cofactor_monomials]
    partials = [Dict{NTuple{N,Int},BigInt}() for _ = 1:N]
    for i = 1:N, monomial in terms(derivative(f, i))
        exponent = Tuple(Int.(exponent_vector(monomial, 1)))
        coefficient = mod(BigInt(lift(ZZ, coeff(monomial, 1))), modulus)
        iszero(coefficient) || (partials[i][exponent] = coefficient)
    end

    rows = Dict{Int,BigInt}[]
    for (j, (i, g)) in enumerate(generators)
        row = Dict(-j => big(1))
        for (exponent, coefficient) in partials[i]
            product = ntuple(l -> g[l] + exponent[l], Val(N))
            row[monomial_indices[product]] = coefficient
        end
        push!(rows, row)
    end

    column_rows = [Set{Int}() for _ in eachindex(monomials)]
    for (i, row) in enumerate(rows), j in keys(row)
        j > 0 && push!(column_rows[j], i)
    end

    pivots = zeros(Int, length(monomials))
    active = trues(length(rows))
    for j in eachindex(monomials)
        row_index = 0
        for i in column_rows[j]
            if active[i] && !iszero(mod(rows[i][j], p)) && (row_index == 0 || i < row_index)
                row_index = i
            end
        end
        if row_index == 0
            FullRank && return nothing
            continue
        end
        active[row_index] = false
        pivot = rows[row_index]
        scale = invmod(pivot[j], modulus)
        for l in keys(pivot)
            pivot[l] = mod(pivot[l] * scale, modulus)
        end
        for i in collect(column_rows[j])
            if i != row_index && haskey(rows[i], j)
                row = rows[i]
                _sparse_jacobian_relation_axpy!(row, i, row[j], pivot, modulus, column_rows)
            end
        end
        pivots[j] = row_index
    end

    if !FullRank && any(active[i] && any(>(0), keys(rows[i])) for i in eachindex(rows))
        error("the Jacobian quotient is not free in degree $degree")
    end
    return (; monomials, generators, rows, pivots)
end

function _sparse_jacobian_cofactors(row, generators, ::Val{N}) where {N}
    cofactors = Tuple{Int,NTuple{N,Int},BigInt}[]
    for (column, coefficient) in row
        if column < 0
            i, exponent = generators[-column]
            push!(cofactors, (i, exponent, coefficient))
        end
    end
    return cofactors
end

"""
Return the ordered monomial complement for the given degrees and express each
monomial in terms of that complement and the Jacobian generators.
"""
function _sparse_jacobian_complements(f, p, modulus, degrees, dimension::Val{N}) where {N}
    basis = NTuple{N,Int}[]
    relations = Dict{NTuple{N,Int},_SparseJacobianRelation{N}}()
    for degree in degrees
        (; monomials, generators, rows, pivots) =
            _sparse_jacobian_elimination(f, p, modulus, degree, dimension, Val(false))
        positions = zeros(Int, length(monomials))
        for (j, monomial) in enumerate(monomials)
            iszero(pivots[j]) || continue
            push!(basis, monomial)
            positions[j] = length(basis)
            relations[monomial] = _SparseJacobianRelation(
                [(positions[j], big(1))],
                Tuple{Int,NTuple{N,Int},BigInt}[],
            )
        end
        for (j, monomial) in enumerate(monomials)
            iszero(pivots[j]) && continue
            row = rows[pivots[j]]
            basis_terms = [
                (positions[i], mod(-value, modulus)) for
                (i, value) in row if i > 0 && i != j
            ]
            cofactors = _sparse_jacobian_cofactors(row, generators, dimension)
            relations[monomial] = _SparseJacobianRelation(basis_terms, cofactors)
        end
    end
    return (; basis, relations)
end

"""
Build sparse Jacobian relations at degree `N * (d - 2) + 1`. Return
`nothing` when the map lacks full row rank modulo `p`.

Pass `f` in the working residue ring of modulus `p^M` when `M > 1`.
The derivatives are taken in the coefficient ring of `f` before their
coefficients are lifted.
"""
function _build_sparse_jacobian_right_inverse(f, p, M, dimension::Val{N}) where {N}
    cutoff = N * (total_degree(f) - 2) + 1
    modulus = big(p)^M
    elimination = _sparse_jacobian_elimination(f, p, modulus, cutoff, dimension, Val(true))
    elimination === nothing && return nothing
    (; monomials, generators, rows, pivots) = elimination
    relations = Dict{NTuple{N,Int},Vector{Tuple{Int,NTuple{N,Int},BigInt}}}()
    for (j, monomial) in enumerate(monomials)
        relations[monomial] =
            _sparse_jacobian_cofactors(rows[pivots[j]], generators, dimension)
    end
    return _SparseJacobianRightInverse(cutoff, modulus, relations)
end

_build_sparse_jacobian_right_inverse(f, p, M) =
    _build_sparse_jacobian_right_inverse(f, p, M, Val(nvars(parent(f))))
