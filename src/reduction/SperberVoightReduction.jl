struct _SperberVoightReduction{N} <: AbstractDenseReduction
    degree::Int
    cutoff_inverse::_SparseJacobianRightInverse{N}
    basis::Vector{NTuple{N,Int}}
    low_relations::Dict{NTuple{N,Int},_SparseJacobianRelation{N}}
end

"""
Compute the ordinary Jacobian complements in the degrees `kd - N` below the
cutoff. Store the basis as positive exponents and relations as numerator
exponents, so the latter can be used directly with ordinary differentiation.
"""
function _sperber_voight_reduction(f, p, digits, dimension::Val{N}) where {N}
    inverse = _build_sparse_jacobian_right_inverse(f, p, digits, dimension)
    inverse === nothing &&
        throw(ArgumentError("the hypersurface is geometrically singular"))
    d = total_degree(f)
    degrees = mod(-N, d):d:(inverse.cutoff-1)
    (; basis, relations) =
        _sparse_jacobian_complements(f, p, inverse.modulus, degrees, dimension)
    map!(monomial -> ntuple(i -> monomial[i] + 1, dimension), basis, basis)
    return _SperberVoightReduction(d, inverse, basis, relations)
end

"""
Reduce a Cartier column to its Dwork basis. The residue dictionary at index
`k` holds ordinary numerators at pole `k`. Reduction writes shifted derivatives
with a minus sign into the next lower dictionary and collects the Jacobian
complements in the positive-exponent basis.
"""
function dense_reduce(
    setup::_SperberVoightReduction{N},
    layers::Vector{Dict{NTuple{N,Int},BigInt}},
    source_order::Integer,
    target_order::Symbol,
    ::NamedTuple{()},
) where {N}
    target_order === :basis ||
        throw(ArgumentError("Sperber–Voight dense reduction targets the cohomology basis"))
    source_order == length(layers) ||
        throw(ArgumentError("the source pole must match the number of Cartier layers"))
    inverse = setup.cutoff_inverse
    modulus = inverse.modulus
    dimension = Val(N)
    unshifted = ntuple(_ -> 0, dimension)
    coordinates = zeros(BigInt, length(setup.basis))
    for k in reverse(eachindex(layers))
        high_degree = k * setup.degree - N >= inverse.cutoff
        for (exponent, coefficient) in layers[k]
            if high_degree
                monomial, shift = _akr_cutoff_split(exponent, inverse.cutoff, dimension)
                cofactors = inverse.relations[monomial]
            else
                relation = setup.low_relations[exponent]
                for (i, factor) in relation.basis_terms
                    coordinates[i] = mod(coordinates[i] + coefficient * factor, modulus)
                end
                cofactors = relation.cofactors
                shift = unshifted
            end
            isempty(cofactors) || _accumulate_shifted_jacobian_derivatives!(
                layers[k-1],
                -coefficient,
                shift,
                cofactors,
                modulus,
            )
        end
    end
    return coordinates
end
