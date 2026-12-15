"""
    _hodge_polygon(basis, n)

Compute the Hodge polygon from a flat basis of numerator and pole-order pairs.
Each pair contributes one basis vector at its pole order.
"""
function _hodge_polygon(basis::Union{AbstractVector,Tuple}, n::Integer)
    hodgenumbers = [count(b -> b[2] == m, basis) for m = n:-1:1]
    return SlopesPolygon(hodgenumbers)
end

function _hodge_polygon(basis::Vector, P::CohomologyQuotient)
    hodgenumbers = [count(b -> b[2] == m, basis) for m in reverse(pole_orders(P))]
    return SlopesPolygon(hodgenumbers)
end

"""
    hodge_polygon(n, d)

Hodge polygon of the primitive middle cohomology of a smooth hypersurface
of degree ``d`` in ``\\mathbb{P}^n``: the `SlopesPolygon` of Hodge numbers
``h^{n-1-p, p}``, given in closed form by the coefficient of
``t^{(p+1)d - n - 1}`` in the Jacobian ring's Hilbert series
``(1 + t + \\cdots + t^{d-2})^{n+1}``, for ``p = 0, \\ldots, n - 1``.

- `n`: dimension of the ambient projective space.
- `d`: degree of the hypersurface.

Returns a [`SlopesPolygon`](@ref). The slope ``p`` has horizontal length
``h^{n-1-p,p}``.

For example, a smooth plane cubic has Hodge numbers ``(1, 1)``:

```jldoctest
julia> DeRham.hodge_polygon(2, 3).slopelengths == [1, 1]
true
```
"""
function hodge_polygon(n::Integer, d::Integer)
    P, t = polynomial_ring(ZZ, "t")
    hilbert_series = sum(t^i for i = 0:(d-2))^(n + 1)
    hilbert_coeff(e) = e < 0 ? 0 : Int(coeff(hilbert_series, e))
    hodgenumbers = [hilbert_coeff((p + 1) * d - n - 1) for p = 0:(n-1)]
    return SlopesPolygon(hodgenumbers)
end

"""
    hodge_polygon(f; basis=nothing, params=default_params())

Hodge polygon of the primitive middle cohomology of the smooth hypersurface
defined by the homogeneous polynomial ``f``.

- `f`: homogeneous polynomial defining the hypersurface.
- `basis`: optional precomputed cohomology basis. Supply a flat sequence of
  `[numerator, pole_order]` pairs as returned by `get_basis_of_cohomology(f)`,
  or one group of numerators per pole order in ascending order, with empty
  groups for orders with no basis vectors. Pole orders run from one to the
  ambient projective dimension. Numerators may be polynomials with several
  terms. If omitted, a basis is constructed from ``f``.
- `params`: series-precision parameters used when constructing the basis;
  ignored when `basis` is supplied.

Returns a [`SlopesPolygon`](@ref), with one slope for each Hodge number.

### Examples

```jldoctest
julia> f = DeRham.fermat_hypersurface(3, 3, 7);

julia> DeRham.hodge_polygon(f).slopelengths == [1, 1]
true
```
"""
function hodge_polygon(f::MPolyRingElem; basis = nothing, params = default_params())
    n = nvars(parent(f)) - 1

    if basis === nothing
        d = total_degree(f)
        S = collect(0:n)
        cache = controlled_reduction_cache(n, d, S, params)
        basis = compute_monomial_bases(f, params, cache)
    end

    basis isa Union{AbstractVector,Tuple} ||
        throw(ArgumentError("basis must be a sequence of pairs or pole-order groups"))
    grouped =
        length(basis) == n && all(
            group ->
                group isa Union{AbstractVector,Tuple} &&
                all(g -> g isa MPolyRingElem, group),
            basis,
        )
    if grouped
        return SlopesPolygon([length(group) for group in reverse(basis)])
    end

    valid_pairs = all(basis) do entry
        entry isa Union{AbstractVector,Tuple} && length(entry) == 2 || return false
        numerator, pole_order = entry
        return numerator isa MPolyRingElem && pole_order isa Integer && 1 <= pole_order <= n
    end
    valid_pairs || throw(
        ArgumentError(
            "basis must contain polynomial numerators paired with pole orders in 1:$n, " *
            "or $n groups of polynomial numerators",
        ),
    )
    return _hodge_polygon(basis, n)
end
