function get_basis_of_cohomology(f)
    n = nvars(parent(f)) - 1
    d = total_degree(f)

    params = default_params()
    S = collect(0:n)
    cache = controlled_reduction_cache(n, d, S, params)

    get_basis_of_cohomology(f, S, params, cache)
end

"""
    get_basis_of_cohomology(fe::ZetaFrontend)

Return the cohomology basis for `fe` as a vector of `[monomial, pole_order]`
pairs. A cyclic cover of degree greater than two uses
`[monomial, pole_order, character]` entries in character and pole order.
Frontend-specific input requirements are checked before constructing the basis.
"""
function get_basis_of_cohomology(fe::ZetaFrontend)
    check_input(fe)
    f = polynomial(fe)
    P = cohomology_quotient(fe)
    n = nvars(parent(f)) - 1
    d = total_degree(f)

    params = default_params()
    if fe isa CyclicCover && !(fe isa DoubleCover)
        layout = _cyclic_cover_layout(fe, collect(0:n), params)
        return _cyclic_cover_columns(_cyclic_cover_bases(f, layout, params))
    end
    S = collect(0:terminal_pole_order(P))
    cache = controlled_reduction_cache(n, d, S, params, P)

    get_basis_of_cohomology(f, P, S, params, cache)
end

function _cyclic_cover_layout(fe::CyclicCover, S, params)
    P = cohomology_quotient(fe)
    return map(1:(_cover_degree(P)-1)) do character
        quotient = cohomology_quotient(_character_frontend(fe, character))
        cache = controlled_reduction_cache(P.n, P.d, S, params, quotient)
        return (; quotient, cache)
    end
end

function _cyclic_cover_bases(f, layout, params)
    return map(layout) do (; quotient, cache)
        basis = compute_monomial_bases(f, quotient, params, cache)
        basis === nothing && throw(ArgumentError("cannot compute a cyclic-cover basis"))
        columns = [
            Any[monomial, pole, quotient.j] for pole in pole_orders(quotient)
            for monomial in basis[pole]
        ]
        return (; basis, columns)
    end
end

_cyclic_cover_columns(bases) = reduce(vcat, [part.columns for part in bases])
