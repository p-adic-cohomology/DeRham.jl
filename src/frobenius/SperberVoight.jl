function _sperber_voight_lift(f, p, digits)
    lift_exponent = big(p)^(digits-1)
    modulus = lift_exponent * p
    R, = residue_ring(ZZ, modulus)
    P, _ = polynomial_ring(R, string.(gens(parent(f))); cached = false)
    builder = MPolyBuildCtx(P)
    for i = 1:length(f)
        residue = BigInt(lift(ZZ, coeff(f, i)))
        teichmuller = powermod(residue, lift_exponent, modulus)
        push_term!(builder, R(teichmuller), exponent_vector(f, i))
    end
    return finish(builder)
end

"""
Last possibly nonzero output pole modulo `p^digits` under the linear
splitting bound of Sperber–Voight (1.4), taking the smallest input pole to be 1.
"""
function _sperber_voight_last_pole(p, digits)
    q = big(p)
    numerator = q^2 * (q - 1) * (digits - 1) - (2q - 1)
    return max(big(0), fld(numerator, q * (q^2 - 3q + 1)))
end

"""
Return the `p`-free part of `n!` modulo `modulus` for each requested index `n`.
Advance one running product through the sorted indices.
"""
function _sperber_voight_factorial_units(indices, p, modulus)
    units = Dict{Int,BigInt}()
    factorial_unit = big(1)
    previous = 0
    for index in sort!(collect(indices))
        for i = (previous+1):index
            unit = i
            while iszero(rem(unit, p))
                unit ÷= p
            end
            factorial_unit = mod(factorial_unit * unit, modulus)
        end
        units[index] = factorial_unit
        previous = index
    end
    return units
end

"""
Compute `Cartier(x^μ f^m) / prod(x_i)` as an ordinary homogeneous numerator.
All coordinates of `μ` are positive.
"""
function _sperber_voight_cartier(power, mu, p)
    builder = MPolyBuildCtx(parent(power))
    for i = 1:length(power)
        exponent = exponent_vector(power, i)
        all(j -> iszero(rem(exponent[j] + mu[j], p)), eachindex(mu)) || continue
        for j in eachindex(mu)
            exponent[j] = div(exponent[j] + mu[j], p) - 1
        end
        push_term!(builder, coeff(power, i), exponent)
    end
    return finish(builder)
end

"""
For a fixed input pole `h`, form the complete output layers of the grouped
Cartier expansion. Entry `(K, j)` is the ordinary numerator at pole `K`
for basis vector `j`, multiplied by `p^guard` to clear the p-parts of all
factorial denominators before summing.
"""
function _sperber_voight_group(f, basis, h, p, last, guard, units, small_powers)
    R = base_ring(parent(f))
    modulus_power = BigInt(modulus(R))
    layers = fill(zero(f), last, length(basis))
    first_pole = cld(h, p)
    first_pole > last && return layers
    power = f^(p * first_pole - h)
    step = first_pole < last ? f^p : one(f)
    for k = first_pole:last
        m = p*k - h
        cartier = [_sperber_voight_cartier(power, mu, p) for mu in basis]
        for b = 0:(last-k)
            K = k+b
            order = k + guard - _ibm_vp_factorial(m, p) - _ibm_vp_factorial(b, p)
            unit = invmod(units[m] * units[b], modulus_power)
            scalar = R((-1)^K * big(p)^order * unit)
            multiple = scalar * small_powers[b+1]
            for j in eachindex(basis)
                layers[K, j] += multiple * cartier[j]
            end
        end
        k < last && (power *= step)
    end
    return layers
end

function _sperber_voight_residue_layers(layers, denominator, ::Val{N}) where {N}
    return [
        Dict{NTuple{N,Int},BigInt}(
            Tuple(exponent_vector(layer, i)) =>
                divexact(BigInt(lift(ZZ, coeff(layer, i))), denominator; check = true) for
            i = 1:length(layer)
        ) for layer in layers
    ]
end

function _sperber_voight_reduce_column!(A, column, setup, residues)
    R = base_ring(A)
    coordinates = dense_reduce(setup, residues, length(residues), :basis, (;))
    for (i, entry) in enumerate(coordinates)
        A[i, column] = R(entry)
    end
    return
end

function _sperber_voight_grouped_columns!(A, f, lifted, p, digits, last, setup)
    poles = [div(sum(mu), setup.degree) for mu in setup.basis]
    distinct_poles = unique(poles)
    first_pole = cld(first(poles), p)
    factorial_indices = Set(0:(last-first_pole))
    guard = 0
    for h in distinct_poles, k = cld(h, p):last
        m = p*k - h
        push!(factorial_indices, m)
        loss = _ibm_vp_factorial(m, p) + _ibm_vp_factorial(last-k, p) - k
        guard = max(guard, loss)
    end
    work =
        iszero(guard) ? lifted :
        _sperber_voight_lift(f, p, Base.Checked.checked_add(digits, guard))
    work_modulus = BigInt(modulus(base_ring(parent(work))))
    denominator = big(p)^guard
    units = _sperber_voight_factorial_units(factorial_indices, p, work_modulus)
    small_powers = [one(work)]
    for _ = 1:(last-1)
        push!(small_powers, small_powers[end] * work)
    end

    dimension = Val(nvars(parent(f)))
    for h in distinct_poles
        indices = searchsorted(poles, h)
        basis = @view setup.basis[indices]
        layers = _sperber_voight_group(work, basis, h, p, last, guard, units, small_powers)
        for (j, column) in enumerate(indices)
            residues =
                _sperber_voight_residue_layers(@view(layers[:, j]), denominator, dimension)
            _sperber_voight_reduce_column!(A, column, setup, residues)
        end
    end
    return A
end

"""
Tabulate `p^(e ÷ p) [t^e] exp(t + t^p/p)` modulo `modulus` for `e ≤ limit`.
Writing `c_e` for the splitting coefficient and `v_e = v_p(e!)`, the
derivative identity `e c_e = c_(e-1) + c_(e-p)` gives an integral recurrence
for `p^v_e c_e` after inverting only the p-free part of `e`. To obtain the
tabulated coefficient, remove `p^(v_e - e ÷ p) = p^v_p((e ÷ p)!)`.
Sperber–Voight (1.4) gives `v_p(c_e) + e/p ≥ 0`, hence
`v_p(c_e) + e ÷ p ≥ 0` by integrality of the valuation. Computing the
recurrence with `v_p((limit ÷ p)!)` extra digits therefore allows exact
division and leaves every table entry known modulo the working modulus.
"""
function _sperber_voight_splitting_table(p, limit, modulus)
    prime = big(p)
    guard = _ibm_vp_factorial(limit ÷ p, p)
    work_modulus = modulus * prime^guard
    scaled = Vector{BigInt}(undef, limit + 1)
    splitting = similar(scaled)
    scaled[1] = splitting[1] = 1
    for e = 1:limit
        unit = e
        while iszero(rem(unit, p))
            unit ÷= p
        end
        numerator = scaled[e]
        if e >= p
            order = _ibm_vp_factorial(e - 1, p) - _ibm_vp_factorial(e - p, p)
            numerator += prime^order * scaled[e-p+1]
        end
        scaled[e+1] = mod(numerator * invmod(unit, work_modulus), work_modulus)
        denominator = prime^_ibm_vp_factorial(e ÷ p, p)
        splitting[e+1] = mod(divexact(scaled[e+1], denominator; check = true), modulus)
    end
    return splitting
end

"""
Row-reduce all systems `S*r = -μ mod p` together. Each column of `S` is a
support exponent. The usual pole equation follows from homogeneity and
`p ∤ degree(f)`. Rows below the support pivots detect incompatible inputs.
"""
function _sperber_voight_support_system(field, support, basis, ::Val{N}) where {N}
    s = length(support)
    width = s + length(basis)
    entries = [j <= s ? support[j][i] : -basis[j-s][i] for i = 1:N for j = 1:width]
    _, reduced = rref(matrix(field, N, width, entries))
    equations = [Int(lift(ZZ, reduced[i, j])) for i = 1:N, j = 1:width]
    pivots = Int[]
    for i = 1:N
        pivot = findfirst(!iszero, @view equations[i, 1:s])
        isnothing(pivot) && break
        push!(pivots, pivot)
    end
    return (; equations, pivots, free = setdiff(1:s, pivots))
end

function _sperber_voight_weighted_splitting(lifted, p, limit, modulus)
    splitting = _sperber_voight_splitting_table(p, limit, modulus)
    weighted = Matrix{BigInt}(undef, length(splitting), length(lifted))
    for j = 1:length(lifted)
        a = BigInt(lift(ZZ, coeff(lifted, j)))
        power = big(1)
        for i in eachindex(splitting)
            weighted[i, j] = mod(splitting[i] * power, modulus)
            power = mod(power * a, modulus)
        end
    end
    return weighted
end

function _sperber_voight_accumulate_class!(
    layers,
    support,
    residues,
    weighted,
    j,
    exponent::NTuple{N,Int},
    pole,
    value,
    p,
    modulus,
) where {N}
    if j > length(support)
        layer = layers[pole]
        coefficient = isodd(pole) ? -value : value
        layer[exponent] = mod(get(layer, exponent, 0) + coefficient, modulus)
        return
    end
    for q = 0:(length(layers)-pole)
        index = residues[j] + p*q
        next_value = mod(value * weighted[index+1, j], modulus)
        iszero(next_value) && continue
        next_exponent = ntuple(i -> exponent[i] + q*support[j][i], Val(N))
        _sperber_voight_accumulate_class!(
            layers,
            support,
            residues,
            weighted,
            j + 1,
            next_exponent,
            pole + q,
            next_value,
            p,
            modulus,
        )
    end
    return
end

"""
For each compatible residue vector `r`, the splitting indices are
`e_j = r_j + p*q_j`. With `k₀ = (h + sum(r)) ÷ p`, the output pole is
`K = k₀ + sum(q)`. The coefficient is `(-1)^K p^k₀` times the product of
the weighted, integral splitting entries. Accumulate directly into ordinary
numerator dictionaries at each `K`, including contributions with equal keys.
"""
function _sperber_voight_residue_column(
    support,
    system,
    weighted,
    column,
    mu::NTuple{N,Int},
    h,
    p,
    digits,
    last,
    modulus,
) where {N}
    layers = [Dict{NTuple{N,Int},BigInt}() for _ = 1:last]
    (; equations, pivots, free) = system
    s = length(support)
    rhs = s + column
    any(!iszero, @view equations[(length(pivots)+1):N, rhs]) && return layers
    residues = zeros(Int, s)
    for parameters in Iterators.product(fill(0:(p-1), length(free))...)
        for (j, r) in zip(free, parameters)
            residues[j] = r
        end
        for (i, j) in enumerate(pivots)
            r = equations[i, rhs]
            for k in free
                r = Int(mod(r - widen(equations[i, k])*residues[k], p))
            end
            residues[j] = r
        end
        total_index = widen(h) + sum(widen, residues)
        total_index <= p*last || continue
        pole = Int(total_index ÷ p)
        pole < digits || continue
        exponent = ntuple(Val(N)) do i
            a = mu[i] + sum(residues[j]*support[j][i] for j = 1:s)
            return a ÷ p - 1
        end
        _sperber_voight_accumulate_class!(
            layers,
            support,
            residues,
            weighted,
            1,
            exponent,
            pole,
            big(p)^pole,
            p,
            modulus,
        )
    end
    for layer in layers
        filter!(pair -> !iszero(pair.second), layer)
    end
    return layers
end

function _sperber_voight_columns!(
    A,
    f,
    lifted,
    p,
    digits,
    last,
    setup::_SperberVoightReduction{N},
    method,
) where {N}
    if method === :grouped || (method === :auto && length(lifted) > N + 1)
        return _sperber_voight_grouped_columns!(A, f, lifted, p, digits, last, setup)
    end
    support = NTuple{N,Int}[Tuple(exponent_vector(lifted, j)) for j = 1:length(lifted)]
    system =
        _sperber_voight_support_system(base_ring(parent(f)), support, setup.basis, Val(N))
    if method === :auto && length(system.free) > 1
        return _sperber_voight_grouped_columns!(A, f, lifted, p, digits, last, setup)
    end
    first_pole = div(sum(first(setup.basis)), setup.degree)
    modulus = setup.cutoff_inverse.modulus
    weighted = _sperber_voight_weighted_splitting(lifted, p, p*last-first_pole, modulus)
    for (column, mu) in enumerate(setup.basis)
        h = div(sum(mu), setup.degree)
        residues = _sperber_voight_residue_column(
            support,
            system,
            weighted,
            column,
            mu,
            h,
            p,
            digits,
            last,
            modulus,
        )
        _sperber_voight_reduce_column!(A, column, setup, residues)
    end
    return A
end
