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

function _sperber_voight_columns!(A, f, lifted, p, digits, last, setup)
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

    R = base_ring(A)
    dimension = Val(nvars(parent(f)))
    for h in distinct_poles
        indices = searchsorted(poles, h)
        basis = @view setup.basis[indices]
        layers = _sperber_voight_group(work, basis, h, p, last, guard, units, small_powers)
        for (j, column) in enumerate(indices)
            residues =
                _sperber_voight_residue_layers(@view(layers[:, j]), denominator, dimension)
            coordinates = dense_reduce(setup, residues, last, :basis, (;))
            for (i, entry) in enumerate(coordinates)
                A[i, column] = R(entry)
            end
        end
    end
    return A
end
