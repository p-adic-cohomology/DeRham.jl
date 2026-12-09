"""
Selected coefficients of powers of one homogeneous form, by the deformation
recurrence of Harvey, *Computing zeta functions of arithmetic schemes*,
Theorem 4.1 (arXiv:1402.3439).

The window holds one form `F` of degree `d` with integer coefficients and a
modulus `p^digits`, where `p` does not divide `d`. A coefficient `[x^e] F^n`
is read from a vector indexed by monomials `t` of the fixed degree
`H = d + (d-1)(N-1)`: entry `t` stands for the coefficient at `e + seed - t`
with `seed = (d, d-1, …, d-1)`. The vector starts at the multinomial
coefficients of `(x_1^d + ⋯ + x_N^d)^n` and is carried to `n! d^n [x^e] F^n`
by `n` sparse matrices whose entries are affine in the step. The final
division by `n!` loses `v_p(n!)` digits, so the recurrence runs modulo
`p^(digits + v_p(n!))` and the division is checked to be exact.
"""
struct _HarveyWindow{N}
    support::Vector{NTuple{N,Int}}
    coefficients::Vector{BigInt}
    degree::Int
    p::Int
    modulus::BigInt
    factorial_units::Vector{BigInt}
end

"""
Build a window for the integer lift of `F` (coefficients read with `lift`)
modulo `modulus = p^digits`, for powers up to `max_power`.
"""
function _harvey_window(F::MPolyRingElem, p::Int, modulus::BigInt, max_power::Int)
    N = nvars(parent(F))
    d = total_degree(F)
    iszero(rem(d, p)) && throw(ArgumentError("Harvey window requires p ∤ degree"))
    support = NTuple{N,Int}[Tuple(exponent_vector(F, i)) for i = 1:length(F)]
    coefficients = BigInt[mod(BigInt(lift(ZZ, coeff(F, i))), modulus) for i = 1:length(F)]
    top_modulus = modulus * big(p)^_ibm_vp_factorial(max_power, p)
    units = Vector{BigInt}(undef, max_power + 1)
    units[1] = 1
    for i = 1:max_power
        unit = i
        while iszero(rem(unit, p))
            unit ÷= p
        end
        units[i+1] = mod(units[i] * unit, top_modulus)
    end
    return _HarveyWindow{N}(support, coefficients, d, p, modulus, units)
end

function _harvey_window_multinomial(window, n, parts, work)
    p = window.p
    order = _ibm_vp_factorial(n, p)
    denominator = big(1)
    for k in parts
        order -= _ibm_vp_factorial(k, p)
        denominator = mod(denominator * window.factorial_units[k+1], work)
    end
    return mod(window.factorial_units[n+1] * invmod(denominator, work) * big(p)^order, work)
end

"""
Return `[x^e] F^n` modulo the window modulus.
"""
function _harvey_window_coefficient(
    window::_HarveyWindow{N},
    n::Int,
    exponent::NTuple{N,Int},
) where {N}
    (; support, coefficients, degree, modulus) = window
    d = degree
    any(<(0), exponent) && return big(0)
    sum(exponent) == d * n || return big(0)
    if length(support) == 1
        return all(i -> n * support[1][i] == exponent[i], 1:N) ?
               powermod(coefficients[1], n, modulus) : big(0)
    end
    seed = _harvey_window_seed(d, Val(N))
    cap = ntuple(i -> exponent[i] + seed[i], Val(N))
    return only(_harvey_window_values(window, n, cap, [seed]))
end

_harvey_window_seed(d, ::Val{N}) where {N} = ntuple(i -> i == 1 ? d : d - 1, Val(N))

"""
Return `[x^(cap - t)] F^n` modulo the window modulus for each `t` in `reads`,
from one run of the recurrence with the given `cap`. Every entry of the
window is a coefficient, so reads at other states share the run. A read
outside the closure of the seed gives `nothing`. Requires `cap ≥ seed`,
`sum(cap) = d*n + H` and at least two support terms.
"""
function _harvey_window_values(
    window::_HarveyWindow{N},
    n::Int,
    cap::NTuple{N,Int},
    reads,
) where {N}
    (; support, coefficients, degree, p, modulus) = window
    d = degree
    seed = _harvey_window_seed(d, Val(N))
    states = NTuple{N,Int}[seed]
    index = Dict{NTuple{N,Int},Int}(seed => 1)
    # Row entries (j, c, α, β) contribute c (α + s β) times state j at step s.
    rows = Vector{Vector{Tuple{Int,Int,Int,Int}}}()
    loss = _ibm_vp_factorial(n, p)
    work = modulus * big(p)^loss
    # A state whose first coordinate at least d is at i is lowered by d*e_i;
    # the prefix bounds keep the closure inside the degree-H monomials.
    r = 1
    while r <= length(states)
        t = states[r]
        axis = findfirst(>=(d), t)::Int
        lower = ntuple(i -> i == axis ? t[i] - d : t[i], Val(N))
        row = Tuple{Int,Int,Int,Int}[]
        for (term, a) in enumerate(support)
            u = ntuple(i -> lower[i] + a[i], Val(N))
            all(i -> u[i] <= cap[i], 1:N) || continue
            j = get!(index, u) do
                push!(states, u)
                length(states)
            end
            push!(row, (j, term, cap[axis] - lower[axis] - a[axis], -a[axis]))
        end
        push!(rows, row)
        r += 1
    end
    values = Vector{BigInt}(undef, length(states))
    for (r, t) in enumerate(states)
        powers = ntuple(i -> cap[i] - t[i], Val(N))
        values[r] =
            all(k -> iszero(rem(k, d)), powers) ?
            _harvey_window_multinomial(window, n, map(k -> k ÷ d, powers), work) : big(0)
    end
    terms = [mod(c, work) for c in coefficients]
    final =
        work < big(2)^62 ?
        big.(_harvey_window_steps!(Int.(values), rows, Int.(terms), n, Int(work))) :
        _harvey_window_steps!(values, rows, terms, n, work)
    scale = big(p)^loss
    inverse = invmod(window.factorial_units[n+1] * powermod(big(d), n, modulus), modulus)
    return map(reads) do t
        any(i -> t[i] > cap[i], 1:N) && return big(0)
        j = get(index, t, 0)
        iszero(j) && return nothing
        quotient, remainder = divrem(final[j], scale)
        iszero(remainder) || error("Harvey window lost an exact factorial division")
        return mod(quotient * inverse, modulus)
    end
end

"""
Apply the step matrices with entries `c (α + s β)` for `s = 0, …, n-1` and
return the final vector. Word moduli below `2^62` keep every product in
`Int128`; larger moduli use in-place GMP arithmetic.
"""
function _harvey_window_steps!(values::Vector{Int}, rows, terms::Vector{Int}, n, work::Int)
    next = similar(values)
    for s = 0:(n-1)
        for (r, row) in enumerate(rows)
            accumulator = Int128(0)
            for (j, term, α, β) in row
                product = Int(rem(widemul(terms[term], values[j]), work))
                accumulator += widemul(product, α + s * β)
            end
            next[r] = Int(mod(accumulator, work))
        end
        values, next = next, values
    end
    return values
end

function _harvey_window_steps!(values::Vector{BigInt}, rows, terms::Vector{BigInt}, n, work)
    next = [BigInt() for _ in values]
    product, accumulator = BigInt(), BigInt()
    for s = 0:(n-1)
        for (r, row) in enumerate(rows)
            Base.GMP.MPZ.set_si!(accumulator, 0)
            for (j, term, α, β) in row
                Base.GMP.MPZ.mul!(product, terms[term], values[j])
                Base.GMP.MPZ.mul_si!(product, α + s * β)
                Base.GMP.MPZ.add!(accumulator, product)
            end
            Base.GMP.MPZ.fdiv_r!(next[r], accumulator, work)
        end
        values, next = next, values
    end
    return values
end
