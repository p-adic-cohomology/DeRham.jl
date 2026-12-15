"""
    artin_invariant(f::MPolyRingElem; basis=nothing, generalized=false, kwargs...)
    artin_invariant(F)

Compute the Artin invariant ``σ`` of a supersingular quartic K3 surface from
its Frobenius matrix modulo ``p²``. The computation uses linear algebra over
``𝔽_p`` on primitive ``H²``. The matrix method returns a plain `Int`; the
polynomial method returns a plain `Int` on success, or `false` if its Frobenius
computation rejects the polynomial as non-smooth.

Supersingularity is a precondition and is not checked. A non-supersingular
input, such as an ordinary quartic, can produce an incorrect value or an
assertion error. The polynomial method requires a homogeneous quartic in four
variables over the prime field ``𝔽_p`` for an odd prime. It computes the
Frobenius matrix with relative precision `[0, 1, 2]`. The optional `basis`
supplies the Hodge block dimensions. Remaining keyword arguments go to
`frobenius_matrix_with_precision`. It returns `false` if that computation
rejects the polynomial as non-smooth.

With `generalized=true`, return the degree of the domino from
[`domino_u02_type`](@ref), with the hypotheses of its polynomial method.

The matrix method requires a 21×21 Frobenius matrix computed with relative
precision at least `[0, 1, 2]` in the chosen pole-order basis. That request
provides the precision needed by the columns used in this computation. The
matrix-level method assumes this contract and does not carry or check precision
metadata. Its first column must be divisible by ``p²`` in the chosen pole-order
basis.

The algorithm is from forthcoming work of Bhamidipati, Broe, Garzella, Nair,
Pagano, and Zhang.

# Examples

A supersingular quartic over ``𝔽_3`` with Artin invariant 2:

```jldoctest
julia> R, (x, y, z, w) = polynomial_ring(GF(3), ["x", "y", "z", "w"]);

julia> f = x^4 + y^3*z + y*z^3 + x*y^2*w + w^4;

julia> DeRham.artin_invariant(f)
2
```
"""
function artin_invariant(F::Union{MatElem,AbstractMatrix})
    @assert size(F) == (21, 21)
    F = _as_frobenius_matrix(F)

    base_modulus = modulus(base_ring(F))
    factors = factor(ZZ(base_modulus))
    @assert length(factors) == 1
    p, _ = first(factors)
    @assert p > 2

    precision_modulus = p^2
    R, _ = residue_ring(ZZ, precision_modulus)
    F_mod_p2 = map_entries(entry -> R(lift(ZZ, entry)), F)
    A = map_entries(entry -> lift(ZZ, entry), F_mod_p2)
    @assert all(iszero(A[row, 1]) for row = 1:21)

    Fp = GF(Int(p))
    Abar = map_entries(Fp, A)
    @assert rank(Abar) == 1
    @assert iszero(Abar * Abar)

    _, K = nullspace(Abar)
    @assert ncols(K) == 20
    @assert 21 - ncols(K) == 1

    K_integer = map_entries(ZZ, lift.(Ref(ZZ), K))
    B_integer = A * K_integer
    @assert all(iszero(mod(B_integer[row, column], p)) for row = 1:21, column = 1:20)
    B = map_entries(Fp, divexact.(B_integer, p))

    previous_basis = K
    previous_colength = 1
    for level = 2:22
        @assert rank(hcat(previous_basis, Abar)) == ncols(previous_basis)

        current_basis = _artin_invariant_preimage(K, B, previous_basis)
        @assert rank(hcat(previous_basis, current_basis)) == ncols(previous_basis)

        current_colength = 21 - ncols(current_basis)
        if current_colength == previous_colength
            return previous_colength
        elseif current_colength == previous_colength + 1
            previous_basis = current_basis
            previous_colength = current_colength
        else
            error(
                "artin_invariant: unexpected colength at level $level: " *
                "got $current_colength after $previous_colength; expected " *
                "stabilization or an increase by one",
            )
        end
    end

    error("artin_invariant: filtration did not stabilize")
end

function _artin_invariant_preimage(K::MatElem, B::MatElem, target::MatElem)
    _, annihilator = nullspace(transpose(target))
    constraints = transpose(annihilator) * B
    _, coefficients = nullspace(constraints)
    return K * coefficients
end

function artin_invariant(
    f::MPolyRingElem;
    basis = nothing,
    generalized::Bool = false,
    kwargs...,
)
    if generalized
        types = domino_u02_type(f; basis, kwargs...)
        types === false && return false
        return sum(types)
    end

    @assert total_degree(f) == 4
    @assert is_homogeneous(f)
    @assert nvars(parent(f)) == 4

    p = characteristic(parent(f))
    @assert p > 2
    @assert is_prime(p)
    @assert Oscar.order(coefficient_ring(parent(f))) == p

    cohomology_basis = basis === nothing ? get_basis_of_cohomology(f) : basis
    relative_precision = [0, 1, 2]
    F = frobenius_matrix_with_precision(
        f,
        relative_precision;
        basis = cohomology_basis,
        kwargs...,
    )
    F === false && return false
    return artin_invariant(F)
end

"""
    domino_u02_type(F, p_g::Integer)

Return the nondecreasing type sequence of the degree-two domino `U_X^{0,2}`
of a Mazur–Ogus variety with pure slope-one `H²`. Each entry occurs with its
multiplicity. The zero domino returns `Int[]`.

Supply the matrix of Frobenius on the integral crystalline lattice over the
prime field `𝔽_p` and `p_g = dim H²(X, 𝒪_X)`. The caller is responsible for
the lattice and slope hypotheses. Use an Oscar matrix over `ℤ/p^k`, or a
Julia matrix of elements of that ring, with every entry known modulo
`p^(p_g + 1)` and `k ≥ p_g + 1`. The residue-ring modulus is checked. The
filtration is computed on the lattice modulo `p^p_g`, using the domino's
dimension `p_g` as an upper bound for its `p`-exponent.
"""
function domino_u02_type(F::Union{MatElem,AbstractMatrix}, p_g::Integer)
    n, m = size(F)
    n == m || throw(ArgumentError("F must be square"))
    0 <= p_g <= n ||
        throw(ArgumentError("p_g must be between zero and the rank of the lattice"))
    p_g = Int(p_g)
    F isa AbstractMatrix &&
        isempty(F) &&
        throw(ArgumentError("use an Oscar residue matrix to supply the ring of an empty F"))
    if F isa AbstractMatrix && (firstindex(F, 1) != 1 || firstindex(F, 2) != 1)
        rows = firstindex(F, 1):lastindex(F, 1)
        columns = firstindex(F, 2):lastindex(F, 2)
        F = [F[row, column] for row in rows, column in columns]
    end
    F = _as_frobenius_matrix(F)
    ring = base_ring(F)
    ring isa Union{Oscar.zzModRing,Oscar.ZZModRing} ||
        throw(ArgumentError("F must have coefficients in an integer residue ring"))

    factors = factor(ZZ(modulus(ring)))
    length(factors) == 1 || throw(ArgumentError("the modulus of F must be a prime power"))
    p, precision = first(factors)
    precision > p_g || throw(ArgumentError("F must be known modulo p^(p_g + 1)"))
    n == 0 && return Int[]

    lattice_modulus = p^p_g
    frobenius_modulus = p * lattice_modulus
    frobenius_rows = transpose(map_entries(x -> mod(lift(ZZ, x), frobenius_modulus), F))
    ambient_basis = identity_matrix(ZZ, n)
    precision_basis = lattice_modulus * ambient_basis
    zero_block = zero_matrix(ZZ, n, n)
    preimage_indices = (n+1):2n

    lattice_basis = ambient_basis
    types = Int[]
    colength = 0
    previous_increase = p_g
    level = 1
    while true
        generators =
            vcat(hcat(frobenius_rows, ambient_basis), hcat(p * lattice_basis, zero_block))
        normal_form = hnf(generators)
        lattice_basis = normal_form[preimage_indices, preimage_indices]
        enlarged_basis = hnf(vcat(lattice_basis, precision_basis))[1:n, :]
        enlarged_basis == lattice_basis ||
            throw(ArgumentError("the Frobenius filtration exceeds the p^p_g lattice bound"))

        new_colength = sum(valuation(lattice_basis[i, i], p) for i = 1:n)
        increase = new_colength - colength
        if level == 1 && increase != p_g
            throw(ArgumentError("F has rank $increase modulo p, expected p_g = $p_g"))
        end
        0 <= increase <= previous_increase || throw(
            ArgumentError("the Frobenius filtration has inconsistent colength increments"),
        )
        append!(types, Iterators.repeated(level - 1, previous_increase - increase))
        iszero(increase) && return types

        colength = new_colength
        previous_increase = increase
        level += 1
    end
end

"""
    domino_u02_type(f::MPolyRingElem; basis=nothing, kwargs...)

Compute the domino type of the smooth surface defined by a homogeneous
polynomial in four variables over `𝔽_p`, for `p ≥ 3` and degree `d ≥ 2`
prime to `p`. Pure slope-one `H²` is a caller precondition. Return `false`
for a nonsmooth surface.

The optional pole-order cohomology `basis` supplies the Hodge block dimensions.
The method takes `p_g` from pole order one and requests enough precision in
each block for the matrix method. It controls the precision plan and the
matrix return type. Reduction options are forwarded to
[`frobenius_matrix_with_precision`](@ref). Experimental options have
uncertified precision.
"""
function domino_u02_type(f::MPolyRingElem; basis = nothing, kwargs...)
    ring = parent(f)
    d = total_degree(f)
    nvars(ring) == 4 && is_homogeneous(f) && d >= 2 || throw(
        ArgumentError("f must be homogeneous of degree at least two in four variables"),
    )
    field = coefficient_ring(ring)
    p = characteristic(field)
    field isa Oscar.FinField && p >= 3 && Oscar.order(field) == p || throw(
        ArgumentError("f must be over a prime field of characteristic at least three"),
    )
    iszero(rem(d, p)) && throw(ArgumentError("the degree of f must be prime to p"))
    for option in (
        :precision_info,
        :givefrobmat,
        :relative_precision,
        :series_precision,
        :algorithm_precision,
    )
        haskey(kwargs, option) &&
            throw(ArgumentError("domino_u02_type reserves the Frobenius option `$option`"))
    end
    check_smoothness(f) || return false

    cohomology_basis = basis === nothing ? get_basis_of_cohomology(f) : basis
    pole_counts = reverse(_hodge_polygon(cohomology_basis, 3).slopelengths)
    p_g = first(pole_counts)
    relative_precision =
        [iszero(pole_counts[m]) ? 0 : max(0, p_g + 1 - (3 - m)) for m = 1:3]
    F = frobenius_matrix_with_precision(
        f,
        relative_precision;
        basis = cohomology_basis,
        kwargs...,
    )
    F === false && return false
    return domino_u02_type(F, p_g)
end

"""
    artin_invariant(F, p_g::Integer)

Return the degree of the degree-two domino, the sum of the entries returned
by [`domino_u02_type(F, p_g)`](@ref domino_u02_type). The zero domino has
degree zero. This overload uses the same lattice and precision contract as
`domino_u02_type`.
"""
function artin_invariant(F::Union{MatElem,AbstractMatrix}, p_g::Integer)
    return sum(domino_u02_type(F, p_g))
end
