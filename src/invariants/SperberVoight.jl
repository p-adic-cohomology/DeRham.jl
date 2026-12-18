"""
    sperber_voight_frobenius_matrix(f; algorithm_precision, series_precision = nothing,
                                   cartier_method = :auto)

Compute the experimental projective Sperber–Voight Cartier matrix of a smooth
homogeneous form over an odd prime field with characteristic prime to its
degree. Return `(; matrix, basis)`. Columns give images of the basis monomials
`W^h x^μ`, represented by their positive exponent tuples `μ`, with
`h = sum(μ) ÷ total_degree(f)`. The matrix represents `α` in the
`W = πw` normalization, so `det(1 - T*α) = P(p*T)` for the primitive
projective factor `P`.

`algorithm_precision` gives the working modulus `p^algorithm_precision`.
`series_precision` is the last retained output pole. Its default uses the
linear splitting bound. A smaller explicit value computes the corresponding
truncation and can omit terms visible at the working modulus.

`cartier_method = :residue_classes` enumerates the support congruence classes
and `:grouped` uses the grouped polynomial powers. The default `:auto` uses
residue classes when the support matrix has at most one free residue index.
The experimental opt-in `:powered_faces` uses a common series and needs smooth coordinate sections and automatic truncation.
"""
function sperber_voight_frobenius_matrix(
    f::MPolyRingElem;
    algorithm_precision::Integer,
    series_precision::Union{Nothing,Integer} = nothing,
    cartier_method::Symbol = :auto,
)
    cartier_method in (:auto, :residue_classes, :grouped, :powered_faces) || throw(
        ArgumentError(
            "cartier_method must be :auto, :residue_classes, :grouped, or :powered_faces",
        ),
    )
    K = base_ring(parent(f))
    K isa Oscar.FinField && Oscar.degree(K) == 1 ||
        throw(ArgumentError("expected a polynomial over a prime field"))
    characteristic_value = BigInt(characteristic(K))
    3 <= characteristic_value <= typemax(Int) ||
        throw(ArgumentError("expected an odd prime characteristic in Int range"))
    p = Int(characteristic_value)
    N = nvars(parent(f))
    !iszero(f) && is_homogeneous(f) && N >= 2 || throw(
        ArgumentError("expected a nonzero homogeneous form in at least two variables"),
    )
    d = total_degree(f)
    d >= 2 && !iszero(rem(d, p)) ||
        throw(ArgumentError("expected degree at least two and prime to the characteristic"))
    0 < algorithm_precision <= typemax(Int) ||
        throw(ArgumentError("algorithm_precision must be a positive Int"))
    digits = Int(algorithm_precision)
    cartier_method === :powered_faces &&
        return _sv_powered_checked(f, p, N, d, digits, series_precision)
    top =
        isnothing(series_precision) ? _sperber_voight_last_pole(p, digits) :
        series_precision
    0 <= top && d * max(big(N), big(p) * top) < typemax(Int) || throw(
        ArgumentError("series_precision must be nonnegative with exponents in Int range"),
    )
    last = Int(top)

    lifted = _sperber_voight_lift(f, p, digits)
    setup = _sperber_voight_reduction(lifted, p, digits, Val(N))
    rank = length(setup.basis)
    A = zero_matrix(base_ring(parent(lifted)), rank, rank)
    if rank > 0 && last >= cld(div(sum(first(setup.basis)), d), p)
        _sperber_voight_columns!(A, f, lifted, p, digits, last, setup, cartier_method)
    end
    return (; matrix = A, basis = setup.basis)
end

sperber_voight_frobenius_matrix(X::ProjectiveHypersurface; kwargs...) =
    sperber_voight_frobenius_matrix(polynomial(X); kwargs...)
