"""
    PolynomialMatrixRecurrence(coefficients)

Store the full coefficient matrices of `M(y) = A₀ + A₁*y + ⋯ + Aᴰ*y^D`
in ascending order. The matrices must be square and share dimensions, modulus,
and a CPU modular matrix type.
"""
struct PolynomialMatrixRecurrence{M}
    coefficients::Vector{M}

    function PolynomialMatrixRecurrence(coefficients::AbstractVector{M}) where {M}
        M in (zzModMatrix, ZZModMatrix) ||
            throw(ArgumentError("polynomial recurrences require CPU modular matrices"))
        isempty(coefficients) &&
            throw(ArgumentError("a matrix polynomial requires a constant coefficient"))
        constant = first(coefficients)
        nrows(constant) == ncols(constant) ||
            throw(DimensionMismatch("matrix polynomial coefficients must be square"))
        all(A -> size(A) == size(constant), coefficients) ||
            throw(DimensionMismatch("matrix polynomial coefficients must share dimensions"))
        m = modulus(base_ring(constant))
        all(A -> modulus(base_ring(A)) == m, coefficients) ||
            throw(ArgumentError("matrix polynomial coefficients must share a modulus"))
        return new{M}(collect(coefficients))
    end
end

function evaluate_polynomial_matrix(recurrence::PolynomialMatrixRecurrence, y::Int)
    (iszero(y) || isone(length(recurrence.coefficients))) &&
        return deepcopy(first(recurrence.coefficients))
    value = zero(last(recurrence.coefficients))
    return _evaluate_polynomial_matrix!(value, recurrence, y)
end

function _evaluate_polynomial_matrix!(value, recurrence::PolynomialMatrixRecurrence, y::Int)
    coefficients = recurrence.coefficients
    point = value isa zzModMatrix ? data(base_ring(value)(y)) : y
    my_mul!(value, last(coefficients), point)
    my_add!(value, value, coefficients[end-1])
    for j = (length(coefficients)-2):-1:1
        my_mul!(value, value, point)
        my_add!(value, value, coefficients[j])
    end
    return value
end

"""
Apply the factors from stop down to start, reusing one matrix for Horner
evaluation. Use the constant coefficient directly when the index is zero.
"""
function _horner_prodeval_polynomial!(
    recurrence::PolynomialMatrixRecurrence,
    start::Int,
    stop::Int,
    g,
)
    start > stop && return g
    constant = first(recurrence.coefficients)
    scratch = _zero_reduction_vector(g)
    needs_evaluation = length(recurrence.coefficients) > 1 && !(start == stop == 0)
    evaluated = needs_evaluation ? zero(constant) : constant
    current = g
    for y = stop:-1:start
        factor =
            needs_evaluation && !iszero(y) ?
            _evaluate_polynomial_matrix!(evaluated, recurrence, y) : constant
        my_matvecmul!(scratch, factor, current)
        scratch, current = current, scratch
    end
    current === g || my_copy!(g, current)
    return g
end

"""
    finitediff_prodeval_polynomial!(recurrence, start, stop, g;
                                  use_gpu=false, linear_recurrence_algorithm=:finitediff)

Overwrite `g` with `M(start) * ⋯ * M(stop) * g`. Apply factors from `stop` down
to `start`, the order used by `finitediff_prodeval_linear!` on a nonempty
interval. An empty interval leaves `g` unchanged. The indices and interval
length must fit in an `Int`.

Initialize the differences of `M(stop - j)` at `j = 0` and advance by adding
the next higher difference to each lower one. This uses a fixed number of
matrix additions per step at fixed degree and requires only ring operations,
including over composite moduli. Use reduced `UInt` entries for `zzModMatrix`
and distinct initialized `ZZRingElem` entries for `ZZModMatrix`.
"""
function finitediff_prodeval_polynomial!(
    recurrence::PolynomialMatrixRecurrence,
    start::Integer,
    stop::Integer,
    g;
    use_gpu::Bool = false,
    linear_recurrence_algorithm::Symbol = :finitediff,
)
    use_gpu && throw(ArgumentError("polynomial recurrences require CPU execution"))
    linear_recurrence_algorithm === :finitediff ||
        throw(ArgumentError("polynomial recurrences require :finitediff evaluation"))
    start, stop = Int(start), Int(stop)
    start > stop && return g
    steps = Base.Checked.checked_add(Base.Checked.checked_sub(stop, start), 1)

    constant = first(recurrence.coefficients)
    length(g) == ncols(constant) || throw(
        DimensionMismatch("the recurrence vector must match the coefficient matrices"),
    )
    if constant isa zzModMatrix
        g isa Vector{UInt} ||
            throw(ArgumentError("word modulus recurrence vectors require UInt entries"))
        m = modulus(base_ring(constant))
        all(value -> value < m, g) ||
            throw(ArgumentError("word modulus recurrence vectors require reduced entries"))
        scratch = similar(g)
    else
        g isa Vector{ZZRingElem} && all(i -> isassigned(g, i), eachindex(g)) || throw(
            ArgumentError(
                "large modulus recurrence vectors require initialized ZZRingElem entries",
            ),
        )
        scratch = [ZZ(0) for _ in eachindex(g)]
    end
    isempty(g) && return g

    count = min(steps, length(recurrence.coefficients))
    differences = [evaluate_polynomial_matrix(recurrence, stop - j) for j = 0:(count-1)]
    for order = 1:(count-1)
        for i = count:-1:(order+1)
            my_sub!(differences[i], differences[i], differences[i-1])
        end
    end

    current = g
    for step = 1:steps
        my_matvecmul!(scratch, differences[1], current)
        scratch, current = current, scratch
        step == steps && break
        for i = 1:(count-1)
            my_add!(differences[i], differences[i], differences[i+1])
        end
    end
    current === g || my_copy!(g, current)
    return g
end
