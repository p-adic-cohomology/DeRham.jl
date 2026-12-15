"""
Compare the primitive cubic-surface Frobenius after a Tate twist modulo `p`.
"""
module CubicSurfaceFrobeniusExecutor

import Oscar
import ..Common
import ..DeRham
import ..ExampleCase
import ..ExecutionRecord
import ..ZetaCoefficientsExecutor

const INVARIANT_NAME = "cubic_surface_frobenius"
const EXPECTED_SOURCE = :lpoly

function validate_parameters(name::AbstractString, params::AbstractDict)
    Common.validate_common_parameters(name, params)
    for key in
        ("relative_precision", "series_precision", "algorithm_precision", "givefrobmat")
        haskey(params, key) &&
            error("execution record $(repr(name)): parameter $(repr(key)) is unsupported")
    end
    return nothing
end

function expected(example::ExampleCase, record::ExecutionRecord)
    model = example.variety["model"]
    if model["kind"] == "cyclic_cover"
        example.variety["dim"] == 2 &&
        length(model["base_vars"]) == 3 &&
        model["m"] == 3 &&
        all(monomial -> sum(monomial) == 3, model["branch_monomials"]) || throw(
            ArgumentError(
                "the cyclic model must be a cubic cover of P^2 branched over a cubic",
            ),
        )
        get(record.parameters, "precision_theorem", "auto") == "AKRPrecision" && throw(
            ArgumentError(
                "precision_theorem AKRPrecision requires a smooth projective hypersurface",
            ),
        )
        S = get(record.parameters, "S", nothing)
        if S isa AbstractVector && isempty(S)
            throw(
                ArgumentError(
                    "S=[] is unsupported for cyclic cubic surfaces. Select at least one variable.",
                ),
            )
        end
    else
        Common.validate_geometry(
            example,
            INVARIANT_NAME;
            model_kind = "projective_hypersurface",
            dimension = 2,
            variable_count = 4,
            degree = 3,
        )
    end
    coeffs = ZetaCoefficientsExecutor.expected(example, record)
    p = Common.resolve_prime(example, record)
    return mod.(BigInt.(DeRham.normalized_tate_twist(coeffs, p, 0)), p)
end

function execute(input, params::AbstractDict)
    kwargs = Common.parse_kwargs(params)
    f = input isa DeRham.CyclicCover ? DeRham.polynomial(input) : input
    p = Int(Oscar.characteristic(parent(f)))
    F = DeRham.frobenius_matrix_with_precision(input, 1; kwargs...)
    field = Oscar.GF(p)
    twisted =
        Oscar.map_entries(value -> field(Oscar.divexact(Oscar.lift(Oscar.ZZ, value), p)), F)
    ring, _ = Oscar.polynomial_ring(field, :T)
    polynomial = Oscar.charpoly(ring, twisted)
    return [Oscar.lift(Oscar.ZZ, Oscar.coeff(polynomial, i)) for i = 0:Oscar.ncols(F)]
end

normalize(raw) = BigInt.(raw)
compare(expected::Vector{BigInt}, actual::Vector{BigInt}) = expected == actual

end
