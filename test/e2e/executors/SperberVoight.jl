"""
Compare the projective Cartier characteristic polynomial with the stored
primitive factor evaluated at `p*T`, modulo the working power of `p`.
"""
module SperberVoightExecutor

import ..DeRham
import ..ExampleCase
import ..ExecutionRecord
import ..Common
import Oscar

const INVARIANT_NAME = "sperber_voight_frobenius"
const EXPECTED_SOURCE = :lpoly

function validate_parameters(name::AbstractString, params::AbstractDict)
    all(
        key -> key in ("algorithm", "algorithm_precision", "cartier_method"),
        keys(params),
    ) || error("execution record $(repr(name)): unsupported Sperber–Voight parameter")
    get(params, "algorithm", nothing) == "sperber_voight" ||
        error("execution record $(repr(name)): expected algorithm sperber_voight")
    digits = get(params, "algorithm_precision", nothing)
    digits isa Int && digits >= 2 ||
        error("execution record $(repr(name)): algorithm_precision must be at least two")
    get(params, "cartier_method", "auto") in
    ("auto", "residue_classes", "grouped", "harvey_window") ||
        error("execution record $(repr(name)): unsupported cartier_method")
    return nothing
end

function expected(example::ExampleCase, record::ExecutionRecord)
    variety = example.variety
    variety["model"]["kind"] in ("plane_curve", "projective_hypersurface") ||
        error("example $(repr(example.id)): expected a projective hypersurface")
    variety["coeff_domain"]["kind"] == "integer" ||
        error("example $(repr(example.id)): expected an integral defining model")
    factors = variety["non_middle_factors"]
    content = factors["middle_factor_content"]
    primitive_factor =
        content == "primitive" || (content == "full" && isodd(variety["dim"]))
    factors["kind"] == "projective_lefschetz" && primitive_factor ||
        error("example $(repr(example.id)): expected a primitive projective factor")
    p = big(Common.resolve_prime(example, record))
    modulus = p^record.parameters["algorithm_precision"]
    coefficients = reverse(Common.stored_lpoly_descending(example, record))
    return [mod(c * p^(i-1), modulus) for (i, c) in enumerate(coefficients)]
end

function execute(f, params::AbstractDict)
    (; matrix) = DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = params["algorithm_precision"],
        cartier_method = Symbol(get(params, "cartier_method", "auto")),
    )
    modulus = BigInt(Oscar.modulus(Oscar.base_ring(matrix)))
    rank = Oscar.nrows(matrix)
    entries = [Oscar.lift(Oscar.ZZ, matrix[i, j]) for i = 1:rank for j = 1:rank]
    integral_matrix = Oscar.matrix(Oscar.ZZ, rank, rank, entries)
    P, _ = Oscar.polynomial_ring(Oscar.ZZ, "T"; cached = false)
    return (; polynomial = Oscar.charpoly(P, integral_matrix), rank, modulus)
end

function normalize(raw)
    (; polynomial, rank, modulus) = raw
    return [mod(BigInt(Oscar.coeff(polynomial, rank-i)), modulus) for i = 0:rank]
end

compare(expected, actual) = expected == actual

end
