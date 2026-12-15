"""
Executor for degree-two domino types stored in invariant notes.
"""
module DominoU02TypeExecutor

import ..DeRham
import ..ExampleCase
import ..ExecutionRecord
import ..Common
import Oscar

const INVARIANT_NAME = "domino_u02_type"
const EXPECTED_SOURCE = :notes

function validate_parameters(name::AbstractString, params::AbstractDict)
    all(==("pole_one_shear"), keys(params)) ||
        error("execution record $(repr(name)) accepts only the pole_one_shear parameter")
    get(params, "pole_one_shear", false) isa Bool ||
        error("execution record $(repr(name)) requires a boolean pole_one_shear")
    return nothing
end

function expected(example::ExampleCase, record::ExecutionRecord)
    Common.validate_geometry(
        example,
        INVARIANT_NAME;
        model_kind = "projective_hypersurface",
        dimension = 2,
        variable_count = 4,
    )
    variety = example.variety
    get(variety["coeff_domain"], "kind", nothing) == "integer" || error(
        "example $(repr(example.id)): domino_u02_type only supports integer coefficients",
    )
    factors = variety["non_middle_factors"]
    get(factors, "kind", nothing) == "projective_lefschetz" || error(
        "example $(repr(example.id)): domino_u02_type requires projective_lefschetz factors",
    )
    get(factors, "middle_factor_content", nothing) == "primitive" || error(
        "example $(repr(example.id)): domino_u02_type requires a primitive middle factor",
    )
    p = Common.resolve_prime(example, record)
    p > 2 && DeRham.is_prime(p) || error(
        "example $(repr(example.id)): domino_u02_type requires an odd prime field, got p=$p",
    )
    f = Common.build_input(example, record)
    d = Oscar.total_degree(f)
    d >= 2 && Oscar.is_homogeneous(f) || error(
        "example $(repr(example.id)): domino_u02_type requires a homogeneous polynomial of degree at least two",
    )
    iszero(rem(d, p)) && error(
        "example $(repr(example.id)): domino_u02_type requires degree prime to p=$p, got d=$d",
    )
    hodge_numbers = DeRham.hodge_polygon(3, d).slopelengths
    get(record.parameters, "pole_one_shear", false) &&
        hodge_numbers[1] < 2 &&
        error(
            "example $(repr(example.id)): pole_one_shear requires two pole-order-one vectors",
        )

    coeffs = Common.stored_lpoly_descending(example, record)
    rank = sum(hodge_numbers)
    length(coeffs) == rank + 1 && !iszero(first(coeffs)) ||
        error("example $(repr(example.id)): primitive L-polynomial must have degree $rank")
    all(isone, DeRham.newton_polygon(coeffs, p).slopes) ||
        error("example $(repr(example.id)) must have pure slope-one H²")
    return normalize(Common.notes_invariant_value(example, p, INVARIANT_NAME))
end

function execute(f, params::AbstractDict)
    basis = nothing
    if get(params, "pole_one_shear", false)
        basis = DeRham.get_basis_of_cohomology(f)
        indices = findall(b -> b[2] == 1, basis)
        length(indices) >= 2 || error("pole_one_shear requires two pole-order-one vectors")
        i, j = indices[1:2]
        basis[i] = [basis[i][1] + basis[j][1], 1]
    end
    return DeRham.domino_u02_type(f; basis)
end

function normalize(raw)
    raw isa AbstractVector &&
    all(x -> x isa Integer && !(x isa Bool) && x > 0, raw) &&
    issorted(raw) ||
        error("domino_u02_type must be a nondecreasing sequence of positive integers")
    return Int[x for x in raw]
end

compare(expected, actual) = expected == actual

end
