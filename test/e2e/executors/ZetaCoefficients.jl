"""
Executor for zeta-coefficient records.
"""
module ZetaCoefficientsExecutor

import ..DeRham
import ..ExampleCase
import ..ExecutionRecord
import ..Common

const SUPPORTED_MODEL_KINDS = Set([
    "plane_curve",
    "projective_hypersurface",
    "hyperelliptic",
    "double_cover_P2",
    "cyclic_cover",
])
const INVARIANT_NAME = "zeta_coefficients"
const EXPECTED_SOURCE = :lpoly

validate_parameters(name::AbstractString, params::AbstractDict) =
    Common.validate_common_parameters(name, params)

function _projective_precision_override(kwargs)
    has_algorithm_precision = haskey(kwargs, :algorithm_precision)
    has_relative_precision = haskey(kwargs, :relative_precision)
    has_series_precision = haskey(kwargs, :series_precision)
    if has_algorithm_precision
        algorithm = get(kwargs, :algorithm, :default)
        algorithm in (:akr, :akr_naive, :akr_levelbylevel) || throw(
            ArgumentError(
                "projective zeta records can override algorithm_precision only for AKR",
            ),
        )
        (has_relative_precision || has_series_precision) && throw(
            ArgumentError(
                "projective zeta records with algorithm_precision use automatic relative and series precisions",
            ),
        )
        kwargs[:algorithm_precision] > 0 ||
            throw(ArgumentError("projective AKR algorithm_precision must be positive"))
        return :algorithm_precision
    end

    if has_relative_precision &&
       !has_series_precision &&
       haskey(kwargs, :dense_reduction) &&
       haskey(kwargs, :handoff_pole_order)
        return :relative_precision
    end

    (has_relative_precision || has_series_precision) && throw(
        ArgumentError(
            "projective zeta records only accept the AKR algorithm_precision override or relative_precision with an explicit dense handoff",
        ),
    )
    return nothing
end

function expected(example::ExampleCase, record::ExecutionRecord)
    variety = example.variety
    model = variety["model"]
    kind = model["kind"]
    kind in SUPPORTED_MODEL_KINDS || error(
        "example $(repr(example.id)): zeta_coefficients does not support model.kind $(repr(kind))",
    )
    get(variety["coeff_domain"], "kind", nothing) == "integer" || error(
        "example $(repr(example.id)): zeta_coefficients only supports coeff_domain.kind == \"integer\"",
    )
    nmf = variety["non_middle_factors"]
    get(nmf, "kind", nothing) == "projective_lefschetz" ||
        error("example $(repr(example.id)): unsupported non_middle_factors $(nmf)")
    middle_factor_content = get(nmf, "middle_factor_content", nothing)
    dimension = get(variety, "dim", nothing)
    supported_content =
        middle_factor_content == "primitive" ||
        (dimension isa Integer && isodd(dimension) && middle_factor_content == "full")
    supported_content || error(
        "example $(repr(example.id)): DeRham.zeta_coefficients returns the primitive middle factor; got middle_factor_content=$(repr(middle_factor_content)) for dim=$(repr(dimension))",
    )
    if kind in ("plane_curve", "projective_hypersurface")
        _projective_precision_override(Common.parse_kwargs(record.parameters))
    else
        algorithm = get(record.parameters, "algorithm", "default")
        DeRham._supports_reduction_algorithm(DeRham.CyclicCover, Symbol(algorithm)) ||
            throw(ArgumentError("algorithm $algorithm is unsupported for cyclic covers"))
        S = get(record.parameters, "S", nothing)
        if kind == "cyclic_cover" && model["m"] > 2 && S isa AbstractVector && isempty(S)
            throw(
                ArgumentError(
                    "S=[] is unsupported for cyclic covers of degree greater than 2. Select at least one variable.",
                ),
            )
        end
    end

    return Common.stored_lpoly_descending(example, record)
end

function execute(F, params::AbstractDict)
    kwargs = Common.parse_kwargs(params)
    F isa DeRham.CyclicCover && return DeRham.zeta_coefficients(F; kwargs...)

    precision_override = _projective_precision_override(kwargs)
    if precision_override === nothing
        return DeRham.zeta_coefficients(F; kwargs...)
    elseif precision_override === :relative_precision
        relative_precision = pop!(kwargs, :relative_precision)
        return DeRham.zeta_coefficients_with_precision(F, relative_precision; kwargs...)
    end

    algorithm_precision = pop!(kwargs, :algorithm_precision)::Int
    hodge_polygon, relative_precision, series_precision, _ =
        DeRham.calculate_precision_information(F)
    return Base.invokelatest(
        DeRham.zeta_coefficients_with_precision,
        F,
        hodge_polygon.slopelengths,
        relative_precision,
        series_precision,
        algorithm_precision;
        kwargs...,
    )
end

normalize(raw) = BigInt.(raw)

compare(expected::Vector{BigInt}, actual::Vector{BigInt}) = expected == actual

end # module ZetaCoefficientsExecutor
