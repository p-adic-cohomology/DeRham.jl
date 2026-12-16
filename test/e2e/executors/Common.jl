"""
Shared example, record, and capability helpers for E2E executors.
"""
module Common

using CUDA: CUDA
using JSON
using Oscar
import ..DeRham
import ..ExampleCase
import ..ExecutionRecord

_to_bigint(c::Bool) = error("boolean values are not valid integer coefficients")
_to_bigint(c::Integer) = BigInt(c)
_to_bigint(c::AbstractString) = parse(BigInt, c)

const COMMON_PARAMETERS = Set([
    "S",
    "verbose",
    "changef",
    "givefrobmat",
    "algorithm",
    "controlled_reduction_method",
    "dense_reduction",
    "handoff_pole_order",
    "handoff_source_order",
    "termorder",
    "vars_reversed",
    "fastevaluation",
    "always_use_bigints",
    "use_gpu",
    "use_threads",
    "linear_recurrence_algorithm",
    "sqrt_linear_recurrence_min_length",
    "relative_precision",
    "series_precision",
    "algorithm_precision",
    "precision_theorem",
])
const PRECISION_THEOREMS = Dict{String,Union{Symbol,DeRham.PrecisionTheorem}}(
    "auto" => :auto,
    "AKRPrecision" => DeRham.AKRPrecision(),
    "AKRToricPrecision" => DeRham.AKRToricPrecision(),
    "CostaPrecision" => DeRham.CostaPrecision(),
)
const COMMON_ALGORITHMS = Set([
    "default",
    "depthfirst",
    "varbyvar",
    "pchunk",
    "akr",
    "akr_naive",
    "akr_levelbylevel",
    "supportcone",
])
const COMMON_BOOLEAN_PARAMETERS = Set([
    "changef",
    "givefrobmat",
    "vars_reversed",
    "fastevaluation",
    "always_use_bigints",
    "use_gpu",
    "use_threads",
])

function validate_common_parameters(name::AbstractString, params::AbstractDict)
    for key in keys(params)
        key in COMMON_PARAMETERS ||
            error("execution record $(repr(name)): unknown parameter $(repr(key))")
    end
    if haskey(params, "algorithm")
        params["algorithm"] isa AbstractString &&
        params["algorithm"] in COMMON_ALGORITHMS || error(
            "execution record $(repr(name)): unknown algorithm $(repr(get(params, "algorithm", nothing)))",
        )
    end
    if haskey(params, "controlled_reduction_method")
        method = params["controlled_reduction_method"]
        method isa AbstractString && method in ("auto", "Ssmooth", "nondegenerate") ||
            error(
                "execution record $(repr(name)): controlled_reduction_method must be a string naming auto, Ssmooth, or nondegenerate",
            )
    end
    if haskey(params, "dense_reduction")
        value = params["dense_reduction"]
        value isa AbstractString && value in ("akr", "akr_naive", "akr_levelbylevel") ||
            error(
                "execution record $(repr(name)): dense_reduction must be a string naming akr, akr_naive, or akr_levelbylevel",
            )
    end
    if haskey(params, "handoff_pole_order")
        value = params["handoff_pole_order"]
        value isa Integer && !(value isa Bool) ||
            error("execution record $(repr(name)): handoff_pole_order must be an integer")
        source_order = get(params, "handoff_source_order", nothing)
        source_order isa Integer &&
        !(source_order isa Bool) &&
        1 <= source_order <= typemax(Int) || error(
            "execution record $(repr(name)): an explicit handoff_pole_order requires a positive integer handoff_source_order",
        )
    elseif haskey(params, "handoff_source_order")
        error(
            "execution record $(repr(name)): handoff_source_order requires handoff_pole_order",
        )
    end
    if haskey(params, "dense_reduction") || haskey(params, "handoff_pole_order")
        algorithm = Symbol(get(params, "algorithm", "default"))
        method =
            haskey(params, "dense_reduction") ? Symbol(params["dense_reduction"]) : nothing
        order = get(params, "handoff_pole_order", nothing)
        try
            DeRham._resolve_dense_reduction_options(algorithm, method, order)
        catch err
            err isa ArgumentError || rethrow()
            error("execution record $(repr(name)): $(err.msg)")
        end
    end
    if haskey(params, "termorder") && !(params["termorder"] isa AbstractString)
        error("execution record $(repr(name)): termorder must be a string")
    end
    if haskey(params, "linear_recurrence_algorithm")
        value = params["linear_recurrence_algorithm"]
        value isa AbstractString && value in ("finitediff", "sqrt") || error(
            "execution record $(repr(name)): linear_recurrence_algorithm must be \"finitediff\" or \"sqrt\"",
        )
    end
    if haskey(params, "sqrt_linear_recurrence_min_length")
        value = params["sqrt_linear_recurrence_min_length"]
        value isa Integer && !(value isa Bool) && value > 0 || error(
            "execution record $(repr(name)): sqrt_linear_recurrence_min_length must be a positive integer",
        )
    end
    if haskey(params, "verbose")
        value = params["verbose"]
        value isa Integer && !(value isa Bool) ||
            error("execution record $(repr(name)): verbose must be an integer")
    end
    for key in COMMON_BOOLEAN_PARAMETERS
        if haskey(params, key) && !(params[key] isa Bool)
            error(
                "execution record $(repr(name)): parameter $(repr(key)) must be a boolean",
            )
        end
    end
    if haskey(params, "S")
        values = params["S"]
        valid_s =
            values isa AbstractVector &&
            all(value -> value isa Integer && !(value isa Bool), values)
        if !valid_s
            error("execution record $(repr(name)): S must be an array of integers")
        end
    end
    for key in ("relative_precision", "series_precision")
        if haskey(params, key)
            value = params[key]
            valid_scalar = value isa Integer && !(value isa Bool)
            valid_array =
                value isa AbstractVector &&
                all(entry -> entry isa Integer && !(entry isa Bool), value)
            valid_scalar ||
                valid_array ||
                error(
                    "execution record $(repr(name)): $(key) must be an integer or an array of integers",
                )
        end
    end
    if haskey(params, "algorithm_precision")
        value = params["algorithm_precision"]
        value isa Integer && !(value isa Bool) ||
            error("execution record $(repr(name)): algorithm_precision must be an integer")
    end
    if haskey(params, "precision_theorem")
        theorem = params["precision_theorem"]
        theorem isa AbstractString && haskey(PRECISION_THEOREMS, theorem) || error(
            "execution record $(repr(name)): precision_theorem must name auto, AKRPrecision, AKRToricPrecision, or CostaPrecision",
        )
        if theorem != "auto" &&
           (haskey(params, "series_precision") || haskey(params, "algorithm_precision"))
            error(
                "execution record $(repr(name)): precision_theorem cannot be combined with series_precision or algorithm_precision",
            )
        end
    end
    return nothing
end

function result_prime(result)
    result isa AbstractDict || error("result entry must be an object")
    haskey(result, "p") || error("result entry is missing prime key 'p'")
    raw_prime = result["p"]
    (raw_prime isa Integer || raw_prime isa AbstractString) && !(raw_prime isa Bool) ||
        error("result p must be a non-boolean integer or decimal string")
    p = _to_bigint(raw_prime)
    p > 1 && DeRham.is_prime(p) || error("result p=$(p) must be prime")
    return p
end

function _find_result(example::ExampleCase, p::Integer)
    matches = [r for r in example.results if _to_bigint(r["p"]) == BigInt(p)]
    isempty(matches) && error("example $(repr(example.id)) has no result for p=$(p)")
    length(matches) > 1 &&
        error("example $(repr(example.id)) has more than one result for p=$(p)")
    return matches[1]
end

function resolve_prime(example::ExampleCase, record::ExecutionRecord)
    if record.p !== nothing
        return record.p
    end
    length(example.results) == 1 || error(
        "execution record $(repr(record.name)) references example $(repr(example.id)), which has $(length(example.results)) results; 'p' is required to disambiguate",
    )
    return Int(_to_bigint(example.results[1]["p"]))
end

function stored_lpoly_descending(example::ExampleCase, record::ExecutionRecord)
    p = resolve_prime(example, record)
    result = _find_result(example, p)
    haskey(result, "Lpoly") || error(
        "example $(repr(example.id)), p=$(p): zeta_coefficients requires a Lpoly result, got keys $(collect(keys(result)))",
    )
    lpoly = result["Lpoly"]
    lpoly isa AbstractDict ||
        error("example $(repr(example.id)), p=$(p): Lpoly must be an object")
    haskey(lpoly, "coeffs_asc") ||
        error("example $(repr(example.id)), p=$(p): Lpoly is missing coeffs_asc")
    raw_coeffs = lpoly["coeffs_asc"]
    raw_coeffs isa AbstractVector ||
        error("example $(repr(example.id)), p=$(p): Lpoly.coeffs_asc must be an array")
    coeffs_asc = _to_bigint.(raw_coeffs)
    isempty(coeffs_asc) &&
        error("example $(repr(example.id)), p=$(p): Lpoly.coeffs_asc must be nonempty")
    if coeffs_asc[1] != 1
        if coeffs_asc[end] == 1
            error(
                "example $(repr(example.id)), p=$(p): coefficient-orientation mistake — " *
                "Lpoly.coeffs_asc looks reversed (descending); the schema requires ascending order with coeffs_asc[1] == 1",
            )
        else
            error(
                "example $(repr(example.id)), p=$(p): invalid Lpoly — coeffs_asc[1] must equal 1, got $(coeffs_asc[1])",
            )
        end
    end
    return reverse(coeffs_asc)
end

function validate_geometry(
    example::ExampleCase,
    invariant::AbstractString;
    model_kind = nothing,
    dimension = nothing,
    variable_count = nothing,
    degree = nothing,
)
    variety = example.variety
    model = variety["model"]
    kind = get(model, "kind", nothing)
    kind in ("plane_curve", "projective_hypersurface") || error(
        "example $(repr(example.id)): $(invariant) does not support model.kind $(repr(kind))",
    )
    if dimension !== nothing && get(variety, "dim", nothing) != dimension
        error(
            "example $(repr(example.id)): $(invariant) requires dimension $(dimension), got $(repr(get(variety, "dim", nothing)))",
        )
    end
    model_kind !== nothing &&
        kind != model_kind &&
        error(
            "example $(repr(example.id)): $(invariant) requires model.kind $(repr(model_kind)), got $(repr(kind))",
        )
    variables = get(model, "vars", nothing)
    if variable_count !== nothing &&
       (!(variables isa AbstractVector) || length(variables) != variable_count)
        error(
            "example $(repr(example.id)): $(invariant) requires $(variable_count) variables",
        )
    end
    if degree !== nothing
        monomials = get(model, "monomials", nothing)
        monomials isa AbstractVector ||
            error("example $(repr(example.id)): $(invariant) requires monomial model data")
        all(mono -> sum(Int, mono) == degree, monomials) || error(
            "example $(repr(example.id)): $(invariant) requires a homogeneous degree-$(degree) polynomial",
        )
    end
    return nothing
end

function _multivariable_poly(monomials, coeffs, R)
    length(monomials) == length(coeffs) ||
        error("monomials and coefficients must have the same length")
    gens_R = Oscar.gens(R)
    nv = length(gens_R)
    out = zero(R)
    for (mono, c) in zip(monomials, coeffs)
        length(mono) == nv ||
            error("monomial length $(length(mono)) does not match $(nv) variables")
        term = R(_to_bigint(c))
        for (j, e) in enumerate(mono)
            term *= gens_R[j]^Int(e)
        end
        out += term
    end
    return out
end

function build_input(example::ExampleCase, record::ExecutionRecord)
    p = resolve_prime(example, record)
    model = example.variety["model"]
    kind = get(model, "kind", nothing)
    if kind in ("hyperelliptic", "double_cover_P2")
        double_cover_models = getproperty(parentmodule(@__MODULE__), :DoubleCoverModels)
        branch_polynomial = double_cover_models.build_input(example, p)
        return DeRham.DoubleCover(branch_polynomial)
    elseif kind == "cyclic_cover"
        R, _ = Oscar.polynomial_ring(Oscar.GF(Int(p)), Symbol.(model["base_vars"]))
        branch = _multivariable_poly(model["branch_monomials"], model["branch_coeffs"], R)
        return DeRham.CyclicCover(branch, model["m"])
    end
    R, _ = Oscar.polynomial_ring(Oscar.GF(Int(p)), Symbol.(model["vars"]))
    return _multivariable_poly(model["monomials"], model["coeffs"], R)
end

function parse_kwargs(params::AbstractDict)
    kwargs = Dict{Symbol,Any}()
    for (k, v) in params
        k == "handoff_source_order" && continue
        sym = Symbol(k)
        kwargs[sym] =
            if sym in (
                :algorithm,
                :controlled_reduction_method,
                :dense_reduction,
                :termorder,
                :linear_recurrence_algorithm,
            )
                Symbol(v)
            elseif sym in (:S, :sqrt_linear_recurrence_min_length)
                Int.(v)
            elseif sym == :handoff_pole_order
                DeRham._DenseHandoffRequest(Int(v), Int(params["handoff_source_order"]))
            elseif sym in (:relative_precision, :series_precision, :algorithm_precision)
                v isa AbstractVector ? Int.(v) : Int(v)
            elseif sym == :precision_theorem
                PRECISION_THEOREMS[v]
            else
                v
            end
    end
    return kwargs
end

function required_capabilities(record::ExecutionRecord)
    caps = Set{Symbol}()
    if "gpu" in record.tags || get(record.parameters, "use_gpu", false) == true
        push!(caps, :gpu)
    end
    return caps
end

capability_available(::Val{:gpu}) = CUDA.functional()
capability_available(cap::Symbol) = capability_available(Val(cap))

function parse_notes_invariants(notes::AbstractString)
    parsed_tag = nothing
    for (line_number, line) in enumerate(split(notes, '\n'))
        stripped = strip(line)
        startswith(stripped, "derham-invariants") || continue
        match_tag = match(r"^derham-invariants\s*:(.*)$", stripped)
        match_tag === nothing && error(
            "malformed derham-invariants tag on notes line $(line_number): expected 'derham-invariants: <JSON object>'",
        )
        parsed_tag === nothing ||
            error("malformed derham-invariants tag: only one tag line is allowed")
        payload = strip(match_tag.captures[1])
        isempty(payload) && error(
            "malformed derham-invariants tag on notes line $(line_number): JSON object is missing",
        )
        raw_tag = try
            JSON.parse(payload)
        catch e
            error(
                "malformed derham-invariants tag on notes line $(line_number): $(sprint(showerror, e))",
            )
        end
        raw_tag isa AbstractDict || error(
            "malformed derham-invariants tag on notes line $(line_number): expected a JSON object",
        )
        values = Dict{String,Dict{String,Any}}()
        for (prime_string, raw_values) in raw_tag
            prime = tryparse(BigInt, prime_string)
            (
                prime !== nothing &&
                prime > 1 &&
                string(prime) == prime_string &&
                DeRham.is_prime(prime)
            ) || error(
                "malformed derham-invariants tag on notes line $(line_number): prime key $(repr(prime_string)) must be a canonical prime string",
            )
            raw_values isa AbstractDict || error(
                "malformed derham-invariants tag on notes line $(line_number): values for prime $(prime_string) must be a JSON object",
            )
            values[prime_string] = Dict{String,Any}(String(k) => v for (k, v) in raw_values)
        end
        parsed_tag = values
    end
    return parsed_tag === nothing ? Dict{String,Dict{String,Any}}() : parsed_tag
end

function notes_invariant_value(example::ExampleCase, p::Integer, invariant::AbstractString)
    values = parse_notes_invariants(example.notes)
    prime_values = get(values, string(p), nothing)
    prime_values === nothing && error(
        "example $(repr(example.id)) notes have no derham-invariants values for p=$(p)",
    )
    haskey(prime_values, invariant) || error(
        "example $(repr(example.id)) notes have no value for invariant $(repr(invariant)) at p=$(p)",
    )
    return prime_values[invariant]
end

end
