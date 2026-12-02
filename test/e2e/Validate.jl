# Errors are aggregated across the whole catalogue and reported together,
# each tagged with its source file and record/example id, rather than
# failing on the first problem found.

struct CatalogueValidationError <: Exception
    errors::Vector{String}
end

function Base.showerror(io::IO, e::CatalogueValidationError)
    println(io, "E2E catalogue validation failed with $(length(e.errors)) error(s):")
    for msg in e.errors
        println(io, "  - $(msg)")
    end
end

const PRIMING_CODE_PATH_DEFAULTS = (
    "algorithm" => "default",
    "dense_reduction" => nothing,
    "linear_recurrence_algorithm" => "finitediff",
    "sqrt_linear_recurrence_min_length" => nothing,
    "fastevaluation" => true,
    "changef" => true,
    "always_use_bigints" => false,
    "use_gpu" => false,
    "use_threads" => false,
    "termorder" => "invlex",
    "k" => nothing,
)

function _canonical_priming_option(key::String, value)
    if key in ("algorithm", "termorder", "linear_recurrence_algorithm") &&
       value isa AbstractString
        return String(value)
    elseif key == "k" && value isa Integer
        return typeof(value)
    end
    return value
end

"""
Classify an explicit projective handoff for priming. Above the terminal order,
a maximum Frobenius source pole is divisible by the characteristic. Candidate
maxima are checked against the bound from the dense basis and series precision.
"""
function _priming_handoff_route(record, example)
    handoff_order = get(record.parameters, "handoff_pole_order", nothing)
    handoff_order === nothing && return nothing
    Common.validate_geometry(example, record.type)
    p = Common.resolve_prime(example, record)
    n = length(example.variety["model"]["vars"]) - 1
    if handoff_order > n && !iszero(rem(handoff_order, p))
        return :controlled_to_dense
    end

    f = Common.build_input(example, record)
    fe = DeRham.ProjectiveHypersurface(f)
    P = DeRham.cohomology_quotient(fe)
    termorder = Symbol(get(record.parameters, "termorder", "invlex"))
    _, basis, _ = DeRham._dense_handoff_basis(f, P, (; termorder, verbose = 0))
    basis === nothing &&
        throw(ArgumentError("cannot compute a cohomology basis for the dense handoff"))

    requested = get(record.parameters, "relative_precision", nothing)
    _, _, series_precision, _ = if requested === nothing
        DeRham.calculate_precision_information(fe, basis)
    else
        r_m = requested isa Integer ? fill(Int(requested), n) : Int.(requested)
        DeRham.precision_information_max_auto_r_m(f, r_m; basis)
    end
    source_order = DeRham._maximum_frobenius_source_order(fe, basis, series_precision, P)
    handoff_order <= source_order ||
        throw(ArgumentError("handoff_pole_order exceeds the Frobenius source pole order"))
    return handoff_order == source_order ? :dense_only : :controlled_to_dense
end

function priming_configuration_key(record::ExecutionRecord, example::ExampleCase)
    parameters = record.parameters
    include_cutoff =
        get(parameters, "linear_recurrence_algorithm", "finitediff") == "sqrt" &&
        get(parameters, "fastevaluation", true) === true &&
        get(parameters, "use_gpu", false) === false &&
        get(parameters, "algorithm", "default") in ("default", "depthfirst", "pchunk")
    cutoff_option = "sqrt_linear_recurrence_min_length"
    options = Tuple(
        key => _canonical_priming_option(
            key,
            key == cutoff_option && !include_cutoff ? default :
            get(parameters, key, default),
        ) for (key, default) in PRIMING_CODE_PATH_DEFAULTS
    )
    route = _priming_handoff_route(record, example)
    return (Int(example.variety["dim"]), (options..., "handoff_route" => route))
end

function _priming_configuration_label(key)
    dimension, options = key
    option_text = join(["$(name)=$(repr(value))" for (name, value) in options], ", ")
    return "(dimension=$(dimension), options={$(option_text)})"
end

function priming_record_errors(names::Vector{String}, records::Vector{ExecutionRecord})
    available = Set(record.name for record in records)
    unknown = sort!(unique([name for name in names if !(name in available)]))
    isempty(unknown) && return String[]
    return [
        "test/e2e/config.toml: priming.records contains unknown record(s): $(join(repr.(unknown), ", "))",
    ]
end

function presubmit_budget_errors(records::Vector{ExecutionRecord}, config::CatalogueConfig)
    isfinite(config.presubmit_budget_seconds) || return String[]
    presubmit = filter(record -> is_presubmit_record(record, config), records)
    total = isempty(presubmit) ? 0.0 : sum(record.runtime for record in presubmit)
    total <= config.presubmit_budget_seconds && return String[]
    return [
        "test/e2e/config.toml: the $(length(presubmit)) presubmit records declare " *
        "$(round(total, digits = 3))s in total, above presubmit_budget_seconds=" *
        "$(config.presubmit_budget_seconds); choose fewer smoke records, lower presubmit_seconds or re-time records",
    ]
end

function presubmit_record_errors(records::Vector{ExecutionRecord}, config::CatalogueConfig)
    config.presubmit_records === nothing && return String[]
    by_name = Dict(record.name => record for record in records)
    errors = String[]
    for name in config.presubmit_records
        record = get(by_name, name, nothing)
        if record === nothing
            push!(
                errors,
                "test/e2e/config.toml: presubmit.records contains unknown record $(repr(name))",
            )
        elseif record.runtime >= config.presubmit_seconds
            push!(
                errors,
                "test/e2e/config.toml: presubmit record $(repr(name)) must declare runtime < presubmit_seconds=$(config.presubmit_seconds)",
            )
        end
        if name in config.priming_records
            push!(
                errors,
                "test/e2e/config.toml: presubmit record $(repr(name)) is also a priming record; choose a separate smoke record to measure after priming",
            )
        end
    end
    return errors
end

function priming_coverage_errors(
    catalogue::ExampleCatalogue,
    records::Vector{ExecutionRecord},
    config::CatalogueConfig,
)
    priming_names = Set(config.priming_records)
    primed_configurations = Set{Any}()
    configurations = Dict{Any,Vector{ExecutionRecord}}()
    errors = String[]
    for record in records
        example = get(catalogue.examples, record.example, nothing)
        example === nothing && continue
        key = try
            priming_configuration_key(record, example)
        catch e
            push!(
                errors,
                "$(record.source_path) (record $(repr(record.name))): cannot determine the priming configuration: $(sprint(showerror, e))",
            )
            continue
        end
        record.name in priming_names && push!(primed_configurations, key)
        push!(get!(configurations, key, ExecutionRecord[]), record)
    end

    for key in sort!(collect(keys(configurations)); by = repr)
        cheapest =
            first(sort(configurations[key]; by = record -> (record.runtime, record.name)))
        cheapest.runtime < config.ci_seconds || continue
        key in primed_configurations && continue
        push!(
            errors,
            "$(_priming_configuration_label(key)): cheapest record $(repr(cheapest.name)) " *
            "has runtime $(cheapest.runtime)s (< ci_seconds=$(config.ci_seconds)); " *
            "add a priming record to test/e2e/config.toml",
        )
    end
    return errors
end

# Validates `catalogue` + `records` against `config` and the executor
# registry. Returns a Dict{String,Any} mapping each execution record's name
# to its resolved expected value (computed once here, reused at run time),
# or throws a CatalogueValidationError listing every problem found.
function validate_catalogue(
    catalogue::ExampleCatalogue,
    records::Vector{ExecutionRecord},
    config::CatalogueConfig,
)
    errors = String[]
    expected = Dict{String,Any}()

    for example in values(catalogue.examples)
        loc = "$(example.source_path) (example $(repr(example.id)))"
        local notes_values
        try
            notes_values = Common.parse_notes_invariants(example.notes)
        catch e
            push!(errors, "$(loc): $(sprint(showerror, e))")
            continue
        end
        result_primes = try
            Set(Common.result_prime(result) for result in example.results)
        catch e
            push!(
                errors,
                "$(loc): result entries must have valid prime values: $(sprint(showerror, e))",
            )
            continue
        end
        for (prime_string, invariant_values) in notes_values
            prime = parse(BigInt, prime_string)
            if !(prime in result_primes)
                push!(
                    errors,
                    "$(loc): derham-invariants notes tag has prime $(prime_string) with no result in the case",
                )
            end
            for invariant in keys(invariant_values)
                executor = get(INVARIANT_REGISTRY, invariant, nothing)
                if executor === nothing
                    push!(
                        errors,
                        "$(loc): derham-invariants notes tag names unregistered invariant $(repr(invariant))",
                    )
                elseif getproperty(executor, :EXPECTED_SOURCE) == :lpoly
                    push!(
                        errors,
                        "$(loc): invariant $(repr(invariant)) is derived from Lpoly and must not have a derham-invariants notes value",
                    )
                end
            end
        end
    end

    for record in records
        loc = "$(record.source_path) (record $(repr(record.name)))"

        if !isfinite(record.runtime) || record.runtime < 0
            push!(
                errors,
                "$(loc): runtime must be a finite, nonnegative number, got $(record.runtime)",
            )
        end

        for tag in record.tags
            tag in config.allowed_tags || push!(
                errors,
                "$(loc): unknown tag $(repr(tag)); allowed tags are $(sort(collect(config.allowed_tags)))",
            )
        end

        executor = get(EXECUTOR_REGISTRY, record.type, nothing)
        if executor === nothing
            push!(
                errors,
                "$(loc): unknown type $(repr(record.type)); known types are $(sort(collect(keys(EXECUTOR_REGISTRY))))",
            )
            continue
        end

        example = get(catalogue.examples, record.example, nothing)
        if example === nothing
            push!(errors, "$(loc): references unknown example $(repr(record.example))")
            continue
        end

        try
            executor.validate_parameters(record.name, record.parameters)
        catch e
            push!(errors, "$(loc): $(sprint(showerror, e))")
        end

        try
            expected[record.name] = executor.expected(example, record)
        catch e
            push!(errors, "$(loc): $(sprint(showerror, e))")
        end
    end

    append!(errors, priming_record_errors(config.priming_records, records))
    append!(errors, priming_coverage_errors(catalogue, records, config))
    append!(errors, presubmit_record_errors(records, config))
    append!(errors, presubmit_budget_errors(records, config))

    isempty(errors) || throw(CatalogueValidationError(errors))
    return expected
end
