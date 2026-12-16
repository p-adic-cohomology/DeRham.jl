"""
    AbstractDenseReduction

A dense reduction strategy that maps polynomial data from one pole order to a
lower pole order or to the cohomology basis.
"""
abstract type AbstractDenseReduction end

"""
    dense_reduce(reduction, input, m_src, m_tgt, context)

Apply an experimental dense reduction strategy.

The reduction pipeline prepares the working-ring inputs and context for
this interface. To start from a defining polynomial, call `zeta_coefficients`
with `algorithm`, `dense_reduction`, and `handoff_pole_order`.

For `AKRNaiveDenseReduction` and `AKRLevelByLevelDenseReduction`, `input`
contains `(numerator, pole_order)` pairs. The projective numerators are
homogeneous of degree `d * pole_order - n - 1` in the working ring of `f`.
Every order is at most `m_src`, and `terminal_order <= m_tgt <= m_src`.
The context is a named tuple with `S`, `f`, `p`, `picache`, `params`, and
`terminal_order`. The cache supplies AKR relations for the steps above
`m_tgt` required by nonzero input and must match the working model and variable
selection. A cutoff cache must use the working ring's modulus, and a per-pole
cache must use `params.termorder`. When every
nonzero term is at or below `m_tgt`, the cache may be `nothing`.
The input is consumed once. The result groups numerators by
ascending pole order.
Input at or below the target contributes to the numerator at its own order.
The input and output use the same common prescale. In the Frobenius pipeline,
each input numerator includes the ratio of the prescale at the last original
source pole to the prescale at its own pole. Preserve that normalization
when continuing reduction from an intermediate order.

For `PrecomputedDenseReduction`, use the map's exact source order, target
`:basis`, and the corresponding numerator (optionally paired with its order).
The numerator's generators must be in the defining model's variable order.
The map applies the coefficient layout chosen at construction.
The named tuple contains `fe` (the frontend for the defining model) and
`cache` (an exponent cache with the column layout used to construct the map).
The result is a prescaled cohomology column in the map's working ring.
For a Frobenius column, add the projections of all pole orders in that ring
before removing the common source-column prescale.
"""
function dense_reduce end

"""
    PrecomputedDenseReduction(matrix, source_order, fe, cache; vars_reversed=cache.vars_reversed)

A precomputed map from homogeneous numerators at `source_order` to the
cohomology basis. The matrix incorporates the prescale for that pole order,
and the map snapshots the defining polynomial. Its columns follow the exponent
vectors in `cache` for the corresponding graded piece of `fe`. The map uses
those vectors as written with `vars_reversed=false` and reverses their
coordinates with `vars_reversed=true` for legacy matrices.
"""
struct PrecomputedDenseReduction{T,F<:ZetaFrontend,P} <: AbstractDenseReduction
    matrix::T
    source_order::Int
    source_exponents::Vector{Vector{Int}}
    column_exponents::Vector{Vector{Int}}
    frontend::F
    model::P

    function PrecomputedDenseReduction(
        matrix::T,
        source_order::Integer,
        fe::F,
        cache;
        vars_reversed::Bool = cache.vars_reversed,
    ) where {T,F<:ZetaFrontend}
        P = cohomology_quotient(fe)
        cache.n == P.n + 1 || throw(
            ArgumentError("the projection cache must match the frontend's variable count"),
        )
        source_order in pole_orders(P) ||
            throw(ArgumentError("source pole order is outside the cohomology quotient"))
        order = Int(source_order)
        exponents = cache[numerator_degree(P, order)]
        ncols(matrix) == length(exponents) ||
            throw(ArgumentError("the projection matrix must match the source graded piece"))
        source_exponents = map(exponents) do exponent
            _validate_projection_exponent_length(exponent, cache.n)
            copy(exponent)
        end
        column_exponents = vars_reversed ? reverse.(source_exponents) : source_exponents
        model = deepcopy(polynomial(fe))
        return new{T,F,typeof(model)}(
            matrix,
            order,
            source_exponents,
            column_exponents,
            fe,
            model,
        )
    end
end

function _validate_projection_exponent_length(exponent, n)
    length(exponent) == n ||
        throw(ArgumentError("projection exponent vectors must have $n entries"))
    return nothing
end

function _validate_dense_numerator_degree(numerator, degree)
    iszero(numerator) && return nothing
    total_degree(numerator) == degree && is_homogeneous(numerator) || throw(
        ArgumentError("dense reduction numerator must be homogeneous of degree $degree"),
    )
    return nothing
end

struct ReductionSetup{F,S}
    frontend::F
    policy::Symbol
    dense_reduction::Union{Nothing,Symbol}
    handoff_pole_order::Union{Nothing,Int}
    S::S
    selected_variable::Union{Nothing,Int}
    required_S::Vector{Int}
    allowed_policies::Tuple
    lazy_Ruv::Bool
    use_gpu::Bool
    use_threads::Bool
    always_use_bigints::Bool
    fastevaluation::Bool
    controlled_reduction_method::Symbol
end

function _normalize_dense_reduction_method(method)
    method === nothing && return nothing
    method === :akr && return :akr_naive
    (method === :akr_naive || method === :akr_levelbylevel) && return method
    throw(ArgumentError("dense_reduction must be :akr, :akr_naive, or :akr_levelbylevel"))
end

function _akr_preset_dense_method(algorithm)
    algorithm in (:akr, :akr_naive, :akr_levelbylevel) || return nothing
    return _normalize_dense_reduction_method(algorithm)
end

const _EMPTY_SELECTION_DENSE_METHOD = :akr_levelbylevel

_empty_selection_controlled(S, algorithm) =
    algorithm in (:default, :depthfirst, :pchunk, :varbyvar, :supportcone) && isempty(S)

function _minimum_controlled_handoff_order(fe, S, algorithm)
    order = terminal_pole_order(cohomology_quotient(fe))
    if fe isa ProjectiveHypersurface && _empty_selection_controlled(S, algorithm)
        return order + 1
    end
    return order
end

function _resolve_dense_reduction_options(algorithm, dense_reduction, handoff_pole_order)
    method = _normalize_dense_reduction_method(dense_reduction)
    preset = _akr_preset_dense_method(algorithm)
    if preset !== nothing
        method !== nothing &&
            method !== preset &&
            throw(ArgumentError("algorithm=$algorithm selects dense_reduction=$preset"))
        method = preset
    end

    if handoff_pole_order !== nothing
        handoff_pole_order isa Integer && !(handoff_pole_order isa Bool) ||
            throw(ArgumentError("handoff_pole_order must be an integer"))
        typemin(Int) <= handoff_pole_order <= typemax(Int) ||
            throw(ArgumentError("handoff_pole_order is outside the supported range"))
        method !== nothing ||
            throw(ArgumentError("handoff_pole_order requires dense_reduction"))
    end

    order = if handoff_pole_order !== nothing
        Int(handoff_pole_order)
    elseif method !== nothing && preset === nothing
        throw(
            ArgumentError(
                "handoff_pole_order is required when dense_reduction is used with a non-AKR algorithm",
            ),
        )
    else
        nothing
    end
    return method, order
end

function _resolve_dense_reduction_options(
    fe,
    algorithm,
    dense_reduction,
    handoff_pole_order,
    P;
    context = nothing,
)
    method, order =
        _resolve_dense_reduction_options(algorithm, dense_reduction, handoff_pole_order)
    order === nothing ||
        order >= terminal_pole_order(P) ||
        throw(ArgumentError("handoff_pole_order is below the terminal pole order"))
    method === nothing ||
        fe isa ProjectiveHypersurface ||
        throw(
            ArgumentError("dense_reduction is only supported for projective hypersurfaces"),
        )
    context === nothing ||
        order === nothing ||
        order == terminal_pole_order(P) ||
        throw(
            ArgumentError(
                "handoff_pole_order is not supported with a preconfigured context",
            ),
        )
    return method, order
end

struct ReductionExecutionSetup{C}
    configuration::ReductionSetup
    Ruv::Any
    ruv_function::Any
    context_factory::C
    context_type::Any
    kernel::Function
    pep_type::Any
    backend::Symbol
    representation::Symbol
    threads::Bool
    context_provided::Bool
    preconfigured_engine::Any
end

function _validate_reduction_setup(
    fe,
    algorithm;
    use_gpu = false,
    context = nothing,
    controlled = true,
)
    if !_supports_reduction_algorithm(fe, algorithm)
        throw(ArgumentError("algorithm $algorithm is not yet supported for $(typeof(fe))"))
    end

    if controlled && algorithm == :pchunk
        use_gpu && throw(ArgumentError("pchunk currently supports only CPU execution"))
        context === nothing ||
            throw(ArgumentError("custom reduction contexts are not supported for pchunk"))
    end

    if algorithm == :supportcone
        use_gpu && throw(ArgumentError("supportcone currently supports only CPU execution"))
        context === nothing || throw(
            ArgumentError("custom reduction contexts are not supported for supportcone"),
        )
    end

    if !(fe isa ProjectiveHypersurface)
        if use_gpu
            throw(ArgumentError("GPU execution is not yet supported for $(typeof(fe))"))
        elseif context !== nothing
            throw(
                ArgumentError(
                    "custom reduction contexts are not yet supported for $(typeof(fe))",
                ),
            )
        end
    end
    return nothing
end

function _nondegenerate_option_refusal(fe, algorithm, options)
    fe isa ProjectiveHypersurface || return "requires a projective hypersurface"
    algorithm in (:default, :depthfirst, :varbyvar, :pchunk, :supportcone) ||
        return "does not support algorithm=$algorithm"
    options.use_gpu && return "requires CPU execution"
    options.use_threads && return "requires unthreaded execution"
    options.context === nothing || return "does not accept precomputed reduction contexts"
    (options.dense_reduction === nothing && options.handoff_pole_order === nothing) ||
        return "does not accept explicit dense handoff options"
    f = polynomial(fe)
    field = base_ring(parent(f))
    field isa Oscar.FinField &&
    Oscar.order(field) == characteristic(field) &&
    is_homogeneous(f) || return "requires a homogeneous equation over a prime field"
    d = total_degree(f)
    d > 0 && !iszero(rem(d, characteristic(field))) ||
        return "requires positive degree prime to the field characteristic"
    return nothing
end

function _nondegenerate_selection_refusal(fe, S, algorithm, recurrence_algorithm, options)
    refusal = _nondegenerate_option_refusal(fe, algorithm, options)
    refusal === nothing || return refusal
    isequal(S, [-1]) || return "requires the default S option"
    recurrence_algorithm === :finitediff || return "requires finite-difference recurrences"
    return nothing
end

function _automatic_nondegenerate_model_preference(
    fe::ProjectiveHypersurface,
    algorithm,
    changef,
)
    algorithm in (:default, :depthfirst) || return :model_search
    f = polynomial(fe)
    P = cohomology_quotient(fe)
    p = characteristic(parent(f))
    if changef && P.n == 3 && P.d == 4 && p <= 7
        return length(f) >= 27 ? :Ssmooth : :original_model
    end
    if P.n == 2 && p <= 11 && P.d >= 7 && length(f) == binomial(widen(P.d) + 2, 2)
        return :Ssmooth
    end
    return :model_search
end

"""
    _has_coordinate_powers(f, d)

Each coordinate point must have a nonzero logarithmic partial derivative
for a degree-`d` equation to be nondegenerate. This requires its pure power
in `f`.
"""
function _has_coordinate_powers(f, d)
    return all(x -> !iszero(coeff(f, x^d)), gens(parent(f)))
end

function _nondegenerate_model(fe, changef, verbose)
    f = polynomial(fe)
    if !changef
        return is_Ssmooth(f, Int[]) ? fe : nothing
    end
    changed, model, _ = _find_Ssmooth_model(f, (; verbose), changef) do candidate
        is_Ssmooth(candidate, Int[]) || throw(ArgumentError("f is not nondegenerate"))
        return nothing
    end
    model === false && return nothing
    return changed ? ProjectiveHypersurface(model) : fe
end

function _select_controlled_reduction_method(
    fe,
    method,
    S,
    algorithm,
    changef,
    verbose,
    recurrence_algorithm,
    options,
)
    method === :Ssmooth && return fe, method
    (method === :auto || method === :nondegenerate) || throw(
        ArgumentError(
            "controlled_reduction_method must be :auto, :Ssmooth, or :nondegenerate",
        ),
    )
    refusal =
        _nondegenerate_selection_refusal(fe, S, algorithm, recurrence_algorithm, options)
    if refusal === nothing
        if method === :auto
            preference = _automatic_nondegenerate_model_preference(fe, algorithm, changef)
            preference === :Ssmooth && return fe, :Ssmooth
            if preference === :original_model
                _has_coordinate_powers(polynomial(fe), cohomology_quotient(fe).d) ||
                    return fe, :Ssmooth
                changef = false
            end
        end
        model = _nondegenerate_model(fe, changef, verbose)
        model === nothing || return model, :nondegenerate
        refusal = "could not find a nondegenerate model for the requested options"
    end
    method === :auto && return fe, :Ssmooth
    throw(ArgumentError("nondegenerate reduction $refusal"))
end

"""
    reduction_setup(fe, S, algorithm; kwargs...)

Resolve the frontend's controlled policy, dense-reduction method and handoff
order, automatic policy and variable selection, and policy-specific R_uv
storage strategy. `reduction_execution_setup` completes the runtime choices
once the precision ring is available. The runtime setup preserves the existing
PEP and evaluation-kernel selectors, including their different GPU Karatsuba
eligibility rules.
"""
function reduction_setup(
    fe::ZetaFrontend,
    S,
    algorithm;
    use_gpu = false,
    use_threads = false,
    always_use_bigints = false,
    fastevaluation = true,
    context = nothing,
    dense_reduction = nothing,
    handoff_pole_order = nothing,
    dense_only = false,
    controlled_reduction_method = :Ssmooth,
)
    allowed_policies = _reduction_allowed_policies(fe)
    _validate_reduction_setup(fe, algorithm; use_gpu, context, controlled = !dense_only)
    nondegenerate = controlled_reduction_method === :nondegenerate
    if nondegenerate
        options = (; use_gpu, use_threads, context, dense_reduction, handoff_pole_order)
        refusal = _nondegenerate_option_refusal(fe, algorithm, options)
        refusal === nothing || throw(ArgumentError("nondegenerate reduction $refusal"))
        isempty(S) ||
            throw(ArgumentError("nondegenerate reduction uses an empty selection"))
        dense_only &&
            throw(ArgumentError("nondegenerate reduction requires controlled reduction"))
    elseif controlled_reduction_method !== :Ssmooth
        throw(
            ArgumentError(
                "unknown controlled reduction method $controlled_reduction_method",
            ),
        )
    end
    P = cohomology_quotient(fe)
    if fe isa CyclicCover && !(fe isa DoubleCover) && isempty(S)
        throw(
            ArgumentError(
                "S=[] leaves too few exponents for the last controlled reduction step of a cyclic cover. Select at least one variable.",
            ),
        )
    end
    terminal_order = terminal_pole_order(P)
    minimum_order =
        dense_only || nondegenerate ? terminal_order :
        _minimum_controlled_handoff_order(fe, S, algorithm)
    if minimum_order > terminal_order &&
       dense_reduction === nothing &&
       handoff_pole_order === nothing
        dense_reduction = _EMPTY_SELECTION_DENSE_METHOD
        handoff_pole_order = minimum_order
    end
    selected_dense_reduction, selected_handoff_order = _resolve_dense_reduction_options(
        fe,
        algorithm,
        dense_reduction,
        handoff_pole_order,
        P;
        context,
    )
    if selected_handoff_order !== nothing && selected_handoff_order < minimum_order
        throw(ArgumentError("S=[] requires handoff_pole_order >= $minimum_order"))
    end
    d = P.d
    n = P.n
    required_S = [n]

    if dense_only
        selected_handoff_order === nothing &&
            throw(ArgumentError("dense-only reduction requires a handoff pole order"))
        policy, selected_S, selected_variable = :dense_handoff, Int[], nothing
    elseif nondegenerate
        policy = algorithm === :default ? :depthfirst : algorithm
        selected_S, selected_variable = S, nothing
    elseif algorithm == :default
        policy, selected_S, selected_variable, required_S = varbyvar_reduction_setup(fe, S)
    else
        policy, selected_S, selected_variable = algorithm, S, nothing
    end

    if policy == :varbyvar &&
       selected_S != required_S &&
       !(fe isa ProjectiveHypersurface && isempty(selected_S))
        throw("S must be $required_S for varbyvar")
    end

    lazy_Ruv = if policy == :varbyvar
        true
    elseif policy == :depthfirst
        length(selected_S) < d || d < n
    elseif policy == :supportcone
        true
    else
        policy == :pchunk
    end

    return ReductionSetup(
        fe,
        policy,
        selected_dense_reduction,
        selected_handoff_order,
        selected_S,
        selected_variable,
        required_S,
        allowed_policies,
        lazy_Ruv,
        use_gpu,
        use_threads,
        always_use_bigints,
        fastevaluation,
        controlled_reduction_method,
    )
end

function _reduction_backend(params, m)
    if params.use_gpu
        return ZZ(2)^25 < m < ZZ(2)^106 ? :gpu_karatsuba : :gpu_cumod
    elseif params.always_use_bigints || ZZ(2)^64 <= m
        return :cpu_bigint
    end
    return :cpu_uint
end

function _reduction_representation(vector)
    if vector isa Vector{ZZRingElem}
        return :bigint
    elseif vector isa Vector{UInt}
        return :uint
    elseif vector isa CuModVector
        return :cumod
    elseif vector isa KaratsubaVector
        return :karatsuba
    end
    return :custom
end

function _validate_reduction_execution_setup(configuration, fe, params)
    frontend_matches =
        typeof(fe) === typeof(configuration.frontend) &&
        cohomology_quotient(fe) == cohomology_quotient(configuration.frontend)
    frontend_matches ||
        throw(ArgumentError("the frontend does not match the reduction setup"))
    params.algorithm == configuration.policy ||
        throw(ArgumentError("the algorithm does not match the reduction setup"))
    implicit_dense_preset =
        params.dense_reduction === nothing &&
        _akr_preset_dense_method(configuration.policy) !== nothing
    (params.dense_reduction == configuration.dense_reduction || implicit_dense_preset) ||
        throw(
            ArgumentError("the dense-reduction method does not match the reduction setup"),
        )
    effective_params_handoff =
        something(params.handoff_pole_order, terminal_pole_order(cohomology_quotient(fe)))
    effective_setup_handoff = something(
        configuration.handoff_pole_order,
        terminal_pole_order(cohomology_quotient(fe)),
    )
    effective_params_handoff == effective_setup_handoff ||
        throw(ArgumentError("the handoff pole order does not match the reduction setup"))
    params.use_gpu == configuration.use_gpu ||
        throw(ArgumentError("the GPU option does not match the reduction setup"))
    params.use_threads == configuration.use_threads ||
        throw(ArgumentError("the threading option does not match the reduction setup"))
    params.always_use_bigints == configuration.always_use_bigints || throw(
        ArgumentError(
            "the integer representation option does not match the reduction setup",
        ),
    )
    params.fastevaluation == configuration.fastevaluation ||
        throw(ArgumentError("the evaluation option does not match the reduction setup"))
    return nothing
end

function reduction_execution_setup(
    configuration::ReductionSetup,
    fe::ZetaFrontend,
    f,
    P,
    pseudoInverseMat,
    p,
    cache,
    params,
    context,
)
    _validate_reduction_execution_setup(configuration, fe, params)
    d = total_degree(f)
    n = nvars(parent(f)) - 1
    g = _reduction_g_degree(P)
    g_length = binomial(g + n, n)
    MS1 = matrix_space(coefficient_ring(parent(f)), g_length, g_length)
    m = Integer(modulus(base_ring(MS1)))

    if configuration.policy == :pchunk && (params.use_gpu || context !== nothing)
        throw(
            ArgumentError(
                "pchunk currently supports CPU execution without a custom context",
            ),
        )
    end
    if context !== nothing && !params.use_gpu
        context isa default_context_type(MS1, params) || throw(
            ArgumentError(
                "the pre-generated context uses a different residue representation. " *
                "Use matching `always_use_bigints` and `use_gpu` options in " *
                "`pregen_default_context` and `zeta_coefficients`.",
            ),
        )
        context_modulus = modulus(base_ring(context.A))
        context_modulus == m || throw(
            ArgumentError(
                "the pre-generated context has working modulus $context_modulus, " *
                "but this reduction requires $m. Regenerate the context for the " *
                "same prime and working precision, or omit `context`.",
            ),
        )
    end

    ruv_function =
        reduction_ruv_function(fe, configuration.S, f, pseudoInverseMat, cache, params)
    computeRuv = if 3 < params.verbose
        V -> begin
            println("Computing Ruv for V = $V for the first time.")
            @time ruv_function(V)
        end
    else
        ruv_function
    end

    context_provided = context !== nothing
    if !context_provided
        if 0 < params.verbose
            println("Creating the Ruv PEP object...")
            @time Ruv = select_Ruv_PEP(
                n,
                d,
                configuration.S,
                params,
                computeRuv,
                configuration.lazy_Ruv,
                MS1,
                cache,
            )
        else
            Ruv = select_Ruv_PEP(
                n,
                d,
                configuration.S,
                params,
                computeRuv,
                configuration.lazy_Ruv,
                MS1,
                cache,
            )
        end
        context_factory = () -> default_context(MS1, Ruv, params)
        context_type = default_context_type(MS1, params)
        preconfigured_engine = nothing
    else
        if ZZ(2)^25 < m < ZZ(2)^106
            compute_gpu = V -> KaratsubaMat.(computeRuv(V))
        else
            compute_gpu = V -> cuMod.(computeRuv(V))
        end
        compute_float = V -> float_entries.(computeRuv(V))
        if 3 < n && d == 3 && configuration.S == [n] && params.use_gpu
            bind_ruv_function!(context.Ruvs, compute_float)
        elseif params.use_gpu
            bind_ruv_function!(context.Ruvs, compute_gpu)
        else
            bind_ruv_function!(context.Ruvs, computeRuv)
        end
        Ruv = context.Ruvs
        preconfigured_engine = PreconfiguredReductionEngine(context)
        context_factory = () -> preconfigured_engine.context
        context_type = typeof(context)
    end

    kernel = if configuration.policy == :varbyvar
        _varbyvar_evaluation_kernel(params, d, n, m)
    else
        eval_to_linear!
    end
    backend = _reduction_backend(params, m)
    representation =
        context_provided ? _reduction_representation(context.g) :
        backend == :gpu_karatsuba ? :karatsuba :
        backend == :gpu_cumod ? :cumod : backend == :cpu_bigint ? :bigint : :uint

    return ReductionExecutionSetup(
        configuration,
        Ruv,
        ruv_function,
        context_factory,
        context_type,
        kernel,
        typeof(Ruv),
        backend,
        representation,
        !context_provided && configuration.use_threads,
        context_provided,
        preconfigured_engine,
    )
end
