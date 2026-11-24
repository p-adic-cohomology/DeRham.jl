
function _split_frobenius_at_handoff(FT, handoff_order)
    controlled = similar(FT)
    preserved = similar(FT)
    for i in eachindex(FT)
        controlled[i] = [term for term in FT[i] if Int(term[2]) > handoff_order]
        preserved[i] = [term for term in FT[i] if Int(term[2]) <= handoff_order]
    end
    return controlled, preserved
end

function _reduce_handoff_terms!(
    reductions,
    method::Symbol,
    handoff_order,
    f,
    P,
    pseudoInverseMat,
    p,
    cache,
    params,
)
    terminal_order = terminal_pole_order(P)
    dense_strategy = _dense_reduction_strategy(method)
    reduction_context = _prepare_dense_handoff_context(
        dense_strategy,
        reductions,
        handoff_order,
        f,
        P,
        pseudoInverseMat,
        p,
        cache,
        params,
    )
    for i in eachindex(reductions)
        reductions[i] = dense_reduce(
            dense_strategy,
            reductions[i],
            handoff_order,
            terminal_order,
            reduction_context,
        )
    end
    return reductions
end

function _reduce_frobenius_transform(
    FT,
    N_m,
    f,
    fe,
    right_inverse,
    p,
    params,
    cache,
    context,
    setup::ReductionSetup,
)
    P = cohomology_quotient(fe)
    handoff_order = setup.handoff_pole_order
    preserved = nothing
    dense_only = setup.policy === :dense_handoff
    if handoff_order !== nothing && !dense_only
        minimum_order = _minimum_controlled_handoff_order(fe, setup.S, setup.policy)
        max_source_order = _highest_akr_pole_order(FT, minimum_order)
        handoff_order <= max_source_order || throw(
            ArgumentError("handoff_pole_order exceeds the Frobenius source pole order"),
        )
        if _akr_preset_dense_method(setup.policy) === nothing
            FT, preserved = _split_frobenius_at_handoff(FT, handoff_order)
        end
    end

    if dense_only
        reductions = copy(FT)
    else
        reductions = reducetransform(
            FT,
            N_m,
            setup.S,
            f,
            P,
            fe,
            right_inverse,
            p,
            params,
            cache,
            context;
            setup,
        )
        if preserved !== nothing
            for i in eachindex(reductions)
                append!(reductions[i], preserved[i])
            end
        end
    end
    handoff_order === nothing && return reductions
    return _reduce_handoff_terms!(
        reductions,
        setup.dense_reduction,
        handoff_order,
        f,
        P,
        right_inverse,
        p,
        cache,
        params,
    )
end

function reducetransform(
    FT,
    N_m,
    S,
    f,
    P,
    fe::ZetaFrontend,
    pseudoInverseMat,
    p,
    params,
    cache,
    context;
    setup = nothing,
)
    setup === nothing && (
        setup = reduction_setup(
            fe,
            S,
            params.algorithm;
            use_gpu = params.use_gpu,
            use_threads = params.use_threads,
            always_use_bigints = params.always_use_bigints,
            fastevaluation = params.fastevaluation,
            context = context,
            dense_reduction = params.dense_reduction,
            handoff_pole_order = params.handoff_pole_order,
        )
    )
    preset = _akr_preset_dense_method(setup.policy)
    if setup.policy == :pchunk
        reducetransform_pchunk(
            FT,
            N_m,
            S,
            f,
            P,
            pseudoInverseMat,
            p,
            cache,
            params,
            context,
            fe,
            setup,
        )
    elseif setup.policy == :depthfirst
        reducetransform_depthfirst(
            FT,
            N_m,
            S,
            f,
            P,
            fe,
            pseudoInverseMat,
            p,
            cache,
            params,
            context,
            setup,
        )
    elseif setup.policy == :varbyvar
        reducetransform_varbyvar(
            FT,
            N_m,
            S,
            f,
            P,
            pseudoInverseMat,
            p,
            cache,
            params,
            context,
            fe,
            setup,
        )
    elseif setup.policy == :supportcone
        reducetransform_supportcone(
            FT,
            N_m,
            S,
            f,
            P,
            pseudoInverseMat,
            p,
            cache,
            params,
            context,
            fe,
            setup,
        )
    elseif preset !== nothing
        _reducetransform_akr(
            _dense_reduction_strategy(preset),
            FT,
            S,
            f,
            pseudoInverseMat,
            p,
            cache,
            params;
            target_order = something(setup.handoff_pole_order, terminal_pole_order(P)),
        )
    else
        println(setup.policy)
        throw(ArgumentError("Unsupported Algorithm: "))
    end
end

function reducetransform(
    FT,
    N_m,
    S,
    f,
    P::HypersurfaceQuotient,
    pseudoInverseMat,
    p,
    params,
    cache,
    context;
    setup = nothing,
)
    return reducetransform(
        FT,
        N_m,
        S,
        f,
        P,
        ProjectiveHypersurface(f),
        pseudoInverseMat,
        p,
        params,
        cache,
        context;
        setup = setup,
    )
end

function reducetransform(
    FT,
    N_m,
    S,
    f,
    P::DoubleCoverQuotient,
    pseudoInverseMat,
    p,
    params,
    cache,
    context;
    setup = nothing,
)
    return reducetransform(
        FT,
        N_m,
        S,
        f,
        P,
        DoubleCover(f),
        pseudoInverseMat,
        p,
        params,
        cache,
        context;
        setup = setup,
    )
end

function reducetransform(
    FT,
    N_m,
    S,
    f,
    pseudoInverseMat,
    p,
    params,
    cache,
    context;
    setup = nothing,
)
    fe = ProjectiveHypersurface(f)
    P = cohomology_quotient(fe)
    return reducetransform(
        FT,
        N_m,
        S,
        f,
        P,
        fe,
        pseudoInverseMat,
        p,
        params,
        cache,
        context;
        setup = setup,
    )
end

function reducetransform(FT, N_m, S, f, pseudoInverseMat, p, params, cache; setup = nothing)
    return reducetransform(
        FT,
        N_m,
        S,
        f,
        pseudoInverseMat,
        p,
        params,
        cache,
        nothing;
        setup = setup,
    )
end

struct MatrixReductionRuntime{E}
    engine::E
end

function _matrix_reduction_runtime_factory(
    execution_setup,
    fe,
    P,
    S,
    cache,
    params,
    directions,
)
    return () -> MatrixReductionRuntime(
        _configured_matrix_reduction_engine(
            execution_setup,
            fe,
            ReductionEngineGeometry(P, params),
            S,
            cache,
            params,
            directions,
        ),
    )
end

function _reducepoly_matrix_policy!(
    runtime::MatrixReductionRuntime,
    pol,
    S,
    P,
    fe,
    PR,
    cache,
    params,
    policy,
    directions,
)
    keys_by_order = reduction_input_keys(fe, pol, S)
    terminal_polynomial = Ref(PR())
    on_terminal =
        chain -> begin
            terminal_polynomial[] = reduction_add_terminal_chain(
                fe,
                terminal_polynomial[],
                chain,
                PR,
                params,
            )
        end
    run_reduction_policy!(policy, runtime.engine, keys_by_order, directions, on_terminal)
    return _finish_reduction_terminal_polynomial(fe, terminal_polynomial[], PR, S, params)
end

function _reducetransform_matrix_policy(
    FT,
    S,
    f,
    P,
    pseudoInverseMat,
    p,
    cache,
    params,
    context,
    fe,
    configuration,
    policy,
)
    execution_setup = reduction_execution_setup(
        configuration,
        fe,
        f,
        P,
        pseudoInverseMat,
        p,
        cache,
        params,
        context,
    )
    directions = ReductionDirectionSet(reduction_directions(fe, S))
    runtime_factory = _matrix_reduction_runtime_factory(
        execution_setup,
        fe,
        P,
        S,
        cache,
        params,
        directions,
    )
    result = similar(FT)

    reduce_one! = function (runtime, i, threaded)
        if params.verbose > 0
            if threaded
                println("Reducing vector $i in thread $(Threads.threadid())")
            else
                println("Reducing vector $i")
            end
            @time result[i] = _reducepoly_matrix_policy!(
                runtime,
                FT[i],
                S,
                P,
                fe,
                parent(f),
                cache,
                params,
                policy,
                directions,
            )
        else
            result[i] = _reducepoly_matrix_policy!(
                runtime,
                FT[i],
                S,
                P,
                fe,
                parent(f),
                cache,
                params,
                policy,
                directions,
            )
        end
    end

    if execution_setup.threads
        runtime_tlv = OhMyThreads.TaskLocalValue{MatrixReductionRuntime}(runtime_factory)
        Threads.@threads for i in eachindex(FT)
            reduce_one!(runtime_tlv[], i, true)
        end
    else
        runtime = runtime_factory()
        for i in eachindex(FT)
            reduce_one!(runtime, i, false)
        end
    end

    return result, execution_setup
end

function reducetransform_supportcone(
    FT,
    N_m,
    S,
    f,
    P,
    pseudoInverseMat,
    p,
    cache,
    params,
    context,
    fe,
    configuration,
)
    policy = SupportConePolicy(_supportcone_planner(f), P.d, configuration.S)
    result, _ = _reducetransform_matrix_policy(
        FT,
        S,
        f,
        P,
        pseudoInverseMat,
        p,
        cache,
        params,
        context,
        fe,
        configuration,
        policy,
    )
    return result
end
