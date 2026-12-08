@testset "AKR algorithm selector support" begin
    _, (x, y, z) = polynomial_ring(GF(5), ["x", "y", "z"])
    hypersurface = DeRham.ProjectiveHypersurface(x^3 + y^3 + z^3)
    for algorithm in (:akr, :akr_naive, :akr_levelbylevel)
        @test DeRham._supports_reduction_algorithm(hypersurface, algorithm)
    end
end

@testset "singular model with an explicit dense handoff" begin
    _, (x, y, _) = polynomial_ring(GF(5), ["x", "y", "z"])
    f = x^3 + y^3
    options = (;
        S = Int[],
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = 10,
    )
    @test DeRham.zeta_coefficients(f; options..., changef = true) === false
    @test DeRham.zeta_coefficients_with_precision(f, 1; options..., changef = true) ===
          false
    @test_throws ArgumentError("f is not smooth") DeRham.zeta_coefficients(
        f;
        options...,
        changef = false,
    )
    @test_throws ArgumentError("f is not smooth") DeRham.zeta_coefficients_with_precision(
        f,
        1;
        options...,
        changef = false,
    )
end

@testset "AKR plane curve known output" begin
    curve = DeRham.fermat_hypersurface(3, 3, 7)
    expected_coefficients = BigInt[7, 1, 1]
    @test DeRham.zeta_coefficients(curve; algorithm = :akr) == expected_coefficients

    curve_p2 = DeRham.fermat_hypersurface(3, 3, 2)
    expected_lex_matrix = BigInt[0 1; 2 0]
    default_lex_matrix = DeRham.frobenius_matrix_with_precision(
        curve_p2,
        1;
        algorithm = :default,
        termorder = :lex,
        changef = false,
    )
    @test size(default_lex_matrix) == size(expected_lex_matrix)
    @test [
        BigInt(lift(default_lex_matrix[i, j])) for
        i in axes(default_lex_matrix, 1), j in axes(default_lex_matrix, 2)
    ] == expected_lex_matrix
    naive_lex_matrix = DeRham.frobenius_matrix_with_precision(
        curve_p2,
        1;
        algorithm = :akr_naive,
        termorder = :lex,
    )
    levelbylevel_lex_matrix = DeRham.frobenius_matrix_with_precision(
        curve_p2,
        1;
        algorithm = :akr_levelbylevel,
        termorder = :lex,
    )
    @test [
        BigInt(lift(naive_lex_matrix[i, j])) for
        i in axes(naive_lex_matrix, 1), j in axes(naive_lex_matrix, 2)
    ] == expected_lex_matrix
    @test [
        BigInt(lift(levelbylevel_lex_matrix[i, j])) for
        i in axes(levelbylevel_lex_matrix, 1), j in axes(levelbylevel_lex_matrix, 2)
    ] == expected_lex_matrix
    handoff_options = (;
        S = [0, 1, 2],
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = 3,
        termorder = :lex,
        changef = false,
    )
    invalid_handoff = ArgumentError("handoff_pole_order is below the terminal pole order")
    for request in (1, [0, 1])
        @test_throws invalid_handoff DeRham.frobenius_matrix_with_precision(
            curve_p2,
            request;
            handoff_options...,
            handoff_pole_order = 1,
        )
    end
    handoff_matrix = DeRham.frobenius_matrix_with_precision(curve_p2, 1; handoff_options...)
    @test size(handoff_matrix) == size(expected_lex_matrix)
    @test [
        mod(BigInt(lift(handoff_matrix[i, j])), 4) for
        i in axes(handoff_matrix, 1), j in axes(handoff_matrix, 2)
    ] == expected_lex_matrix

    mixed_precision_matrix =
        DeRham.frobenius_matrix_with_precision(curve_p2, [0, 1]; handoff_options...)
    @test size(mixed_precision_matrix) == size(expected_lex_matrix)
    @test [
        mod(BigInt(lift(mixed_precision_matrix[row, 2])), 2) for
        row in axes(mixed_precision_matrix, 1)
    ] == mod.(expected_lex_matrix[:, 2], 2)
end

@testset "handoff order is bounded before cache construction" begin
    options = (;
        S = [3],
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = typemax(Int),
    )
    message = ArgumentError("handoff_pole_order exceeds the Frobenius source pole order")
    curve = DeRham.fermat_hypersurface(3, 3, 2)
    @test_throws message DeRham.zeta_coefficients(curve; options...)

    _, (x, y, z) = polynomial_ring(ZZ, ["x", "y", "z"])
    @test_throws message DeRham.zeta_coefficients(x^3 + y^3 + z^3, 2; options...)
end

@testset "controlled model change before dense handoff" begin
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    f = (x+y)^3 - y^3 - z^3
    S = [2]
    @test !DeRham.is_Ssmooth(f, S)
    Oscar.randseed!(4242)
    @test DeRham.zeta_coefficients(
        f;
        S,
        algorithm = :depthfirst,
        dense_reduction = :akr_levelbylevel,
        handoff_pole_order = 3,
        changef = true,
    ) == BigInt[7, 1, 1]
end

@testset "maximum handoff skips the controlled model" begin
    _, (x, y, z) = polynomial_ring(GF(2), ["x", "y", "z"])
    f = x^2*y + y^2*z + z^2*x
    precision_info = DeRham.precision_information_user_r(f, 2)
    @test DeRham.zeta_coefficients(
        f;
        S = Int[],
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = 10,
        changef = false,
        precision_info,
    ) == BigInt[2, 0, 1]
    @test DeRham.zeta_coefficients_with_precision(
        f,
        2;
        S = Int[],
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = 12,
        changef = false,
    ) == BigInt[2, 0, 1]
end

@testset "dense-only setup skips unused controlled constraints" begin
    _, (x, y, z, w) = polynomial_ring(GF(3), ["x", "y", "z", "w"])
    quadric = x*y + z*w
    precision_info = DeRham.precision_information_user_r(quadric, 1)
    _, _, series_precision, _ = precision_info
    handoff_order = 3 * (1 + series_precision[2])
    for algorithm in (:default, :varbyvar)
        @test DeRham.zeta_coefficients(
            quadric;
            algorithm,
            dense_reduction = :akr_levelbylevel,
            handoff_pole_order = handoff_order,
            precision_info,
            changef = false,
        ) == BigInt[-3, 1]
    end
end

@testset "terminal handoff uses a preconfigured DepthFirst context" begin
    curve = DeRham.fermat_hypersurface(3, 3, 7)
    context =
        DeRham.pregen_default_context(2, 3, 7, [-1]; algorithm = :depthfirst, lazy = true)
    @test context.Ruvs.compute === nothing
    @test DeRham.zeta_coefficients(
        curve;
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = 2,
        changef = false,
        context,
    ) == BigInt[7, 1, 1]
    @test context.Ruvs.compute !== nothing
    @test_throws r"preconfigured context" DeRham.zeta_coefficients(
        curve;
        algorithm = :depthfirst,
        dense_reduction = :akr,
        handoff_pole_order = 3,
        changef = false,
        context,
    )
end

@testset "maximum handoff skips the PChunk backend check" begin
    curve = DeRham.fermat_hypersurface(3, 3, 7)
    _, _, series_precision, _ = DeRham.calculate_precision_information(curve)
    maximum_order =
        7 * maximum(m + N - 1 for (m, N) in enumerate(series_precision) if N > 0)
    @test DeRham.zeta_coefficients(
        curve;
        algorithm = :pchunk,
        dense_reduction = :akr,
        handoff_pole_order = maximum_order,
        use_gpu = true,
        changef = false,
    ) == BigInt[7, 1, 1]
    @test_throws r"pchunk currently supports only CPU execution" DeRham.zeta_coefficients(
        curve;
        algorithm = :pchunk,
        dense_reduction = :akr,
        handoff_pole_order = 3,
        use_gpu = true,
        changef = false,
    )
end

@testset "AKR dense reduction split equality" begin
    _, (x, y, z) = polynomial_ring(GF(5), ["x", "y", "z"])
    f = x^3 + y^3 + z^3
    n = 2
    handoff_order = n + 1
    d = 3
    S = collect(0:n)
    params = DeRham.default_params()
    quotient = DeRham.HypersurfaceQuotient(n, d)
    cache = DeRham.controlled_reduction_cache(n, d, S, params, quotient)
    (_, f, pseudo_inverse) =
        DeRham.find_Ssmooth_model(f, quotient, 1, S, params, true, cache)

    precisionring, _ = residue_ring(ZZ, 5)
    precisionringpoly, precisionvars = polynomial_ring(precisionring, ["x", "y", "z"])
    f_lift = DeRham.liftCoefficients(precisionring, precisionringpoly, f)
    pseudo_inverse_space =
        matrix_space(precisionring, nrows(pseudo_inverse), ncols(pseudo_inverse))
    pseudo_inverse_lifted = pseudo_inverse_space()
    for i = 1:nrows(pseudo_inverse), j = 1:ncols(pseudo_inverse)
        pseudo_inverse_lifted[i, j] = ZZ(pseudo_inverse[i, j])
    end

    picache = DeRham._build_akr_picache(
        4,
        n,
        d,
        S,
        f_lift,
        pseudo_inverse_lifted,
        cache,
        params,
        5;
        target_order = n,
    )
    context = (; S, f = f_lift, p = 5, picache, params, terminal_order = n)
    x_lift, y_lift, z_lift = precisionvars
    other_cache = DeRham._build_akr_relation_table(2x_lift^3 + y_lift^3 + z_lift^3, 5, 1)
    mismatched_context = merge(context, (; picache = other_cache))
    input = [[x_lift^9 + z_lift^9, 4], [y_lift^6, 3], [x_lift^3, 2], [z_lift^3, 2]]
    expected_handoff = [[x_lift^3 + z_lift^3, 2], [4x_lift^6 + y_lift^6 + 4z_lift^6, 3]]
    expected_terminal = [[3x_lift^3 + 3y_lift^3 + 3z_lift^3, 2]]

    @testset "cached level-by-level reduction at the largest target" begin
        target = typemax(Int)
        reduction = DeRham.AKRLevelByLevelDenseReduction()
        @test picache isa DeRham._AKRRelationTable
        @test DeRham.dense_reduce(reduction, [(x_lift^3, 2)], target, target, context) ==
              [[x_lift^3, 2]]
        zero_numerator = zero(f_lift)
        @test DeRham.dense_reduce(
            reduction,
            [(zero_numerator, target)],
            target,
            target,
            context,
        ) == [[zero_numerator, target]]
    end

    @testset "one-shot and split reductions agree" begin
        for reduction in
            (DeRham.AKRNaiveDenseReduction(), DeRham.AKRLevelByLevelDenseReduction())
            direct = DeRham.dense_reduce(reduction, input, 4, 2, context)
            middle = DeRham.dense_reduce(reduction, input, 4, handoff_order, context)
            split = DeRham.dense_reduce(reduction, middle, handoff_order, n, context)
            @test middle == expected_handoff
            @test direct == expected_terminal
            @test split == expected_terminal
            @test_throws r"AKR relations must match the defining model" DeRham.dense_reduce(
                reduction,
                [(x_lift^6, 3)],
                3,
                2,
                mismatched_context,
            )
            @test DeRham.dense_reduce(
                reduction,
                Iterators.Stateful(copy(input)),
                4,
                n,
                context,
            ) == expected_terminal
            @test_throws r"working polynomial ring" DeRham.dense_reduce(
                reduction,
                [[x^9, 4]],
                4,
                n,
                context,
            )
            for bad_term in ((x_lift^10, 4), (x_lift^9 + x_lift^8, 4), (x_lift^4, 2))
                @test_throws r"numerator must be homogeneous" DeRham.dense_reduce(
                    reduction,
                    [bad_term],
                    4,
                    n,
                    context,
                )
            end
        end
    end

    fe = DeRham.ProjectiveHypersurface(f)
    setup = DeRham.reduction_setup(
        fe,
        S,
        :depthfirst;
        dense_reduction = :akr_levelbylevel,
        handoff_pole_order = 4,
        dense_only = true,
    )
    @test DeRham._reduce_frobenius_transform(
        [input],
        [1, 1],
        f_lift,
        fe,
        nothing,
        5,
        params,
        cache,
        nothing,
        setup,
    ) == [expected_terminal]
end

@testset "dense handoff uses a per-pole inverse when the characteristic divides the degree" begin
    _, (x, y) = polynomial_ring(GF(2), ["u", "v"])
    ring, _ = residue_ring(ZZ, 4)
    lift_ring, (u, v) = polynomial_ring(ring, ["u", "v"])
    f = u * v
    quotient = DeRham.HypersurfaceQuotient(1, 2)
    params = DeRham.default_params()
    cache = DeRham.controlled_reduction_cache(1, 2, Int[], params, quotient)
    _, model, model_setup = DeRham._find_reduction_model(
        Val(:dense_handoff),
        x*y,
        quotient,
        2,
        2,
        Int[],
        params,
        false,
        cache,
        lift_ring,
    )
    @test model == x*y
    @test model_setup.right_inverse === nothing
    input = [[[f, 2], [zero(lift_ring), 10]]]
    expected = [[[one(lift_ring), 1]]]
    cached_degrees = DeRham.cached_degrees(cache)
    for method in (:akr_naive, :akr_levelbylevel)
        @test DeRham._reduce_handoff_terms!(
            copy(input),
            method,
            10,
            f,
            quotient,
            model_setup.right_inverse,
            2,
            cache,
            params,
        ) == expected
        @test DeRham.cached_degrees(cache) == cached_degrees
    end
end

@testset "maximum handoff refuses a singular Jacobian map on a smooth model" begin
    _, (x, y) = polynomial_ring(GF(2), ["x", "y"])
    f = x^4 + x*y^3
    precision_info = DeRham.precision_information_user_r(f, 1)
    _, _, series_precision, _ = precision_info
    handoff_order = 2 * only(series_precision)
    for dense_reduction in (:akr_naive, :akr_levelbylevel)
        @test_throws r"full-rank Jacobian reduction map" DeRham.zeta_coefficients(
            f;
            S = Int[],
            algorithm = :depthfirst,
            dense_reduction,
            handoff_pole_order = handoff_order,
            changef = false,
            precision_info,
        )
    end
end

@testset "maximum handoff when the characteristic divides the degree" begin
    _, (x, y) = polynomial_ring(GF(2), ["x", "y"])
    f = x*y
    relative_precision = 2
    _, _, series_precision, _ = DeRham.precision_information_user_r(f, relative_precision)
    handoff_order = 2 * only(series_precision)
    frobenius = DeRham.frobenius_matrix_with_precision(
        f,
        relative_precision;
        S = Int[],
        algorithm = :depthfirst,
        dense_reduction = :akr_levelbylevel,
        handoff_pole_order = handoff_order,
        changef = false,
    )
    @test size(frobenius) == (1, 1)
    @test isone(frobenius[1, 1])
end

@testset "intermediate AKR handoff in characteristic two" begin
    _, (x, y) = polynomial_ring(GF(2), ["x", "y"])
    f = x^2 + x*y + y^2
    relative_precision = 2
    handoff_order = 2
    S = [0, 1]
    _, _, series_precision, _ = DeRham.precision_information_user_r(f, relative_precision)
    @test 1 < handoff_order < 2 * only(series_precision)

    for dense_reduction in (:akr_naive, :akr_levelbylevel)
        preset = DeRham.frobenius_matrix_with_precision(
            f,
            relative_precision;
            S,
            algorithm = dense_reduction,
            changef = false,
        )
        mixed = DeRham.frobenius_matrix_with_precision(
            f,
            relative_precision;
            S,
            algorithm = :depthfirst,
            dense_reduction,
            handoff_pole_order = handoff_order,
            changef = false,
        )
        for frobenius in (preset, mixed)
            @test size(frobenius) == (1, 1)
            @test mod(lift(ZZ, frobenius[1, 1]), 4) == 3
        end
    end
    @test_throws r"matrix from f is not right invertible" DeRham.frobenius_matrix_with_precision(
        f,
        relative_precision;
        S = [1],
        algorithm = :depthfirst,
        dense_reduction = :akr_levelbylevel,
        handoff_pole_order = handoff_order,
        changef = false,
    )
end

@testset "dense-reduction setup options" begin
    curve = DeRham.fermat_hypersurface(3, 3, 2)
    frontend = DeRham.ProjectiveHypersurface(curve)
    n = 2
    handoff_order = n + 1
    default = DeRham.reduction_setup(frontend, [-1], :default)
    preset = DeRham.reduction_setup(frontend, [-1], :akr)
    mixed = DeRham.reduction_setup(
        frontend,
        [-1],
        :depthfirst;
        dense_reduction = :akr,
        handoff_pole_order = handoff_order,
    )
    empty_S_mixed = DeRham.reduction_setup(
        frontend,
        Int[],
        :depthfirst;
        dense_reduction = :akr,
        handoff_pole_order = handoff_order,
    )
    empty_S_default = DeRham.reduction_setup(frontend, [], :default)

    @test default.dense_reduction === nothing
    @test default.handoff_pole_order === nothing
    @test preset.policy == :akr
    @test preset.dense_reduction == :akr_naive
    @test preset.handoff_pole_order === nothing
    @test mixed.policy == :depthfirst
    @test mixed.dense_reduction == :akr_naive
    @test mixed.handoff_pole_order == handoff_order
    @test isempty(empty_S_mixed.S)
    @test empty_S_mixed.handoff_pole_order == n + 1
    @test empty_S_default.policy === :depthfirst
    @test isempty(empty_S_default.S)
    @test empty_S_default.handoff_pole_order == n + 1
    @test empty_S_default.dense_reduction === :akr_levelbylevel
    @test_throws r"S=\[\] requires handoff_pole_order" DeRham.reduction_setup(
        frontend,
        [],
        :depthfirst;
        dense_reduction = :akr,
        handoff_pole_order = n,
    )
    @test_throws ArgumentError DeRham.reduction_setup(
        frontend,
        [-1],
        :depthfirst;
        handoff_pole_order = 3,
    )
    @test_throws ArgumentError DeRham.reduction_setup(
        frontend,
        [-1],
        :depthfirst;
        dense_reduction = :akr,
    )
    @test_throws ArgumentError DeRham.reduction_setup(
        frontend,
        Int[],
        :depthfirst;
        dense_reduction = :akr,
    )
    @test_throws ArgumentError DeRham.reduction_setup(
        frontend,
        [-1],
        :depthfirst;
        dense_reduction = :akr_levelbylevel,
        handoff_pole_order = 1,
    )
end

@testset "dense handoff compatibility boundaries" begin
    hypersurface = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(3, 3, 5))
    terminal_order = DeRham.terminal_pole_order(DeRham.cohomology_quotient(hypersurface))
    matching = DeRham.reduction_setup(hypersurface, [2], :akr_naive; dense_reduction = :akr)
    @test matching.dense_reduction === :akr_naive
    @test_throws r"selects dense_reduction=akr_naive" DeRham.reduction_setup(
        hypersurface,
        [2],
        :akr;
        dense_reduction = :akr_levelbylevel,
    )
    @test_throws r"dense_reduction must be" DeRham.reduction_setup(
        hypersurface,
        [2],
        :depthfirst;
        dense_reduction = missing,
    )

    context = (;)
    at_terminal = DeRham.reduction_setup(
        hypersurface,
        [2],
        :depthfirst;
        dense_reduction = :akr,
        handoff_pole_order = terminal_order,
        context = context,
    )
    @test at_terminal.handoff_pole_order == terminal_order
    @test_throws r"preconfigured context" DeRham.reduction_setup(
        hypersurface,
        [2],
        :depthfirst;
        dense_reduction = :akr,
        handoff_pole_order = terminal_order + 1,
        context = context,
    )

    double_cover = DeRham.DoubleCover(DeRham.fermat_hypersurface(3, 2, 5))
    @test_throws r"only supported for projective hypersurfaces" DeRham.reduction_setup(
        double_cover,
        [2],
        :depthfirst;
        dense_reduction = :akr,
        handoff_pole_order = DeRham.terminal_pole_order(
            DeRham.cohomology_quotient(double_cover),
        ),
    )
end
@testset "reduction runners stop at a nonterminal handoff" begin
    _, (x, y, z) = polynomial_ring(GF(5), ["x", "y", "z"])
    f = x^3 + y^3 + z^3
    fe = DeRham.ProjectiveHypersurface(f)
    quotient = DeRham.cohomology_quotient(fe)
    handoff_order = 3
    ring, _ = residue_ring(ZZ, 5)
    lift_ring, (x_lift, y_lift, _) = polynomial_ring(ring, ["x", "y", "z"])
    input = [[[x_lift^9, 4]]]
    expected = [[[4x_lift^6, handoff_order]]]
    for (algorithm, S) in (
        (:depthfirst, []),
        (:pchunk, []),
        (:pchunk, [2]),
        (:varbyvar, []),
        (:varbyvar, [2]),
        (:akr_naive, [2]),
        (:akr_levelbylevel, [2]),
    )
        method =
            algorithm in (:depthfirst, :akr_levelbylevel) ? :akr_levelbylevel : :akr_naive
        params = DeRham.ZetaFunctionParams(
            0,
            false,
            algorithm,
            :invlex,
            false,
            true,
            false,
            false,
            false,
            :finitediff,
            nothing,
            method,
            handoff_order,
        )
        cache = DeRham.controlled_reduction_cache(2, 3, S, params, quotient)
        geometry = DeRham.ReductionEngineGeometry(quotient, params)
        @test geometry.terminal_order == handoff_order
        @test geometry.reduction_degree == DeRham._reduction_g_degree(quotient)
        _, model, model_setup = DeRham._find_reduction_model(
            f,
            quotient,
            5,
            1,
            S,
            params,
            false,
            cache,
            lift_ring,
        )
        f_lift = DeRham.liftCoefficients(ring, lift_ring, model)
        @test DeRham.reducetransform(
            input,
            [1, 1],
            S,
            f_lift,
            quotient,
            fe,
            model_setup.right_inverse,
            5,
            params,
            cache,
            nothing,
        ) == expected
        if algorithm in (:depthfirst, :pchunk, :varbyvar)
            setup = DeRham.reduction_setup(
                fe,
                S,
                algorithm;
                dense_reduction = method,
                handoff_pole_order = handoff_order,
            )
            mixed_input =
                [[[x_lift^9, 4], [y_lift^6, 3], [one(lift_ring), 1]], empty(input[1])]
            @test DeRham._reduce_frobenius_transform(
                mixed_input,
                [1, 1],
                f_lift,
                fe,
                model_setup.right_inverse,
                5,
                params,
                cache,
                nothing,
                setup,
            ) == [
                [[one(lift_ring), 1], [2x_lift^3 + 3y_lift^3, 2]],
                [[zero(lift_ring), 2]],
            ]
        end
    end
    @test DeRham.zeta_coefficients_with_precision(
        f,
        1;
        S = [2],
        algorithm = :akr_levelbylevel,
        handoff_pole_order = handoff_order,
        changef = false,
    ) == BigInt[5, 0, 1]
    @test_throws r"S=\[\] requires handoff_pole_order >= 3" DeRham.zeta_coefficients(
        f;
        S = [],
        algorithm = :varbyvar,
        dense_reduction = :akr_naive,
        handoff_pole_order = 2,
        changef = false,
    )
end

@testset "empty selection refuses a degenerate fixed model" begin
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    f = x^2*y + y^3 + z^3
    @test DeRham.is_Ssmooth(f, 0:2)
    for algorithm in (:depthfirst, :varbyvar)
        @test_throws r"matrix from f is not right invertible" DeRham.zeta_coefficients(
            f;
            S = [],
            algorithm,
            changef = false,
        )
    end
    @test_throws r"matrix from f is not right invertible" DeRham.zeta_coefficients(
        f;
        S = [],
        algorithm = :varbyvar,
        dense_reduction = :akr_naive,
        handoff_pole_order = 3,
        changef = false,
    )
end

@testset "existing T matrices use the reversed-variable coefficient lookup" begin
    curve = DeRham.fermat_hypersurface(3, 3, 2)
    fe = DeRham.ProjectiveHypersurface(curve)
    ring, = residue_ring(ZZ, 8)
    lift_ring, (u, _, w) = polynomial_ring(ring, ["u", "v", "w"])
    cache = DeRham.PolyExpCache(3, :invlex, [3], []; vars_reversed = true)
    T = zero_matrix(ring, 1, length(cache[3]))
    T[1, findfirst(==([3, 0, 0]), cache[3])] = one(ring)
    numerator = u^3 + 3w^3
    projection = DeRham.PrecomputedDenseReduction(T, 2, fe, cache)
    column = DeRham.dense_reduce(projection, numerator, 2, :basis, (; fe, cache))
    @test lift(ZZ, only(column)) == 3
    forward = DeRham.PrecomputedDenseReduction(T, 2, fe, cache; vars_reversed = false)
    @test lift(
        ZZ,
        only(DeRham.dense_reduce(forward, numerator, 2, :basis, (; fe, cache))),
    ) == 1

    matrix = DeRham.compute_frobenius_matrix(
        fe,
        2,
        [1],
        [[(numerator, 2)]],
        T,
        [(one(lift_ring), 1)],
        DeRham.default_params(),
        cache,
    )
    @test lift(ZZ, only(matrix)) == 6
end

@testset "precomputed projection detects mutation of the defining polynomial" begin
    _, (x, y, z) = polynomial_ring(GF(5), ["x", "y", "z"])
    f = x^3 + y^3 + z^3
    fe = DeRham.ProjectiveHypersurface(f)
    P = DeRham.cohomology_quotient(fe)
    params = DeRham.default_params()
    cache = DeRham.controlled_reduction_cache(2, 3, 0:2, params, P)
    basis = DeRham.compute_monomial_bases(f, P, params, cache)
    new_context(basis) = DeRham._cohomology_projection_context(
        fe,
        basis,
        1,
        params,
        cache;
        max_cached_order = 2,
    )
    old_context = new_context(basis)
    projection = DeRham._precomputed_dense_reduction(old_context, 2)
    ring, _ = residue_ring(ZZ, 5)
    _, (u, _, _) = polynomial_ring(ring, ["x", "y", "z"])
    project(reduction) = DeRham.dense_reduce(reduction, u^3, 2, :basis, (; fe, cache))
    column = project(projection)
    @test [lift(ZZ, column[row, 1]) for row = 1:2] == [ZZ(2), ZZ(0)]

    Oscar.setcoeff!(f, [3, 0, 0], GF(5)(2))
    @test_throws r"projection frontend must match its defining model" project(projection)

    basis = DeRham.compute_monomial_bases(f, P, params, cache)
    fresh_context = new_context(basis)
    @test fresh_context.standard_reductions !== old_context.standard_reductions
    fresh = DeRham._precomputed_dense_reduction(fresh_context, 2)
    column = project(fresh)
    @test [lift(ZZ, column[row, 1]) for row = 1:2] == [ZZ(1), ZZ(0)]
end

@testset "precomputed projection validates its defining model and exponents" begin
    _, (x, y, z) = polynomial_ring(GF(5), ["x", "y", "z"])
    f = x^3 + y^3 + z^3
    fe = DeRham.ProjectiveHypersurface(f)
    ring, _ = residue_ring(ZZ, 5)
    lift_ring, _ = polynomial_ring(ring, ["x", "y", "z"])
    cache = DeRham.PolyExpCache(3, :invlex, [3], [])
    projection_matrix = zero_matrix(ring, 1, length(cache[3]))
    projection = DeRham.PrecomputedDenseReduction(projection_matrix, 2, fe, cache)
    other_frontend = DeRham.ProjectiveHypersurface((x+y)^3 + y^3 + z^3)
    @test_throws r"projection frontend must match its defining model" DeRham.dense_reduce(
        projection,
        zero(lift_ring),
        2,
        :basis,
        (; fe = other_frontend, cache),
    )

    pop!(cache[3][1])
    @test_throws r"exponent vectors must have 3 entries" DeRham.PrecomputedDenseReduction(
        projection_matrix,
        2,
        fe,
        cache,
    )
    pop!(projection.source_exponents[1])
    @test_throws r"exponent vectors must have 3 entries" DeRham.dense_reduce(
        projection,
        zero(lift_ring),
        2,
        :basis,
        (; fe, cache),
    )

    cache = DeRham.PolyExpCache(3, :invlex, [3], []; vars_reversed = true)
    reversed = DeRham.PrecomputedDenseReduction(projection_matrix, 2, fe, cache)
    pop!(reversed.column_exponents[1])
    @test_throws r"exponent vectors must have 3 entries" DeRham.dense_reduce(
        reversed,
        zero(lift_ring),
        2,
        :basis,
        (; fe, cache),
    )
end

@testset "zero Frobenius columns require no projection map" begin
    _, (x, y, z) = polynomial_ring(GF(5), ["x", "y", "z"])
    f = x^3 + y^3 + z^3
    fe = DeRham.ProjectiveHypersurface(f)
    ring, _ = residue_ring(ZZ, 5)
    lift_ring, _ = polynomial_ring(ring, ["x", "y", "z"])
    cache = DeRham.PolyExpCache(3, :invlex)
    reductions = [[(zero(lift_ring), 2)], [(zero(lift_ring), 2)]]
    basis_by_order = [[one(parent(f))], [x^3]]
    basis = [(only(monomials), m) for (m, monomials) in enumerate(basis_by_order)]
    params = DeRham.default_params()
    output = DeRham.compute_frobenius_matrix(
        fe,
        5,
        [1, 1],
        reductions,
        basis,
        basis_by_order,
        1,
        params,
        cache,
    )
    @test size(output) == (2, 2)
    @test modulus(base_ring(output)) == 25
    @test iszero(output)

    mixed = DeRham.compute_frobenius_matrix(
        fe,
        5,
        [0, 1],
        [empty(first(reductions)), [(one(lift_ring), 1)]],
        basis,
        basis_by_order,
        1,
        params,
        cache,
    )
    @test size(mixed) == (2, 2)
    @test modulus(base_ring(mixed)) == 5
    @test [lift(ZZ, mixed[row, column]) for row = 1:2, column = 1:2] == [0 1; 0 0]

    @test_throws r"Frobenius precision must be positive" DeRham.compute_frobenius_matrix(
        fe,
        5,
        [3, 1],
        reductions,
        basis,
        basis_by_order,
        1,
        params,
        cache,
    )
end

@testset "final projection keeps each pole's Frobenius prescale" begin
    _, (x, y, z, w) = polynomial_ring(GF(2), ["x", "y", "z", "w"])
    f = x^3*y + y^3*z + z^3*w + w^3*x + x*y*z*w
    fe = DeRham.ProjectiveHypersurface(f)
    quotient = DeRham.cohomology_quotient(fe)
    params = DeRham.default_params()
    S = collect(0:3)
    cache = DeRham.controlled_reduction_cache(3, 4, S, params, quotient)
    basis_by_order, basis =
        DeRham.get_basis_of_cohomology_twoflavors(f, quotient, S, params, cache)
    ring, _ = residue_ring(ZZ, 8)
    lift_ring, _ = polynomial_ring(ring, ["x", "y", "z", "w"])
    lower = DeRham.liftCoefficients(ring, lift_ring, first(basis_by_order[2]))
    terminal = DeRham.liftCoefficients(ring, lift_ring, first(basis_by_order[3]))
    input = [[[lower, 2], [terminal, 3]]]
    f_lift = DeRham.liftCoefficients(ring, lift_ring, f)
    @test DeRham._reduce_handoff_terms!(
        copy(input),
        :akr_levelbylevel,
        3,
        f_lift,
        quotient,
        nothing,
        2,
        cache,
        params,
    ) == input
    output = DeRham.compute_frobenius_matrix(
        fe,
        2,
        [2],
        input,
        basis[1:1],
        basis_by_order,
        3,
        params,
        cache,
    )

    lower_row = findfirst(entry -> entry[2] == 2, basis)
    expected = zeros(BigInt, length(basis))
    expected[lower_row] = 6
    terminal_row = findfirst(entry -> entry[2] == 3, basis)
    expected[terminal_row] = 12
    @test [BigInt(lift(ZZ, output[i, 1])) for i in axes(output, 1)] == expected

    lower_degree = DeRham.numerator_degree(quotient, 2)
    lower_cache = DeRham.PolyExpCache(4, params.termorder, [lower_degree, 1], ())
    lower_output = DeRham.compute_frobenius_matrix(
        fe,
        2,
        [2],
        [[(lower, 2)]],
        basis[1:1],
        basis_by_order,
        3,
        params,
        lower_cache,
    )
    expected[terminal_row] = 0
    @test [BigInt(lift(ZZ, lower_output[i, 1])) for i in axes(lower_output, 1)] == expected

    @testset "AKR keeps the generated order-two K3 column" begin
        source_basis = [(one(lift_ring), 1)]
        series_precision = [1, 0, 0]
        transform =
            DeRham.applyFrobeniusToBasis(source_basis, fe, series_precision, 2, params)
        @test transform == [[[prod(gens(lift_ring)), 2]]]
        expected = zeros(BigInt, length(basis))
        expected[[1, 11, 18]] = [4, 12, 4]
        for strategy in
            (DeRham.AKRNaiveDenseReduction(), DeRham.AKRLevelByLevelDenseReduction())
            reductions = DeRham._reducetransform_akr(
                strategy,
                transform,
                S,
                f_lift,
                nothing,
                2,
                cache,
                params,
            )
            column = DeRham.compute_frobenius_matrix(
                fe,
                2,
                series_precision,
                reductions,
                source_basis,
                basis_by_order,
                3,
                params,
                lower_cache,
            )
            @test size(column) == (length(basis), 1)
            @test [BigInt(lift(ZZ, column[i, 1])) for i in axes(column, 1)] == expected
        end
    end

    projection_context = DeRham._cohomology_projection_context(
        fe,
        basis_by_order,
        3,
        params,
        cache;
        max_cached_order = 2,
    )
    DeRham._precomputed_dense_reduction(projection_context, 3)
    @test collect(keys(projection_context.standard_reductions)) == [2]
    cached_inverse, cached_monomials = projection_context.standard_reductions[2]
    DeRham._project_single_numerator(projection_context, lower, 2)
    @test projection_context.standard_reductions[2][1] === cached_inverse
    @test projection_context.standard_reductions[2][2] === cached_monomials

    @testset "Frobenius projection caches the highest order when repeated" begin
        repeated_terms = [first(input), [[2 * terminal, 3]]]
        prepare(reductions) = DeRham._prepare_frobenius_projection(
            fe,
            [2, 2, 2],
            reductions,
            basis[1:length(reductions)],
            basis_by_order,
            3,
            params,
            cache,
        )
        single = prepare(input)
        @test single.reduction === nothing
        DeRham._project_single_numerator(single.projection, terminal, 3)
        @test collect(keys(single.projection.standard_reductions)) == [2]

        repeated = prepare(repeated_terms)
        @test repeated.reduction === nothing
        first_column = DeRham._project_single_numerator(repeated.projection, terminal, 3)
        inverse, monomials = repeated.projection.standard_reductions[3]
        numerator_degrees = [
            DeRham.numerator_degree(quotient, order) for
            order in DeRham.pole_orders(quotient)
        ]
        numerator_cache = DeRham.PolyExpCache(4, params.termorder, numerator_degrees, ())
        cached_projection = merge(repeated.projection, (; cache = numerator_cache))
        @test DeRham._project_single_numerator(cached_projection, 2 * terminal, 3) ==
              2 * first_column
        @test repeated.projection.standard_reductions[3][1] === inverse
        @test repeated.projection.standard_reductions[3][2] === monomials
    end

    terminal_exponents = cache[DeRham.numerator_degree(quotient, 3)]
    terminal_column = findfirst(==(exponent_vector(terminal, 1)), terminal_exponents)
    overlapping_map = zero_matrix(ring, length(basis), length(terminal_exponents))
    overlapping_map[lower_row, terminal_column] = ring(1)
    projection = DeRham.PrecomputedDenseReduction(overlapping_map, 3, fe, cache)
    expected_column = zero_matrix(ring, length(basis), 1)
    expected_column[lower_row, 1] = ring(1)
    divided = DeRham._assemble_frobenius_matrix(
        fe,
        2,
        [3],
        input,
        basis[1:1],
        params,
        ring,
        length(basis),
        (_, _) -> expected_column,
    )
    expected = zeros(BigInt, length(basis))
    expected[lower_row] = 3
    @test [BigInt(lift(ZZ, divided[i, 1])) for i in axes(divided, 1)] == expected

    context = (; fe, cache)
    @test DeRham.dense_reduce(projection, terminal, 3, :basis, context) == expected_column
    @test iszero(DeRham.dense_reduce(projection, zero(lift_ring), 3, :basis, context))
    degree = DeRham.numerator_degree(quotient, 3)
    other_cache = DeRham.PolyExpCache(4, :lex, [degree], [])
    @test_throws r"must match the source monomial layout" DeRham.dense_reduce(
        projection,
        terminal,
        3,
        :basis,
        (; fe, cache = other_cache),
    )
    for numerator in (one(lift_ring), terminal + one(lift_ring))
        @test_throws r"numerator must be homogeneous" DeRham.dense_reduce(
            projection,
            numerator,
            3,
            :basis,
            context,
        )
    end
    @test_throws r"starts at 3" DeRham.dense_reduce(
        projection,
        [lower, 2],
        3,
        :basis,
        context,
    )
    _, (u, _, _) = polynomial_ring(ring, ["x", "y", "z"])
    @test_throws r"numerator must match the cache's variable count" DeRham.dense_reduce(
        projection,
        u^8,
        3,
        :basis,
        context,
    )
end
