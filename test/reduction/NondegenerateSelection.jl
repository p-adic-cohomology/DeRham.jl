using Random: seed!

@testset "controlled reduction method selection" begin
    f = DeRham.fermat_hypersurface(3, 3, 7)
    fe = DeRham.ProjectiveHypersurface(f)
    defaults = (;
        S = [-1],
        algorithm = :default,
        changef = false,
        recurrence = :finitediff,
        use_gpu = false,
        use_threads = false,
        context = nothing,
        dense_reduction = nothing,
        handoff_pole_order = nothing,
    )
    function choose(frontend, method; kwargs...)
        options = merge(defaults, (; kwargs...))
        return DeRham._select_controlled_reduction_method(
            frontend,
            method,
            options.S,
            options.algorithm,
            options.changef,
            0,
            options.recurrence,
            options,
        )
    end

    @test choose(fe, :auto) === (fe, :nondegenerate)
    @test choose(fe, :auto; changef = true) === (fe, :nondegenerate)
    @test choose(fe, :Ssmooth) === (fe, :Ssmooth)
    @test_throws ArgumentError choose(fe, :unknown_method)

    @testset "model search propagates callback exceptions" begin
        params = (; verbose = 0)
        @test_throws InterruptException DeRham._find_Ssmooth_model(f, params, true) do _
            throw(InterruptException())
        end
        unexpected = ArgumentError("unexpected setup failure")
        @test_throws unexpected DeRham._find_Ssmooth_model(f, params, true) do _
            throw(unexpected)
        end
    end

    for options in (
        (; S = Int[]),
        (; S = [2]),
        (; use_gpu = true),
        (; use_threads = true),
        (; recurrence = :sqrt),
        (; algorithm = :akr),
        (; algorithm = :akr_naive),
        (; algorithm = :akr_levelbylevel),
        (; context = :precomputed),
        (; dense_reduction = :akr_levelbylevel),
        (; handoff_pole_order = 3),
    )
        @test choose(fe, :auto; options...) === (fe, :Ssmooth)
        @test_throws ArgumentError choose(fe, :nondegenerate; options...)
    end

    e2e_root = joinpath(@__DIR__, "..", "e2e")
    catalogue = E2E.load_example_catalogue(e2e_root)
    records = Dict(record.name => record for record in E2E.load_execution_records(e2e_root))
    dense_septic = records["baseline__vanishing_3"]
    dense_quintic = records["baseline__vanishing_2"]
    record_frontend(record) = DeRham.ProjectiveHypersurface(
        E2E.Common.build_input(catalogue.examples[record.example], record),
    )
    septic = record_frontend(dense_septic)
    quintic = record_frontend(dense_quintic)
    sparse = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(3, 7, 11))
    @test choose(septic, :auto) === (septic, :Ssmooth)
    @test choose(septic, :auto; changef = true) === (septic, :Ssmooth)
    @test choose(septic, :nondegenerate) === (septic, :nondegenerate)
    @test choose(septic, :auto; algorithm = :varbyvar) === (septic, :nondegenerate)
    @test choose(quintic, :auto) === (quintic, :nondegenerate)
    @test choose(sparse, :auto) === (sparse, :nondegenerate)

    @testset "small-characteristic quartic surfaces" begin
        for (name, p) in (
            ("artin_invariant_original_sigma_two_p3", 3),
            ("zenodo_artin_invariant_p5_r202", 5),
            ("zenodo_artin_invariant_p7_r558", 7),
        )
            record = records[name]
            quartic = record_frontend(record)
            @test choose(quartic, :auto; changef = true) === (quartic, :Ssmooth)
            @test choose(quartic, :auto; changef = true, algorithm = :depthfirst) ===
                  (quartic, :Ssmooth)
            @test E2E._priming_controlled_method(
                record,
                catalogue.examples[record.example],
                Dict{Tuple{String,Int},Bool}(),
            ) === :Ssmooth
            diagonal = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(4, 4, p))
            @test choose(diagonal, :auto; changef = true) === (diagonal, :nondegenerate)
        end
        for name in ("zenodo_artin_invariant_p5_r135", "zenodo_artin_invariant_p7_r857")
            dense = record_frontend(records[name])
            @test choose(dense, :auto; changef = true) === (dense, :Ssmooth)
            @test choose(dense, :auto) === (dense, :nondegenerate)
            @test choose(dense, :nondegenerate) === (dense, :nondegenerate)
        end
        quartic = record_frontend(records["artin_invariant_original_sigma_two_p3"])
        model, method = fetch(@async begin
            seed!(292)
            choose(quartic, :nondegenerate; changef = true)
        end)
        @test method === :nondegenerate
        @test DeRham.polynomial(model) != DeRham.polynomial(quartic)
    end

    cover = DeRham.DoubleCover(DeRham.fermat_hypersurface(3, 4, 7))
    @test choose(cover, :auto) === (cover, :Ssmooth)
    @test_throws ArgumentError choose(cover, :nondegenerate)

    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    degenerate = (x + y)^3 - y^3 + z^3
    original = DeRham.ProjectiveHypersurface(degenerate)
    @test choose(original, :auto) === (original, :Ssmooth)
    @test_throws ArgumentError choose(original, :nondegenerate)
    automatic = DeRham.zeta_coefficients(degenerate; changef = false, givefrobmat = true)
    smooth = DeRham.zeta_coefficients(
        degenerate;
        changef = false,
        givefrobmat = true,
        controlled_reduction_method = :Ssmooth,
    )
    @test automatic == smooth
    @test_throws ArgumentError DeRham.frobenius_matrix_with_precision(
        degenerate,
        0;
        changef = false,
        controlled_reduction_method = :nondegenerate,
    )
    @testset "Zero relative precision with automatic model selection" begin
        theorem = DeRham.AKRToricPrecision()
        @test_throws r"requires a nondegenerate projective hypersurface" DeRham.frobenius_matrix_with_precision(
            degenerate,
            [0, 0];
            changef = false,
            precision_theorem = theorem,
        )
        computed = fetch(
            @async begin
                seed!(292)
                DeRham.frobenius_matrix_with_precision(
                    degenerate,
                    [0, 0];
                    changef = true,
                    precision_theorem = theorem,
                )
            end
        )
        @test size(computed) == (2, 2)
        @test iszero(computed)
    end
    @test DeRham.frobenius_matrix_with_precision(f, 1; changef = false) ==
          DeRham.frobenius_matrix_with_precision(
        f,
        [1, 1];
        changef = false,
        controlled_reduction_method = :nondegenerate,
    )
end
