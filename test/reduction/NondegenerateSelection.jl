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
    @test DeRham.frobenius_matrix_with_precision(f, 1; changef = false) ==
          DeRham.frobenius_matrix_with_precision(
        f,
        [1, 1];
        changef = false,
        controlled_reduction_method = :nondegenerate,
    )
end
