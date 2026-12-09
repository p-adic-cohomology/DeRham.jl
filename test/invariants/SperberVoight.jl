@testset "Sperber–Voight factorial units" begin
    units = DeRham._sperber_voight_factorial_units(Set((0, 2, 3, 10, 29)), 3, big(81))
    @test units == Dict(0 => 1, 2 => 2, 3 => 2, 10 => 7, 29 => 31)
end

@testset "Sperber–Voight free splitting carries and collisions" begin
    p = 3
    modulus = big(81)
    support = [(2, 2), (1, 3), (0, 4)]
    splitting = DeRham._sperber_voight_splitting_table(p, 4, modulus)
    weighted = repeat(splitting, 1, length(support))
    partial = DeRham._sperber_voight_free_splitting(
        support,
        eachindex(support),
        weighted,
        p,
        modulus,
    )
    @test partial[4+1][(4, 12)] == 54
end

@testset "Sperber–Voight projective Cartier" begin
    @test Base.ispublic(DeRham, :sperber_voight_frobenius_matrix)
    @test !Base.isexported(DeRham, :sperber_voight_frobenius_matrix)
    @test DeRham._sperber_voight_last_pole(3, 3) == 10

    _, (x, y) = polynomial_ring(GF(3), ["x", "y"])
    f = x^2 + y^2
    result = DeRham.sperber_voight_frobenius_matrix(
        DeRham.ProjectiveHypersurface(f);
        algorithm_precision = 3,
    )
    @test result.basis == [(1, 1)]
    @test size(result.matrix) == (1, 1)
    @test lift(ZZ, result.matrix[1, 1]) == 24
    for method in (:residue_classes, :grouped, :harvey_window)
        forced = DeRham.sperber_voight_frobenius_matrix(
            f;
            algorithm_precision = 3,
            cartier_method = method,
        )
        @test forced.basis == result.basis
        @test forced.matrix == result.matrix
    end
    @test_throws ArgumentError DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = 3,
        cartier_method = :invalid,
    )
    truncated = DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = 3,
        series_precision = 0,
    )
    @test iszero(truncated.matrix)
    @test_throws ArgumentError DeRham.sperber_voight_frobenius_matrix(
        x^2;
        algorithm_precision = 2,
    )
    @test_throws ArgumentError DeRham.sperber_voight_frobenius_matrix(
        x^3 + y^3;
        algorithm_precision = 2,
    )

    _, (u, v, w) = polynomial_ring(GF(5), ["u", "v", "w"])
    @testset "Positive cutoff column coordinates" begin
        truncated = DeRham.sperber_voight_frobenius_matrix(
            u^3 + v^3 + w^3;
            algorithm_precision = 4,
            series_precision = 1,
        )
        @test truncated.basis == [(1, 1, 1), (2, 2, 2)]
        @test modulus(base_ring(truncated.matrix)) == 625
        @test [lift(ZZ, truncated.matrix[i, j]) for i = 1:2, j = 1:2] == [0 620; 0 0]
    end
    lifted = DeRham._sperber_voight_lift(u^3 + v^3 + 2w^3, 5, 3)
    @test lift(ZZ, coeff(lifted, [0, 0, 3])) == 57
    conic = DeRham.sperber_voight_frobenius_matrix(u^2 + v^2 + w^2; algorithm_precision = 2)
    @test isempty(conic.basis)
    @test size(conic.matrix) == (0, 0)
    setup = DeRham._sperber_voight_reduction(lifted, 5, 3, Val(3))
    @test setup.basis == [(1, 1, 1), (2, 2, 2)]
    layers = [Dict{NTuple{3,Int},BigInt}() for _ = 1:3]
    layers[3][(6, 0, 0)] = 1
    layers[3][(1, 4, 1)] = 1
    @test_throws ArgumentError DeRham.dense_reduce(setup, layers, 2, :basis, (;))
    @test_throws ArgumentError DeRham.dense_reduce(setup, layers, 3, :pole, (;))
    @test DeRham.dense_reduce(setup, layers, 3, :basis, (;)) == [56, 41]

    @testset "Mixed Jacobian pivot" begin
        mixed = DeRham._sperber_voight_lift(u^3 + v^3 + w^3 + u^2*v, 5, 3)
        mixed_setup = DeRham._sperber_voight_reduction(mixed, 5, 3, Val(3))
        @test mixed_setup.basis == [(1, 1, 1), (3, 1, 2)]
        mixed_layers =
            [Dict{NTuple{3,Int},BigInt}(), Dict{NTuple{3,Int},BigInt}((0, 2, 1) => 1)]
        @test DeRham.dense_reduce(mixed_setup, mixed_layers, 2, :basis, (;)) ==
              [0, mod(-invmod(3, 5^3), 5^3)]
    end
end

@testset "Sperber–Voight residue classes with several mixed terms" begin
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    f = -x^3 - x*z^2 + y^2*z - z^3
    residue = DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = 4,
        cartier_method = :residue_classes,
    )
    grouped = DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = 4,
        cartier_method = :grouped,
    )
    @test residue.basis == grouped.basis
    @test residue.matrix == grouped.matrix
    A = residue.matrix
    @test lift(ZZ, -(A[1, 1] + A[2, 2])) == mod(-3*7, 7^4)
    @test lift(ZZ, A[1, 1]*A[2, 2] - A[1, 2]*A[2, 1]) == 7^3
end

@testset "Harvey window coefficients of powers" begin
    p = 7
    modulus = big(p)^3
    R, = residue_ring(ZZ, modulus)
    _, (x, y, z) = polynomial_ring(R, ["x", "y", "z"])
    f = 3x^4 + 2x^3*y - x^2*y*z + 5y^4 + 7x*z^3 - z^4 + 4y^2*z^2 + x*y^2*z
    window = DeRham._harvey_window(f, p, modulus, 2p - 1)
    for n in (1, 6, p, 2p - 1)
        power = f^n
        @test all(1:length(power)) do i
            exponent = Tuple(exponent_vector(power, i))
            DeRham._harvey_window_coefficient(window, n, exponent) ==
            lift(ZZ, coeff(power, i))
        end
    end
    @test iszero(DeRham._harvey_window_coefficient(window, 2, (9, 0, 0)))
    @test iszero(DeRham._harvey_window_coefficient(window, 2, (8, -1, 1)))
    @test_throws ArgumentError DeRham._harvey_window(x^7 + y^7 + z^7, p, modulus, 1)
end

@testset "Sperber–Voight Harvey window matches grouped powers" begin
    _, (x, y, z) = polynomial_ring(GF(11), ["x", "y", "z"])
    f = x^4 + 2y^4 + 3z^4 - x^2*y*z + 5x*y^3 + y*z^3 - 4x^3*z
    grouped = DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = 3,
        cartier_method = :grouped,
    )
    window = DeRham.sperber_voight_frobenius_matrix(
        f;
        algorithm_precision = 3,
        cartier_method = :harvey_window,
    )
    @test window.basis == grouped.basis
    @test window.matrix == grouped.matrix
end
