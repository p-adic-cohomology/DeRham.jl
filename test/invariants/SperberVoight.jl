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
end
