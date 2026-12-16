@testset "Cyclic cover quotients and series" begin
    @test DeRham.CyclicCoverQuotient(1, 4, 2, 1) == DeRham.DoubleCoverQuotient(1, 4)
    P = DeRham.CyclicCoverQuotient(2, 9, 3, 2)
    @test DeRham.pole_orders(P) == 1:3
    @test DeRham.terminal_pole_order(P) == 3
    @test [DeRham.numerator_degree(P, m) for m = 1:3] == [3, 12, 21]
    @test [DeRham.pole_exponent(P, m) for m = 1:3] == [2, 5, 8]
    @test [DeRham.reduction_scalar(P, m) for m = 1:3] == [QQ(3, 2), QQ(3, 5), QQ(3, 8)]
    @test_throws ArgumentError DeRham.CyclicCoverQuotient(2, 4, 3, 1)
    @test_throws ArgumentError DeRham.CyclicCoverQuotient(2, 9, 3, 3)
    @test DeRham.computeD(3, 1, 3) == [QQ(14, 9), QQ(-7, 9), QQ(2, 9)]
    for k in (1, 2, 5)
        @test DeRham.computeD(5, k, 2) == DeRham.computeD_half_integral(5, k)
    end
end

@testset "Empty cyclic cover selection" begin
    _, (x, z) = polynomial_ring(GF(7), [:x, :z])
    cover = DeRham.CyclicCover(x^3 + z^3, 3)
    for algorithm in (:default, :depthfirst, :pchunk, :varbyvar)
        @test_throws r"S=\[\] leaves too few exponents" DeRham.zeta_coefficients(
            cover;
            S = Int[],
            changef = false,
            series_precision = 1,
            algorithm_precision = 3,
            algorithm,
        )
    end
    exponents = [2, 0]
    @test_throws ArgumentError DeRham.rev_chooseV(exponents, 3, Int[])
    @test exponents == [2, 0]
end

@testset "Default selection for a cubic cover of projective three-space" begin
    branch = DeRham.fermat_hypersurface(4, 3, 13)
    cover = DeRham.CyclicCover(branch, 3)
    @test DeRham._resolve_controlled_selection(cover, [-1]) == [0, 1, 2]
end

@testset "Cyclic cover input and character permutation" begin
    _, (x, z) = polynomial_ring(GF(11), [:x, :z])
    cover = DeRham.CyclicCover(x^3 + z^3, 3)
    @test DeRham.check_input(cover) === nothing
    @test DeRham.frobenius_term_pole_order(cover, 2, 1, 0) == (1, 8)
    quartic = x^4 + z^4
    @test DeRham.CyclicCover(quartic, 2) === DeRham.DoubleCover(quartic)
    singular = DeRham.CyclicCover(x^2*z, 3)
    @test_throws r"smooth" DeRham.check_input(singular)
    for (compute, args) in (
        (DeRham.zeta_coefficients, ()),
        (DeRham.zeta_coefficients_with_precision, (1,)),
        (DeRham.zeta_coefficients_with_precision, ([1, 1],)),
        (DeRham.frobenius_matrix_with_precision, (1,)),
        (DeRham.frobenius_matrix_with_precision, ([1, 1],)),
        (DeRham.frobenius_matrix_with_precision, ([0, 0],)),
    )
        @test compute(singular, args...; precision_theorem = :auto) === false
        @test_throws ArgumentError compute(
            singular,
            args...;
            precision_theorem = DeRham.CostaPrecision(),
        )
    end

    _, (s, t) = polynomial_ring(GF(5), [:s, :t])
    boundary = DeRham.CyclicCover(s^3 + t^3, 3)
    @test_throws r"greater than 5" DeRham.check_input(boundary)
    @test_throws r"the characteristic must be greater than 5" DeRham.zeta_coefficients(
        boundary,
    )
    @test !DeRham.applies(DeRham.CostaPrecision(), boundary, 5, [1, 1])
    @test !DeRham.applies(DeRham.AKRToricPrecision(), boundary, 5, [1, 1])

    basis = DeRham.get_basis_of_cohomology(cover)
    @test [(entry[3], entry[2]) for entry in basis] == [(1, 2), (2, 1)]
    matrix = DeRham.frobenius_matrix_with_precision(cover, 1; changef = false)
    for i in eachindex(basis), j in eachindex(basis)
        if basis[i][3] == mod(11 * basis[j][3], 3)
            @test !iszero(matrix[i, j])
        else
            @test iszero(matrix[i, j])
        end
    end
end
