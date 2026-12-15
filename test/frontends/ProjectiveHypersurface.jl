@testset "Projective hypersurface frontend" begin
    Rcurve, (x, y, z) = polynomial_ring(GF(2), ["x", "y", "z"])
    cubic = x^2*y + y^2*z + z^2*x
    cubic_frontend = DeRham.ProjectiveHypersurface(cubic)
    @test DeRham.polynomial(cubic_frontend) === cubic
    @test DeRham.cohomology_quotient(cubic_frontend) == DeRham.HypersurfaceQuotient(2, 3)
    @test DeRham.weight(cubic_frontend) == 1
    @test DeRham.check_input(cubic_frontend) === nothing
    @test DeRham.check_smoothness(cubic)
    @test_throws ArgumentError DeRham.zeta_coefficients(
        cubic_frontend;
        series_precision = 3,
    )
    @test DeRham._supports_sharp_pole_bound(cubic_frontend, 2)
    @test DeRham.zeta_coefficients(cubic_frontend) ==
          DeRham.zeta_coefficients(cubic) ==
          ZZ.([2, 0, 1])
    @test typeof(DeRham.frobenius_term_pole_order(cubic_frontend, 1, 0)) == Int
    @test_throws OverflowError DeRham.frobenius_term_pole_order(
        cubic_frontend,
        1,
        typemax(Int) ÷ 2,
    )

    Rsurface, (a, b, c, d) = polynomial_ring(GF(2), ["a", "b", "c", "d"])
    quartic = a^3*c + a^2*b^2 + a*b*d^2 + a*c^2*d + a*d^3 + b^4 + c^3*d
    quartic_frontend = DeRham.ProjectiveHypersurface(quartic)
    @test DeRham.check_smoothness(quartic)
    @test !DeRham._supports_sharp_pole_bound(quartic_frontend, 2)
    @test DeRham.zeta_coefficients(quartic_frontend) == DeRham.zeta_coefficients(quartic)

    for p in (2, 3, 5), N = 1:3, m = 1:3
        @test DeRham.reduction_prescale(cubic_frontend, p * (N + m - 1)) ==
              factorial(ZZ(p * (N + m - 1) - 1))
        for e = 1:(N+m-1)
            @test DeRham.reduction_prescale(cubic_frontend, p * e) ==
                  factorial(ZZ(p * e - 1))
        end
    end

    for N = 1:4, m = 1:4
        @test DeRham.frobenius_series(cubic_frontend, N, m) == DeRham.computeD(N, m)
        for j = 0:(N-1)
            @test DeRham.frobenius_term_pole_order(cubic_frontend, m, j) == 2 * (m + j)
        end
    end

    for n = 2:5, i = 0:(n-1)
        @test DeRham.reduction_prescale(cubic_frontend, n - i) == factorial(ZZ(n - 1 - i))
    end

    dimension = DeRham.cohomology_quotient(cubic_frontend).n
    p = Int(characteristic(parent(cubic)))
    orders = DeRham.pole_orders(DeRham.cohomology_quotient(cubic_frontend))
    scale_basis = [[nothing, m] for m in orders]
    N_m = [1, 2]
    expected_scale_exponents = [
        dimension - 1 - DeRham._ibm_vp_factorial(p * (m + N_m[m] - 1) - 1, p) for
        m in orders
    ]
    @test DeRham._frobenius_column_scale_exponents(cubic_frontend, p, N_m, scale_basis) ==
          expected_scale_exponents
end

@testset "Exact projective Frobenius series" begin
    reference(N, m) = [
        sum((-1)^(i+j) * binomial(-big(m), i) * binomial(big(i), j) for i = j:(N-1)) for
        j = 0:(N-1)
    ]
    for N = 0:4, m = -2:4
        @test DeRham.computeD(N, m) == reference(N, m)
    end
    for (kind, N) in (("sum", 56), ("product", 57), ("binomial", 85))
        @testset "$kind exceeds Int64" begin
            @test DeRham.computeD(N, 3) == reference(N, 3)
        end
    end
end

@testset "Projective Frobenius with a lattice correction" begin
    _, (a, b, c, d) = polynomial_ring(GF(2), ["a", "b", "c", "d"])
    fermat = a^3 + b^3 + c^3 + d^3
    small_prime = DeRham.ProjectiveHypersurface(fermat)
    @test DeRham._supports_sharp_pole_bound(small_prime, 2)
    @test DeRham.ibm_lattice_correction(2, 3) == 1
    @test DeRham._sharp_series_length(small_prime, 2, 3, 2, 1) == 8

    frobenius = DeRham.frobenius_matrix_with_precision(
        fermat,
        [1, 1, 1];
        S = [0, 1, 2],
        changef = false,
        termorder = :invlex,
        algorithm = :depthfirst,
    )
    @test modulus(base_ring(frobenius)) % 4 == 0
    expected_mod4 = [
        0 0 0 0 0 2
        0 0 0 0 2 0
        0 0 0 2 0 0
        0 0 2 0 0 0
        0 2 0 0 0 0
        2 0 0 0 0 0
    ]
    @test [
        mod(lift(ZZ, frobenius[i, j]), 4) for
        i in axes(frobenius, 1), j in axes(frobenius, 2)
    ] == expected_mod4
end
