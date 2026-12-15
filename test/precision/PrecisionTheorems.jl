@testset "Automatic precision plans" begin
    function automatic_info(fe, hodge_numbers)
        unit = one(DeRham.polynomial(fe))
        basis =
            [(unit, m) for (m, count) in enumerate(reverse(hodge_numbers)) for _ = 1:count]
        return DeRham.calculate_precision_information(fe, basis)
    end

    @testset "Small characteristic fallback" begin
        _, (x, y, z) = polynomial_ring(GF(3), ["x", "y", "z"])
        cubic = DeRham.ProjectiveHypersurface(y^2*z - x^3 + x*z^2)
        @test automatic_info(cubic, [1, 1])[3:4] == ([2, 3], 5)

        _, (x, y, z) = polynomial_ring(GF(2), ["x", "y", "z"])
        quartic = DeRham.ProjectiveHypersurface(x^3*y + y^3*z + z^3*x)
        @test automatic_info(quartic, [3, 3])[3:4] == ([7, 8], 19)
    end

    @testset "Nondegenerate projective models" begin
        for (n, d, p, hodge_numbers, series, working) in (
            (2, 3, 7, [1, 1], [2, 2], 3),
            (2, 4, 11, [3, 3], [3, 3], 5),
            (3, 3, 5, [0, 6, 0], [1, 3, 1], 4),
            (3, 4, 3, [1, 19, 1], [7, 7, 8], 16),
        )
            f = DeRham.fermat_hypersurface(n + 1, d, p)
            fe = DeRham.ProjectiveHypersurface(f)
            polygon, r_m, N_m, M = automatic_info(fe, hodge_numbers)
            @test (N_m, M) == (series, working)
            @test DeRham.is_Ssmooth(f, Int[])
            @test DeRham._nondegenerate_working_precision(fe, p, polygon, r_m, N_m, M) ==
                  working
        end
    end

    @testset "Double covers" begin
        cover(n, p) = DeRham.DoubleCover(DeRham.fermat_hypersurface(n + 1, 4, p))
        @test automatic_info(cover(1, 5), [1, 1])[3:4] == ([2, 3], 5)
        @test automatic_info(cover(2, 7), [0, 7, 0])[3:4] == ([1, 4, 1], 6)
        @test_throws r"automatic precision is unavailable" automatic_info(
            cover(1, 3),
            [1, 1],
        )
        @test_throws r"automatic precision is unavailable" automatic_info(
            cover(2, 5),
            [0, 7, 0],
        )
    end
end

@testset "Projective precision theorems" begin
    f = DeRham.fermat_hypersurface(3, 6, 17)
    fe = DeRham.ProjectiveHypersurface(f)
    polygon = DeRham.hodge_polygon(2, 6)
    r_m = [1, 1]
    @test DeRham.applies(AKRPrecision(), fe, 17, r_m)
    @test DeRham.applies(CostaPrecision(), fe, 17, r_m)
    @test DeRham._series_and_working_precision(
        fe,
        17,
        polygon,
        r_m;
        precision_theorem = AKRPrecision(),
    ) == ([2, 1], 2)
    @test DeRham._series_and_working_precision(
        fe,
        17,
        polygon,
        r_m;
        precision_theorem = CostaPrecision(),
    ) == ([6, 6], 6)

    cover = DeRham.DoubleCover(f)
    @test !DeRham.applies(AKRPrecision(), cover, 17, r_m)
    @test_throws r"AKRPrecision requires a smooth projective hypersurface" DeRham._series_and_working_precision(
        cover,
        17,
        polygon,
        r_m;
        precision_theorem = AKRPrecision(),
    )

    _, (x, y, z) = polynomial_ring(GF(3), ["x", "y", "z"])
    cubic = DeRham.ProjectiveHypersurface(y^2*z - x^3 + x*z^2)
    @test DeRham.applies(AKRPrecision(), cubic, 3, r_m)
    @test !DeRham.applies(CostaPrecision(), cubic, 3, r_m)
    @test_throws r"CostaPrecision requires the defining degree to be prime to p" DeRham._series_and_working_precision(
        cubic,
        3,
        DeRham.hodge_polygon(2, 3),
        r_m;
        precision_theorem = CostaPrecision(),
    )
end

@testset "Costa applicability requires smooth homogeneous models" begin
    theorem = CostaPrecision()
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    @test !DeRham.applies(theorem, DeRham.ProjectiveHypersurface(x*y*z), 7, [1, 1])

    _, (u, v) = polynomial_ring(GF(5), ["u", "v"])
    @test !DeRham.applies(theorem, DeRham.DoubleCover(u^4), 5, [1, 1])
    @test !DeRham.applies(theorem, DeRham.DoubleCover(u^4 + v), 5, [1, 1])
    @test DeRham.applies(theorem, DeRham.DoubleCover(u^4 + v^4), 5, [1, 1])
end

@testset "AKR and Costa applicability checks relative precision" begin
    fe = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(4, 5, 2))
    for theorem in (AKRPrecision(), CostaPrecision())
        @test DeRham.applies(theorem, fe, 2, [1, 1, 1])
        @test !DeRham.applies(theorem, fe, 2, [0, 1, 1])
        @test !DeRham.applies(theorem, fe, 2, [1, 1])
        @test !DeRham.applies(theorem, fe, 2, [1, -1, 1])
    end
end

@testset "Toric precision theorem" begin
    theorem = AKRToricPrecision()
    cover = DeRham.DoubleCover(DeRham.fermat_hypersurface(2, 4, 7))
    @test_throws ArgumentError zeta_coefficients_with_precision(
        cover,
        [1];
        precision_theorem = theorem,
        changef = false,
    )

    cover_polygon = DeRham.SlopesPolygon([1, 1])
    cubic(p) = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(4, 3, p))
    cubic_polygon = DeRham.SlopesPolygon([0, 6, 0])
    for (fe, p, polygon, r_m, expected) in (
        (cover, 7, cover_polygon, [0, 3], ([1, 3], 5)),
        (cubic(7), 7, cubic_polygon, [1, 0, 1], ([3, 1, 1], 3)),
        (cubic(11), 11, cubic_polygon, [3, 0, 2], ([5, 1, 2], 7)),
    )
        @test DeRham.applies(theorem, fe, p, r_m)
        @test DeRham._series_and_working_precision(
            fe,
            p,
            polygon,
            r_m;
            precision_theorem = theorem,
        ) == expected
    end

    @test !DeRham.applies(theorem, cover, 7, [0, 4])
    @test_throws r"requires p ≥ 2\(w\+1\) \+ maximum\(r_m\) = 8" DeRham._series_and_working_precision(
        cover,
        7,
        cover_polygon,
        [0, 4];
        precision_theorem = theorem,
    )

    small_cover = DeRham.DoubleCover(DeRham.fermat_hypersurface(2, 4, 3))
    @test !DeRham.applies(theorem, small_cover, 3, [0, 0])
    @test_throws r"p > 2n\+1" DeRham._series_and_working_precision(
        small_cover,
        3,
        cover_polygon,
        [0, 0];
        precision_theorem = theorem,
    )

    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    degenerate = DeRham.ProjectiveHypersurface(y^2*z - x^3 + x*z^2)
    @test !DeRham.applies(theorem, degenerate, 7, [1, 1])
    @test_throws r"requires a nondegenerate projective hypersurface" DeRham._series_and_working_precision(
        degenerate,
        7,
        cover_polygon,
        [1, 1];
        precision_theorem = theorem,
    )
end

@testset "Double-cover branch degree divisible by the characteristic" begin
    _, (x, z) = polynomial_ring(GF(7), ["x", "z"])
    cover = DeRham.DoubleCover(x^14 + x*z^13 + z^14)
    theorem = AKRToricPrecision()
    r_m = [0, 0]
    @test !DeRham.applies(theorem, cover, 7, r_m)
    @test_throws ArgumentError frobenius_matrix_with_precision(
        cover,
        r_m;
        precision_theorem = theorem,
    )
    @test_throws ArgumentError frobenius_matrix_with_precision(cover, r_m)
end

@testset "Toric precision agrees with CHK for projective hypersurfaces" begin
    theorem = AKRToricPrecision()
    for (p, n, d) in ((7, 2, 3), (11, 2, 4), (11, 3, 3), (17, 3, 4))
        fe = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(n + 1, d, p))
        polygon = DeRham.hodge_polygon(n, d)
        for r_m in (zeros(Int, n), [isodd(m) ? m : 0 for m = 1:n], fill(p - 2n, n))
            chk_lengths = [r == 0 ? 0 : n + r - m for (m, r) in enumerate(r_m)]
            chk_precision = maximum(eachindex(r_m)) do m
                argument = max(0, p * (m + chk_lengths[m] - 1) - 1)
                loss = valuation(ZZ(factorial(big(argument))), p)
                return r_m[m] + max(0, loss - (m - 1))
            end
            @test DeRham._series_and_working_precision(
                fe,
                p,
                polygon,
                r_m;
                precision_theorem = theorem,
            ) == (max.(chk_lengths, 1), chk_precision)
        end
    end
end

"""
Frobenius residues for the double cover branched along `x^4 + y^4` over `GF(11)`.
Computed on `d8d90bb` with `frobenius_matrix_with_precision` using
`CostaPrecision()`, relative precision `[9, 9]`, the default cohomology basis
in pole orders 1 and 2, and `changef = false`. The lifted columns are reduced
modulo `11^8` and `11^7` respectively.
"""
const TORIC_QUARTIC_FROBENIUS_RESIDUES = [0 15977670; 83244029 0]

@testset "Toric double-cover Frobenius precision" begin
    p = 11
    fermat = DeRham.DoubleCover(DeRham.fermat_hypersurface(2, 4, p))
    _, (x, y) = polynomial_ring(GF(p), ["x", "y"])
    quartic = DeRham.DoubleCover(x^4 + y^4)
    for (fe, request, lengths, minimum_working) in
        ((fermat, 7, [8, 7], 15), (quartic, [6, 6], [7, 6], 13))
        r_m = request isa Integer ? fill(request, 2) : request
        basis = DeRham.get_basis_of_cohomology(fe)
        theorem = AKRToricPrecision()
        _, _, N_m, M = DeRham.precision_information_user_r_m(
            fe,
            r_m;
            basis,
            precision_theorem = theorem,
        )
        @test N_m == lengths
        @test M >= minimum_working

        computed = frobenius_matrix_with_precision(
            fe,
            request;
            basis,
            changef = false,
            precision_theorem = theorem,
        )
        @test size(computed) == (2, 2)
        for (column, (_, m)) in enumerate(basis)
            digits = r_m[m] + 2 - m
            column_modulus = p^digits
            @test iszero(rem(modulus(base_ring(computed)), column_modulus))
            actual = [
                mod(lift(ZZ, computed[row, column]), column_modulus) for
                row in axes(computed, 1)
            ]
            @test actual ==
                  mod.(TORIC_QUARTIC_FROBENIUS_RESIDUES[:, column], column_modulus)
        end
    end
end

@testset "Matrix-only precision on a double quadric" begin
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    cover = DeRham.DoubleCover(x^2 + y^2 + z^2)
    computed = frobenius_matrix_with_precision(
        cover,
        [1, 0, 1];
        precision_theorem = AKRToricPrecision(),
        S = [2],
        algorithm = :depthfirst,
        changef = false,
    )
    @test size(computed) == (1, 1)
    @test iszero(rem(modulus(base_ring(computed)), 7))
    @test iszero(mod(lift(ZZ, computed[1, 1]), 7))

    precision_theorem = AKRToricPrecision()
    default_matrix = frobenius_matrix_with_precision(cover, [1, 0, 1]; precision_theorem)
    @test size(default_matrix) == (1, 1)
    @test iszero(rem(modulus(base_ring(default_matrix)), 7))
    @test iszero(mod(lift(ZZ, default_matrix[1, 1]), 7))
    @test zeta_coefficients_with_precision(cover, [1, 0, 1]; precision_theorem) ==
          ZZ.([7, 1])
end

@testset "Toric matrix precision requested on an empty cyclic-cover piece" begin
    p = 13
    cover = DeRham.CyclicCover(DeRham.fermat_hypersurface(3, 3, p), 3)
    computed = frobenius_matrix_with_precision(
        cover,
        [1, 0, 0];
        precision_theorem = AKRToricPrecision(),
    )
    @test size(computed) == (6, 6)
    @test iszero(rem(modulus(base_ring(computed)), p))
    field = GF(p)
    ring, T = polynomial_ring(field, :T)
    reduced = map_entries(entry -> field(lift(ZZ, entry)), computed)
    @test charpoly(ring, reduced) == (T - field(p))^6
end

@testset "Toric precision with empty primitive cohomology" begin
    conic = DeRham.fermat_hypersurface(3, 2, 5)
    fm, coefficients = zeta_coefficients(
        conic;
        precision_theorem = AKRToricPrecision(),
        controlled_reduction_method = :nondegenerate,
        changef = false,
        givefrobmat = true,
    )
    @test coefficients == zeta_coefficients(conic; changef = false) == ZZ.([1])
    @test size(fm) == (0, 0)
end

@testset "Precision theorem entry points" begin
    f = DeRham.fermat_hypersurface(3, 3, 7)
    fe = DeRham.ProjectiveHypersurface(f)
    basis = DeRham.get_basis_of_cohomology(f)
    precision_theorem = AKRPrecision()
    auto = DeRham.calculate_precision_information(f)
    @test DeRham.calculate_precision_information(fe, basis; precision_theorem = :auto) ==
          auto
    lower_bound = DeRham.calculate_precision_information(
        fe,
        basis;
        precision_theorem,
        relative_precision = [3, 1],
    )
    @test lower_bound[2] == [3, 2]
    @test DeRham.precision_information_max_auto_r_m(f, [3, 1]; basis, precision_theorem) ==
          lower_bound
    @test DeRham.precision_information_max_auto_r(fe, 1; basis, precision_theorem) == auto
    @test DeRham.precision_information_max_auto_r_m(
        f,
        Iterators.Stateful([1, 1]);
        basis,
        precision_theorem,
    ) == auto
    @test DeRham.precision_information_user_r_m(fe, [1, 1]; basis, precision_theorem)[3:4] ==
          ([2, 1], 2)
    @test DeRham.precision_information_user_r_m(
        fe,
        Iterators.Stateful([1, 1]);
        basis,
        precision_theorem,
    )[2:4] == ([1, 1], [2, 1], 2)
    @test DeRham.precision_information_user_r(f, 1; basis, precision_theorem)[3:4] ==
          ([2, 1], 2)
    @test DeRham.precision_information(fe; precision_theorem) == auto
    @test DeRham.precision_information_auto(fe, GF(7); basis, precision_theorem) == auto

    mktemp() do _, io
        redirect_stdout(io) do
            DeRham.precision_information(f, basis; precision_theorem, verbose = 1)
        end
        seekstart(io)
        @test occursin("Using AKRPrecision for Frobenius precision", read(io, String))
    end

    expected = ZZ.([7, 1, 1])
    @test zeta_coefficients(f; precision_theorem, changef = false) == expected
    _, (u, v, w) = polynomial_ring(ZZ, ["u", "v", "w"])
    @test zeta_coefficients(u^3 + v^3 + w^3, 7; precision_theorem, changef = false) ==
          expected
    @test zeta_coefficients_with_precision(fe, 1; precision_theorem, changef = false) ==
          expected
    @test size(frobenius_matrix_with_precision(fe, [1, 2]; precision_theorem)) == (2, 2)
    @test iszero(frobenius_matrix_with_precision(f, 0; precision_theorem))

    exact_r_m = ZZ.([1, 1])
    @test size(frobenius_matrix_with_precision(f, exact_r_m)) == (2, 2)
    @test zeta_coefficients_with_precision(f, exact_r_m) == expected

    branch = DeRham.fermat_hypersurface(2, 4, 5)
    cover = DeRham.DoubleCover(branch)
    costa = CostaPrecision()
    cover_plan = DeRham.calculate_precision_information(
        cover;
        precision_theorem = costa,
        relative_precision = [3, 1],
    )
    @test cover_plan[2:4] == ([3, 2], [5, 3], 8)
    @test DeRham.precision_information_auto(cover, GF(5); precision_theorem = costa) ==
          DeRham.precision_information(cover; precision_theorem = costa)
    @test zeta_coefficients(
        cover;
        relative_precision = [3, 1],
        precision_theorem = costa,
    ) == ZZ.([5, -2, 1])
    @test zeta_coefficients_with_precision(cover, 1; precision_theorem = costa) ==
          ZZ.([5, -2, 1])
    @test zeta_coefficients_with_precision(
        cover,
        0;
        series_precision = [5, 3],
        algorithm_precision = 8,
    ) == ZZ.([5, -2, 1])
    @test size(frobenius_matrix_with_precision(cover, 1; precision_theorem = costa)) ==
          (2, 2)

    @test_throws r"precision_theorem must be :auto or a PrecisionTheorem instance" zeta_coefficients(
        fe;
        precision_theorem = :akr,
    )
    @test_throws r"precision_theorem cannot be combined" zeta_coefficients(
        fe;
        precision_info = auto,
        precision_theorem,
    )
    @test_throws r"precision_theorem cannot be combined" zeta_coefficients(
        cover;
        series_precision = 2,
        algorithm_precision = 4,
        precision_theorem = costa,
    )
    @test_throws r"precision_theorem cannot be combined" frobenius_matrix_with_precision(
        cover,
        0;
        algorithm_precision = 4,
        precision_theorem = costa,
    )
    @test_throws r"precision_theorem cannot be combined" zeta_coefficients_with_precision(
        f,
        [1, 1],
        [1, 2],
        [2, 2],
        3;
        precision_theorem,
    )
    @test_throws r"explicit precision keywords are not supported" zeta_coefficients(
        fe;
        relative_precision = 1,
        precision_theorem,
    )
    @test_throws r"AKRPrecision requires a smooth projective hypersurface" zeta_coefficients(
        cover;
        precision_theorem,
    )
end

@testset "Relative precision conversion" begin
    @test DeRham._relative_precision_request(7, 2, (1 // 1, 2.0)) == [1, 2]
    @test_throws ArgumentError DeRham._relative_precision_request(7, 2, ("1", 2))
    @test_throws ArgumentError DeRham._relative_precision_request(
        7,
        2,
        [ZZ(typemax(Int)) + 1, ZZ(1)],
    )
end

@testset "Inapplicable precision theorem requests" begin
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    precision_theorem = AKRPrecision()
    for f in (x^3, x^3 + y^3)
        @test_throws ArgumentError zeta_coefficients(
            f;
            precision_theorem,
            controlled_reduction_method = :Ssmooth,
            changef = false,
        )
    end
    f = x^3 + y^3 + z^3
    @test_throws ArgumentError zeta_coefficients_with_precision(
        f,
        [1.5, 1];
        precision_theorem,
    )
    @test_throws ArgumentError frobenius_matrix_with_precision(
        f,
        [1.5, 1];
        precision_theorem,
    )
end
