@testset "artin_invariant" begin
    @testset "matrix method" begin
        p = 3
        _, (x, y, z, w) = polynomial_ring(GF(p), ["x", "y", "z", "w"])
        fermat = x^4 + y^4 + z^4 + w^4
        F = DeRham.frobenius_matrix_with_precision(fermat, [0, 1, 2])
        @test F !== false
        @test F isa MatElem
        @test size(F) == (21, 21)
        @test DeRham.artin_invariant(F) == 1
        @test DeRham.domino_u02_type(F, 1) == [1]
        @test DeRham.artin_invariant(F, 1) == DeRham.artin_invariant(F)
        F_array = [F[row, column] for row in axes(F, 1), column in axes(F, 2)]
        @test DeRham.artin_invariant(F_array) == 1

        basis = DeRham.get_basis_of_cohomology(fermat)
        request = [0, 1, 2]
        plan = DeRham.precision_information_user_r_m(fermat, request; basis)
        @test DeRham.precision_information_user_r_m(
            fermat,
            request;
            basis = Tuple(basis),
        ) == plan
        @test DeRham.precision_information_user_r_m(
            fermat,
            request;
            basis = view(basis, :),
        ) == plan
        offset_basis = copy(basis)
        pair = first(basis)
        offset_basis[1] = view(
            Any[nothing, nothing, first(pair), last(pair)],
            Base.IdentityUnitRange(3:4),
        )
        @test DeRham.precision_information_user_r_m(
            fermat,
            request;
            basis = offset_basis,
        ) == plan

        @test_throws AssertionError DeRham.artin_invariant(
            matrix(parent(F[1, 1]), zeros(Int, 20, 21)),
        )

        F_bad_first_column = deepcopy(F)
        F_bad_first_column[1, 1] = one(parent(F_bad_first_column[1, 1]))
        @test_throws AssertionError DeRham.artin_invariant(F_bad_first_column)

        R3, _ = residue_ring(ZZ, p)
        @test_throws AssertionError DeRham.artin_invariant(matrix(R3, zeros(Int, 21, 21)))
    end

    @testset "input guards" begin
        _, (a, b, c, d) = polynomial_ring(GF(2), ["a", "b", "c", "d"])
        @test_throws AssertionError DeRham.artin_invariant(a^4 + b^4 + c^4 + d^4)

        _, (u, v, r, s) = polynomial_ring(GF(9), ["u", "v", "r", "s"])
        @test_throws AssertionError DeRham.artin_invariant(u^4 + v^4 + r^4 + s^4)

        _, (u, v, r) = polynomial_ring(GF(3), ["u", "v", "r"])
        @test_throws AssertionError DeRham.artin_invariant(u^4 + v^4 + r^4)

        _, (x, y, z, w) = polynomial_ring(GF(3), ["x", "y", "z", "w"])
        @test_throws AssertionError DeRham.artin_invariant(x^3 + y^3 + z^3 + w^3)
        @test_throws AssertionError DeRham.artin_invariant(x^4 + y^4 + z^4 + w^4 + x)

        _, (a, b, c, d) = polynomial_ring(GF(5), ["a", "b", "c", "d"])
        nonsmooth = (a^2 + b^2)^2 + c^4 + d^4
        @test DeRham.artin_invariant(nonsmooth) === false
    end
end

"""
Take the exterior square of the direct sum of the cyclic H¹ Dieudonné
matrices with the given Frobenius valuation words. These words are the
models in Zhang, Example 5.12 and Theorems 5.13–5.14.
"""
function _domino_u02_h2(p, words)
    n = sum(length, words)
    F = zero_matrix(ZZ, n, n)
    offset = 0
    for word in words
        for i in eachindex(word)
            j = mod1(i + 1, length(word))
            F[offset+j, offset+i] = ZZ(p)^word[i]
        end
        offset += length(word)
    end

    pairs = [(i, j) for i = 1:n for j = (i+1):n]
    return matrix(
        ZZ,
        [F[i, k] * F[j, l] - F[i, l] * F[j, k] for (i, j) in pairs, (k, l) in pairs],
    )
end

@testset "Degree-two dominoes" begin
    p = 3
    for (name, p_g, words, expected_type, expected_degree) in (
        ("Superspecial abelian surface", 1, ((0, 1), (0, 1)), [1], 1),
        ("Cyclic supergeneral abelian surface", 1, ((0, 0, 1, 1),), [2], 2),
        ("Cyclic supergeneral abelian threefold", 3, ((0, 0, 0, 1, 1, 1),), [2, 3, 4], 9),
        ("Superspecial abelian threefold", 3, ((0, 1), (0, 1), (0, 1)), [1, 1, 1], 3),
    )
        @testset "$name" begin
            R, _ = residue_ring(ZZ, p^(p_g + 1))
            F = matrix(R, _domino_u02_h2(p, words))
            @test DeRham.domino_u02_type(F, p_g) == expected_type
            @test DeRham.artin_invariant(F, p_g) === expected_degree
        end
    end

    @testset "Integral basis change and precision" begin
        H2 = _domino_u02_h2(p, ((0, 0, 0, 1, 1, 1),))
        n = nrows(H2)
        change = identity_matrix(ZZ, n)
        change_back = identity_matrix(ZZ, n)
        change[1, n] = 1
        change_back[1, n] = -1
        R, _ = residue_ring(ZZ, ZZ(p)^50)
        F = matrix(R, change_back * H2 * change)
        entries = [F[i, j] for i = 1:n, j = 1:n]
        @test DeRham.domino_u02_type(entries, 3) == [2, 3, 4]
        @test DeRham.artin_invariant(entries, 3) === 9
        generic = Oscar.AbstractAlgebra.Generic.MatSpaceElem{elem_type(R)}(R, entries)
        @test DeRham.domino_u02_type(generic, 3) == [2, 3, 4]

        low_precision, _ = residue_ring(ZZ, p^3)
        @test_throws ArgumentError DeRham.domino_u02_type(matrix(low_precision, H2), 3)
    end

    @testset "Zero domino and inconsistent inputs" begin
        Rp, _ = residue_ring(ZZ, p)
        F_zero = matrix(Rp, p * identity_matrix(ZZ, 2))
        @test DeRham.domino_u02_type(F_zero, 0) == Int[]
        @test DeRham.artin_invariant(F_zero, 0) === 0
        @test DeRham.domino_u02_type(zero_matrix(Rp, 0, 0), 0) == Int[]

        offset_index = Base.IdentityUnitRange(2:2)
        offset_F = view(fill(Rp(0), 2, 2), offset_index, offset_index)
        @test firstindex(offset_F, 1) == firstindex(offset_F, 2) == 2
        @test DeRham.domino_u02_type(offset_F, 0) == Int[]

        F_P2 = Oscar.AbstractAlgebra.Generic.MatSpaceElem{elem_type(Rp)}(Rp, 1, 1)
        @test DeRham.domino_u02_type(F_P2, 0) == Int[]
        @test DeRham.artin_invariant(F_P2, 0) === 0
        @test_throws ArgumentError("F must be known modulo p^(p_g + 1)") DeRham.domino_u02_type(
            F_P2,
            1,
        )

        Rp2, _ = residue_ring(ZZ, p^2)
        @test_throws ArgumentError DeRham.domino_u02_type(matrix(Rp2, [1 0; 0 p^2]), 1)
        @test_throws ArgumentError DeRham.domino_u02_type(zero_matrix(Rp2, 2, 2), 1)
        @test_throws ArgumentError DeRham.domino_u02_type(zero_matrix(Rp2, 2, 3), 1)
        @test_throws ArgumentError DeRham.domino_u02_type(zero_matrix(GF(9), 2, 2), 0)
        composite, _ = residue_ring(ZZ, 6)
        @test_throws ArgumentError DeRham.domino_u02_type(zero_matrix(composite, 2, 2), 0)
    end

    @testset "Hodge dimensions with a multi-term numerator" begin
        f = DeRham.fermat_hypersurface(4, 5, 3)
        canonical = DeRham.get_basis_of_cohomology(f)
        basis = copy(canonical)
        basis[1] = [basis[1][1] + basis[2][1], 1]

        @test DeRham._hodge_polygon(basis, 3).slopelengths == [4, 44, 4]
        request = [3, 4, 5]
        plan = DeRham.precision_information_user_r_m(f, request; basis)
        @test plan[1].slopelengths == [4, 44, 4]
        @test plan == DeRham.precision_information_user_r_m(f, request; basis = canonical)

        F = DeRham.frobenius_matrix_with_precision(f, 0; basis)
        @test size(F) == (52, 52)
        @test iszero(F)
        @test modulus(base_ring(F)) == 3
    end

    @testset "Sigma-two quartic rejects Frobenius overrides" begin
        _, (x, y, z, w) = polynomial_ring(GF(3), ["x", "y", "z", "w"])
        f = x^4 + y^3*z + y*z^3 + x*y^2*w + w^4
        polygon, _, lengths, working = DeRham.precision_information_user_r_m(f, [0, 1, 2])
        forged_plan = (polygon, [0, 0, 2], [0, 0, lengths[3]], working)

        @test_throws ArgumentError DeRham.domino_u02_type(f; precision_info = forged_plan)
        @test_throws ArgumentError DeRham.domino_u02_type(f; givefrobmat = false)
        @test_throws ArgumentError DeRham.artin_invariant(
            f;
            generalized = true,
            precision_info = forged_plan,
        )
    end

    @testset "Smooth cubic surface over the prime field" begin
        _, (x, y, z, w) = polynomial_ring(GF(5), ["x", "y", "z", "w"])
        f = x^3 + y^3 + z^3 + w^3
        cohomology_basis = DeRham.get_basis_of_cohomology(f)
        @test DeRham.domino_u02_type(f; basis = cohomology_basis) == Int[]
        @test DeRham.artin_invariant(f; generalized = true) === 0
        @test DeRham.domino_u02_type(x^3) === false
        @test DeRham.artin_invariant(x^3; generalized = true) === false

        _, (x, y, z, w) = polynomial_ring(GF(3), ["x", "y", "z", "w"])
        @test_throws ArgumentError DeRham.domino_u02_type(x^3 + y^3 + z^3 + w^3)
    end
end
