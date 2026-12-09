#module TestControlledReduction


# vars_reversed =true, do not use fast evaluation, bigints, or the gpu
first_ellcurve_params() =
    DeRham.ZetaFunctionParams(0, true, :pchunk, :invlex, false, false, false, false, false)
function first_ellcurve_cache()
    n=2
    d = 3 #total_degree(f)
    S = collect(0:n)
    DeRham.controlled_reduction_cache(n, d, S, first_ellcurve_params())
end

function testEllCurve1_7()
    n = 2
    #d = 3
    p = 7
    #series_precision = 2
    #absolute_precision = 3
    R = GF(p)
    PR, Vars = polynomial_ring(R, ["x$i" for i = 0:n])
    x, y, z = Vars
    f = y^2*z - x^3 - x*z^2 - z^3
    basis = DeRham.get_basis_of_cohomology(f)
    (_, automatic_relative_precision, _, _) =
        DeRham.calculate_precision_information(f, basis)
    @test automatic_relative_precision == [1, 2]
    frobmat = DeRham.zeta_coefficients(
        f;
        givefrobmat = true,
        controlled_reduction_method = :Ssmooth,
    )[1]
    @test frobmat isa MatElem
    @test modulus(base_ring(frobmat)) == 343
    expected = Matrix(ZZ[231 11; 294 17])
    expected_moduli = BigInt[p^3, p^2]
    @test modulus(base_ring(frobmat)) == maximum(expected_moduli)
    @test all(
        parent(frobmat[row, column]) == base_ring(frobmat) for
        row in axes(frobmat, 1), column in axes(frobmat, 2)
    )
    @test all(
        rem(
            lift(ZZ, frobmat[row, column]) - expected[row, column],
            expected_moduli[column],
        ) == 0 for row in axes(frobmat, 1), column in axes(frobmat, 2)
    )
    hasse_witt = DeRham.hasse_witt_matrix(frobmat, 1)
    @test size(hasse_witt) == (1, 1)
    @test lift(ZZ, hasse_witt[1, 1]) == 3
end

function testMonomialBasis()
    n = 2
    #d = 3
    p = 7
    R = GF(p)
    PR, Vars = polynomial_ring(R, ["x$i" for i = 0:n])
    x, y, z = Vars
    f = y^2*z - x^3 - x*z^2 - z^3
    params = first_ellcurve_params()
    cache = first_ellcurve_cache()
    @test DeRham.compute_monomial_bases(f, params, cache) == [[1], [z^3]]
end

function testLinAlgProb()
    n = 2
    d = 3
    p = 7
    R = GF(p)
    PR, Vars = polynomial_ring(R, ["x$i" for i = 0:n])
    x, y, z = Vars
    f = y^2*z - x^3 - x*z^2 - z^3

    S = [0, 1, 2]
    l = d * n - n + d - length(S)
    M = 3
    params = first_ellcurve_params()
    cache = first_ellcurve_cache()
    psinv = DeRham.pseudo_inverse_controlled_lifted(f, S, l, M, params, cache)
    println(psinv)
    @test Array(psinv) == [
        114 0 0 0 0 0 0 0 0 0 0 0 0 0 0;
        0 114 0 0 0 0 0 0 0 0 0 0 0 0 0;
        166 0 114 0 0 118 0 0 0 188 0 0 332 0 122;
        11 0 0 0 0 221 0 0 0 310 0 0 22 0 99;
        0 0 0 0 0 0 0 0 0 0 0 0 0 342 0;
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 342;
        0 0 0 1 0 0 172 0 0 0 0 0 0 170 0;
        59 0 0 0 1 94 0 172 0 166 0 0 61 0 188;
        0 0 0 0 0 0 0 0 172 0 0 0 0 0 0;
        0 57 0 173 0 0 0 0 0 0 172 0 0 0 0;
        83 0 57 0 173 59 0 0 0 94 0 172 166 0 61;
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 0;
        155 0 0 0 0 11 0 0 0 221 0 0 310 0 23;
        0 0 0 1 0 0 0 0 0 0 0 0 0 0 0;
        0 0 0 0 1 0 0 0 0 0 0 0 0 0 0;
        225 0 0 0 0 155 0 0 0 11 0 0 221 0 310;
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 0;
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
    ]

    # This is the matrix when the variables are reversed:
    #
    # [155 0 0 0 0 11 0 0 0 221 0 0 310 0 22;
    #  0 0 0 1 0 0 0 0 0 0 0 0 0 0 0;
    #  0 0 0 0 1 0 0 0 0 0 0 0 0 0 0;
    #  225 0 0 0 0 155 0 0 0 11 0 0 221 0 310;
    #  0 0 0 0 0 0 0 0 0 0 0 0 0 114 0;
    #  0 0 0 0 0 0 0 0 0 0 0 0 0 0 114;
    #  0 0 0 1 0 0 172 0 0 0 0 0 0 0 0;
    #  59 0 0 0 1 94 0 172 0 166 0 0 61 0 188;
    #  0 0 0 0 0 0 0 0 172 0 0 0 0 286 0;
    #  0 57 0 173 0 0 0 0 0 0 172 0 0 114 0;
    #  83 0 57 0 173 59 0 0 0 94 0 172 166 0 61;
    #  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0;
    #  114 0 0 0 0 0 0 0 0 0 0 0 0 0 0;
    #  0 114 0 0 0 0 0 0 0 0 0 0 0 0 0;
    #  166 0 114 0 0 118 0 0 0 188 0 0 332 0 236;
    #  11 0 0 0 0 221 0 0 0 310 0 0 22 0 214;
    #  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0;
    #  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0]
end

function testFrobTrans()
    n = 2
    d = 3
    p = 7
    N = [2, 2] # the series precision
    M = 3 # the absolute precision
    R = GF(p)
    PR, Vars = polynomial_ring(R, ["x$i" for i = 0:n])
    #x,y,z = Vars
    #f = y^2*z - x^3 - x*z^2 - z^3
    x0, x1, x2 = Vars
    f = x1^2*x2 - x0^3 - x0*x2^2 - x2^3
    PrecisionRing, = residue_ring(ZZ, p^M)
    PrecisionRingPoly, PVars = polynomial_ring(PrecisionRing, ["x$i" for i = 0:n])

    params = first_ellcurve_params()
    cache = first_ellcurve_cache()

    BasisT = DeRham.compute_monomial_bases(f, params, cache)
    fLift = DeRham.liftCoefficients(PrecisionRing, PrecisionRingPoly, f)
    BasisTLift = []
    for i in BasisT
        temp = []
        for j in i
            push!(temp, DeRham.liftCoefficients(PrecisionRing, PrecisionRingPoly, j))
        end
        push!(BasisTLift, temp)
    end
    Basis = []
    for i = 1:n
        for j in BasisTLift[i]
            push!(Basis, [j, i])
        end
    end
    #M = 15

    frobterms = DeRham.applyFrobeniusToBasis(Basis, fLift, N, p, params)

    x0, x1, x2 = PVars

    #TODO:test failing
    @test frobterms[1][1] == [133*x0^6*x1^6*x2^6, 7]

    #TODO: test failing
    @test frobterms[1][2] == [
        1*x0^27*x1^6*x2^6 + 1*x0^13*x1^6*x2^20 + 342*x0^6*x1^20*x2^13 + 1*x0^6*x1^6*x2^27,
        14,
    ]

    #TODO: test failing
    @test frobterms[2][1] == [56*x0^6*x1^6*x2^27, 14]

    @test frobterms[2][2][2] == 21
    bigpolyterms = terms(frobterms[2][2][1])

    coefficients = leading_coefficient.(bigpolyterms)
    exp_vecs = leading_exponent_vector.(bigpolyterms)

    # Costa's code shows:
    #
    # [4 1 4] --> 2
    # [4 3 2] --> 341
    # [5 1 3] --> 2
    # [7 1 1] --> 2
    #
    # To get the monomial from
    #
    # key --> value
    #
    # I think you need to do
    #
    # prod([x,y,z] .^ (p .* key)) * value

    #TODO:test failing
    @test coefficients == [2, 341, 2, 2]
    #TODO:test failing
    @test exp_vecs == [[27, 6, 27], [6, 20, 34], [13, 6, 41], [6, 6, 48]]

end

function testT()
    n = 2
    d = 3
    p = 7
    R = GF(p)
    PR, Vars = polynomial_ring(R, ["x$i" for i = 0:n])
    PRZZ, VarsZZ = polynomial_ring(ZZ, ["x$i" for i = 0:n])
    x, y, z = Vars
    f = y^2*z - x^3 - x*z^2 - z^3
    M = 3
    params = first_ellcurve_params()
    cache = first_ellcurve_cache()
    precisionring, pi = residue_ring(ZZ, p^M)
    precisionringpoly, pvars = polynomial_ring(precisionring, ["x$i" for i = 0:n])
    basis = DeRham.compute_monomial_bases(f, params, cache)
    @test Array(DeRham.computeT(f, basis, M, params, cache)) == [
        257 0 85 0 0 0 172 257 0 0;
        172 0 52 0 114 0 0 170 0 1
    ]
end

#end
