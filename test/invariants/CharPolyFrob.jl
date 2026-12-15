@testset "Degree-one functional equation sign" begin
    @test DeRham.sign_fe(2, 1, 3, [2], [3, 1]) == 1
    @test DeRham.sign_fe(2, 1, 3, [2], [6, 1]) == -1
    @test_throws ArgumentError DeRham.sign_fe(2, 1, 3, [1], [3, 1])

    @test_throws ArgumentError DeRham.sign_fe(2, 1, 2, [2], [2, 1])
    @test DeRham.sign_fe(2, 1, 2, [3], [2, 1]) == 1
    @test DeRham.sign_fe(2, 1, 2, [3], [6, 1]) == -1

    @test_throws ArgumentError DeRham.sign_fe(2, 1, 5, [2], [1, 1])
    @test_throws ArgumentError DeRham.sign_fe(2, 1, 5, [2], [10, 1])
end

@testset "Functional equation sign in higher degree" begin
    @test DeRham.sign_fe(2, 4, 3, [4, 3, 2, 2, 1], [0, -9, 0, 1, 1]) == -1

    coeffs = [-11^6, 0, 0, 0, 0, 0, 1]
    @test DeRham.sign_fe(2, 6, 11, [7, 6, 5, 4, 3, 2, 1], coeffs) == -1
    @test_throws r"need c_0 mod p\^7" DeRham.sign_fe(
        2,
        6,
        11,
        [6, 6, 5, 4, 3, 2, 1],
        coeffs,
    )

    @test DeRham.sign_fe(2, 2, 2, [4, 2, 1], [4, 2, 1]) == 1
    @test_throws r"need c_0 mod p\^4" DeRham.sign_fe(2, 2, 2, [3, 2, 1], [4, 2, 1])
end

@testset "K3 over F3 Frobenius weight" begin
    R, = residue_ring(ZZ, ZZ(27))
    FM = matrix(R, [0 -3; 3 0])
    polygon = DeRham.SlopesPolygon([1, 1])
    coefficients = DeRham._k3f3_zeta_coefficients_from_frobenius(FM, 3, polygon, [2, 2], 0)
    @test coefficients == ZZRingElem[ZZ(9), ZZ(0), ZZ(1)]
end
