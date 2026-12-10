using Random: MersenneTwister

@testset "nondegenerate graded pieces" begin
    rng = MersenneTwister(2818)
    p = 7
    precision = 3
    params = DeRham.default_params()
    ring, = residue_ring(ZZ, p^precision)
    for (n, d) in ((1, 3), (2, 3), (2, 4), (3, 4))
        variables = ["x$i" for i = 0:n]
        _, x = polynomial_ring(GF(p), variables)
        working_ring, working_vars = polynomial_ring(ring, variables)
        f = sum(t^d for t in x)
        if n == 2 && d == 4
            f += 2*x[1]^2*x[2]*x[3]
        end
        lifted_f = DeRham.liftCoefficients(ring, working_ring, f)
        derivatives = [working_vars[i] * derivative(lifted_f, i) for i = 1:(n+1)]
        cache = DeRham.PolyExpCache(n+1, params.termorder)
        pieces = DeRham.nondegenerate_graded_pieces(f, precision, ring, params, cache)
        @test sum(piece -> length(piece.basis), pieces) == d^n
        @test only(pieces[1].basis) == zeros(Int, n+1)

        u = collect(1:(n+1))
        v = reverse(u)
        for (l, piece) in enumerate(pieces)
            degree = d * (l - 1)
            monomials = cache[degree]
            source = matrix(ring, rand(rng, 0:(p^precision-1), length(monomials), 2))
            coordinates = DeRham.nondegenerate_decompose(piece, source)
            projection = DeRham.nondegenerate_pi(piece, coordinates)
            rho = DeRham.nondegenerate_rho(piece, coordinates, u)
            slope = DeRham.nondegenerate_rho(piece, coordinates, v; derivative_term = false)
            @test DeRham.nondegenerate_rho(piece, coordinates, u .+ 2 .* v) == rho + 2*slope

            target_mons = DeRham.gen_mon(monomials, working_ring)
            basis_mons = DeRham.gen_mon(piece.basis, working_ring)
            cofactor_mons = DeRham.gen_mon(cache[degree-d], working_ring)
            for j = 1:2
                expected = sum(source[i, j] * term for (i, term) in enumerate(target_mons))
                actual = zero(working_ring)
                cofactors = [zero(working_ring) for _ = 1:(n+1)]
                for (row, (variable, monomial, _)) in enumerate(piece.cofactor_terms)
                    cofactors[variable] += coordinates[row, j] * cofactor_mons[monomial]
                end
                for (row, term) in enumerate(basis_mons)
                    actual += projection[row, j] * term
                end
                @test actual + sum(cofactors .* derivatives) == expected
                reduced = sum(
                    (u[i]+1)*cofactors[i] + working_vars[i]*derivative(cofactors[i], i)
                    for i = 1:(n+1)
                )
                actual_rho = sum(
                    (rho[i, j]*term for (i, term) in enumerate(cofactor_mons));
                    init = zero(working_ring),
                )
                @test actual_rho == reduced
            end
        end
    end
end

@testset "nondegenerate graded piece refusal" begin
    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    f = (x + y)^3 - y^3 + z^3
    ring, = residue_ring(ZZ, 49)
    params = DeRham.default_params()
    cache = DeRham.PolyExpCache(3, params.termorder)
    @test_throws ArgumentError DeRham.nondegenerate_graded_pieces(f, 2, ring, params, cache)
end
