@testset "nondegenerate step polynomial" begin
    p, d, n, precision = 7, 4, 2, 3
    f = DeRham.fermat_hypersurface(n+1, d, p)
    ring, = residue_ring(ZZ, p^precision)
    params = DeRham.default_params()
    cache = DeRham.PolyExpCache(n+1, params.termorder)
    maps = DeRham.NondegenerateReductionMaps(f, precision, ring, params, cache)
    u, v = [2, 2, 1], [2, 1, 1]
    direction = DeRham.nondegenerate_direction(maps, Tuple(v))
    recurrence = DeRham.nondegenerate_step_polynomial(direction, u)
    @test size(first(recurrence.coefficients)) == (d^n, d^n)
    @test isempty(last(maps.pieces).basis)

    for i = 0:n, j = 0:n, degree = 0:(n+1)
        if degree > i + 1 - j
            @test iszero(
                recurrence.coefficients[degree+1][maps.blocks[j+1], maps.blocks[i+1]],
            )
        end
    end
    basis_row = findfirst(==(v), maps.pieces[2].basis)
    @test first(recurrence.coefficients)[maps.blocks[2][basis_row], only(maps.blocks[1])] ==
          one(ring)

    for modulus in (7^3, ZZ(7)^25), dense in (false, true)
        test_ring, = residue_ring(ZZ, modulus)
        model = dense ? f + 2*prod(gens(parent(f)))*first(gens(parent(f))) : f
        maps = DeRham.NondegenerateReductionMaps(
            model,
            ndigits(BigInt(modulus); base = 7) - 1,
            test_ring,
            params,
            cache,
        )
        direction = DeRham.nondegenerate_direction(maps, Tuple(v))
        for test_u in (u, [7, 1, 4], [0, 0, 0])
            recurrence = DeRham.nondegenerate_step_polynomial(direction, test_u)
            for y = 0:3
                updated_u = test_u + y*v
                numerical = hcat(
                    [
                        DeRham.nondegenerate_iterated_reduction(
                            maps,
                            DeRham._nondegenerate_shifted_basis(maps, i, v),
                            i + 1,
                            updated_u,
                        ) for i = 0:n if !isempty(maps.blocks[i+1])
                    ]...,
                )
                @test DeRham.evaluate_polynomial_matrix(recurrence, y) == numerical
            end
        end
    end
end

@testset "nondegenerate step agrees in cohomology" begin
    p, d, n, precision = 7, 4, 2, 3
    f = DeRham.fermat_hypersurface(n+1, d, p)
    fe = DeRham.ProjectiveHypersurface(f)
    quotient = DeRham.cohomology_quotient(fe)
    select = [2]
    params = DeRham.default_params()
    cache = DeRham.controlled_reduction_cache(n, d, select, params, quotient)
    basis = DeRham.compute_monomial_bases(f, quotient, params, cache)
    projection = DeRham._cohomology_projection_context(fe, basis, precision, params, cache)
    PR, ring = projection.polynomial_ring_at_precision, projection.ring
    lifted = DeRham.liftCoefficients(ring, PR, f)
    u, v = [2, 2, 1], [4, 0, 0]

    maps = DeRham.NondegenerateReductionMaps(f, precision, ring, params, cache)
    direction = DeRham.nondegenerate_direction(maps, Tuple(v))
    recurrence = DeRham.nondegenerate_step_polynomial(direction, u)
    result = first(recurrence.coefficients)[:, 1:1]
    @test all(iszero(result[block, :]) for block in maps.blocks[2:end])
    numerator = result[1, 1] * prod(gens(PR) .^ u)
    reduced = DeRham._project_single_numerator(projection, numerator, n)

    g = DeRham._reduction_g_degree(quotient)
    inverse = DeRham.pseudo_inverse_controlled_lifted(
        f,
        select,
        g+d-length(select),
        precision,
        params,
        cache,
    )
    affine = DeRham.computeRuvS(v, select, lifted, quotient, inverse, cache, params)
    smooth_u = zeros(Int, n+1)
    slope = zero(first(affine))
    constant = zero(slope)
    DeRham.eval_to_linear!(slope, constant, zero(slope), affine, smooth_u, v)
    input_index = cache[g, :reverse][u+[0, 0, 1]]
    output = [data(constant[row, input_index]) for row = 1:nrows(constant)]
    smooth_numerator, order = only(
        DeRham.reduction_terminal_polynomial(fe, [(smooth_u, output)], PR, select, params),
    )
    @test !iszero(reduced)
    @test reduced == DeRham._project_single_numerator(projection, smooth_numerator, order)
end
