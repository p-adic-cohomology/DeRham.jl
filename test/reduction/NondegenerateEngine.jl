@testset "nondegenerate engine terminal order and combinations" begin
    f = DeRham.fermat_hypersurface(3, 4, 7)
    fe = DeRham.ProjectiveHypersurface(f)
    params = DeRham.default_params()
    ring, = residue_ring(ZZ, 7^3)
    PR, (x, _, _) = polynomial_ring(ring, ["x", "y", "z"])
    lifted = DeRham.liftCoefficients(ring, PR, f)
    cache = DeRham.PolyExpCache(3, params.termorder)
    maps = DeRham.NondegenerateReductionMaps(f, 3, ring, params, cache)
    directions = DeRham.ReductionDirectionSet(DeRham.reduction_directions(fe, Int[]))
    engine = DeRham.NondegenerateReductionEngine(lifted, maps, directions)
    geometry = DeRham.reduction_engine_geometry(engine)
    @test geometry.terminal_order == 1

    exponent = (9, 0, 0)
    direction = [4, 0, 0]
    key = DeRham.ReductionChainKey(exponent, 3)
    input = (; key = (exponent, 3), terms = [(x^9, 3)])
    accounting = DeRham.AccountingReductionEngine(geometry, directions)
    policy = DeRham.SupportConePolicy(DeRham.SupportConePlanner([(4, 0, 0)]), 4, Int[])
    terminal_keys = DeRham.ReductionChainKey[]
    DeRham.run_reduction_policy!(
        policy,
        accounting,
        [(3, [input, input])],
        directions,
        key -> push!(terminal_keys, key),
    )
    @test terminal_keys == [DeRham.ReductionChainKey((1, 0, 0), 1)]
    @test DeRham.accounting_result(accounting).duplicates_combined == 1
    @test iszero(DeRham.accounting_result(accounting).live_chains)

    chains = [DeRham.materialize(engine, key, input) for _ = 1:2]
    @test_throws ArgumentError DeRham.reduce!(engine, first(chains), direction, 3)
    @test DeRham.reduce_batched!(engine, chains, [direction, direction], 2) === chains
    reuse = DeRham.LRUCache.cache_info(engine.recurrences)
    @test reuse.misses == reuse.hits == 1
    @test length(engine.direction_maps) == 1
    @test all(chain -> DeRham.reduction_chain_key(engine, chain).order == 1, chains)
    survivor = only(DeRham.combine!(engine, 1))
    @test DeRham.finish!(engine, survivor) == [(ring(3)*inv(ring(2))*x, 1)]
    @test isempty(engine.live)
end

@testset "nondegenerate zeta agreement" begin
    for p in (7, 11), d in (3, 4)
        f = DeRham.fermat_hypersurface(3, d, p)
        smooth = DeRham.zeta_coefficients(
            f;
            controlled_reduction_method = :Ssmooth,
            changef = false,
        )
        precision_info = DeRham.calculate_precision_information(f)
        reduced = DeRham.zeta_coefficients(
            f;
            controlled_reduction_method = :nondegenerate,
            algorithm = :depthfirst,
            changef = false,
            precision_info,
        )
        @test reduced isa Vector{ZZRingElem}
        @test reduced == smooth
    end

    _, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
    f = x^4 + y^4 + z^4 + x^2*y^2
    smooth =
        DeRham.zeta_coefficients(f; controlled_reduction_method = :Ssmooth, changef = false)
    @test smooth == ZZ.([343, 0, 147, 0, 21, 0, 1])
    for algorithm in (:depthfirst, :varbyvar, :pchunk, :supportcone)
        @test DeRham.zeta_coefficients(
            f;
            controlled_reduction_method = :nondegenerate,
            algorithm,
            changef = false,
        ) == smooth
    end
    @test DeRham.zeta_coefficients(
        f;
        controlled_reduction_method = :nondegenerate,
        always_use_bigints = true,
        fastevaluation = false,
        changef = false,
    ) == smooth
end

@testset "nondegenerate working precision" begin
    f = DeRham.fermat_hypersurface(3, 3, 7)
    polygon, requested, lengths, working = DeRham.calculate_precision_information(f)
    @test_throws r"nondegenerate reduction requires working precision at least" DeRham.zeta_coefficients(
        f;
        controlled_reduction_method = :nondegenerate,
        changef = false,
        precision_info = (polygon, requested, lengths, working-1),
    )
end
