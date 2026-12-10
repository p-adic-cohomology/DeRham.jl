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
    e2e_root = joinpath(@__DIR__, "..", "e2e")
    catalogue = E2E.load_example_catalogue(e2e_root)
    records = Dict(record.name => record for record in E2E.load_execution_records(e2e_root))
    for name in (
        "nondegenerate_fermat_cubic_p7",
        "fast_eval__dim_1_deg_3_fermat_2",
        "nondegenerate_fermat_quartic_p7",
        "nondegenerate_fermat_quartic_p11",
    )
        record = records[name]
        example = catalogue.examples[record.example]
        f = E2E.Common.build_input(example, record)
        expected = E2E.Common.stored_lpoly_descending(example, record)
        precision_info = DeRham.calculate_precision_information(f)
        reduced = DeRham.zeta_coefficients(
            f;
            controlled_reduction_method = :nondegenerate,
            algorithm = :depthfirst,
            changef = false,
            precision_info,
        )
        @test reduced isa Vector{ZZRingElem}
        @test reduced == expected
    end

    record = records["nondegenerate_sparse_quartic_p7"]
    example = catalogue.examples[record.example]
    f = E2E.Common.build_input(example, record)
    expected = E2E.Common.stored_lpoly_descending(example, record)
    for algorithm in (:depthfirst, :varbyvar, :pchunk, :supportcone)
        @test DeRham.zeta_coefficients(
            f;
            controlled_reduction_method = :nondegenerate,
            algorithm,
            changef = false,
        ) == expected
    end
    @test DeRham.zeta_coefficients(
        f;
        controlled_reduction_method = :nondegenerate,
        always_use_bigints = true,
        fastevaluation = false,
        changef = false,
    ) == expected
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
