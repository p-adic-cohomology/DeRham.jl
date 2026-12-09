@testset "SupportCone caller-selected dense handoff setup" begin
    f = DeRham.ProjectiveHypersurface(DeRham.fermat_hypersurface(3, 3, 7))
    setup = DeRham.reduction_setup(
        f,
        Int[],
        :supportcone;
        dense_reduction = :akr_naive,
        handoff_pole_order = 8,
    )
    @test setup.policy === :supportcone
    @test isempty(setup.S)
    @test setup.dense_reduction === :akr_naive
    @test setup.handoff_pole_order == 8
end
