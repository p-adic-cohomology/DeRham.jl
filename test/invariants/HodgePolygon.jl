include("../Precision.jl")

@testset "Hodge polygon" begin
    test_hodge_polygon_values()
    test_hodge_polygon_examples()
    test_hodge_polygon_data_form_matches_f_form()
end

@testset "Precomputed Hodge basis" begin
    f = DeRham.fermat_hypersurface(4, 4, 3)
    expected = DeRham.hodge_polygon(f)
    @test expected.slopelengths == [1, 19, 1]
    flat_basis = DeRham.get_basis_of_cohomology(f)
    grouped_basis = [[b[1] for b in flat_basis if b[2] == m] for m = 1:3]
    lazy_basis = [(b[1] for b in flat_basis if b[2] == m) for m = 1:3]
    @test DeRham.hodge_polygon(f; basis = flat_basis) == expected
    @test DeRham.hodge_polygon(f; basis = grouped_basis) == expected
    @test DeRham.hodge_polygon(f; basis = lazy_basis) == expected
    @test DeRham.hodge_polygon(f; basis = Iterators.Stateful.(lazy_basis)) == expected

    first_index, second_index = findall(b -> b[2] == 2, flat_basis)[1:2]
    sheared_basis = copy(flat_basis)
    sheared_basis[first_index] =
        (flat_basis[first_index][1] + flat_basis[second_index][1], 2)
    @test DeRham.hodge_polygon(f; basis = sheared_basis) == expected

    @test_throws ArgumentError DeRham.hodge_polygon(f; basis = [[1, 1]])
    @test_throws ArgumentError DeRham.hodge_polygon(f; basis = [(flat_basis[1][1], 4)])
    @test_throws ArgumentError DeRham.hodge_polygon(f; basis = [[1], [], []])
    @test_throws ArgumentError DeRham.hodge_polygon(f; basis = ((i for i = 1:1), (), ()))
end
