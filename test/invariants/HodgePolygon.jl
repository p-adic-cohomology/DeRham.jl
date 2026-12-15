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
    @test DeRham.hodge_polygon(f; basis = Tuple(flat_basis)) == expected
    @test DeRham.hodge_polygon(f; basis = view(flat_basis, :)) == expected
    @test DeRham.hodge_polygon(f; basis = grouped_basis) == expected
    @test DeRham.hodge_polygon(f; basis = Tuple(grouped_basis)) == expected
    indexed_groups =
        Dict(2 => grouped_basis[2], 3 => grouped_basis[3], 1 => grouped_basis[1])
    named_groups =
        (one = grouped_basis[1], two = grouped_basis[2], three = grouped_basis[3])
    @test DeRham.hodge_polygon(f; basis = indexed_groups) == expected
    indexed_groups[0] = eltype(grouped_basis[1])[]
    @test DeRham.hodge_polygon(f; basis = indexed_groups) == expected
    @test DeRham.hodge_polygon(f; basis = named_groups) == expected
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

struct DefaultEmptyHodgeGroups{T}
    middle::Vector{T}
end

Base.length(::DefaultEmptyHodgeGroups) = 1
Base.getindex(basis::DefaultEmptyHodgeGroups{T}, m::Int) where {T} =
    m == 2 ? basis.middle : T[]

@testset "Default-empty Hodge basis groups" begin
    f = DeRham.fermat_hypersurface(4, 3, 5)
    basis = DeRham.get_basis_of_cohomology(f)
    groups = DefaultEmptyHodgeGroups([b[1] for b in basis if last(b) == 2])
    @test DeRham.hodge_polygon(f; basis = groups).slopelengths == [0, 6, 0]
end

@testset "Offset-indexed Hodge basis entries" begin
    _, (x, y) = polynomial_ring(GF(7), ["x", "y"])
    f = x^3 + y^3
    group = view([x, x, x, y], Base.IdentityUnitRange(3:4))
    @test firstindex(group) == 3
    expected = DeRham.hodge_polygon(1, 3)
    @test DeRham.hodge_polygon(f; basis = [group]) == expected
    pair = view(Any[x, x, x, 1], Base.IdentityUnitRange(3:4))
    @test DeRham.hodge_polygon(f; basis = [pair, (y, 1)]) == expected
end
