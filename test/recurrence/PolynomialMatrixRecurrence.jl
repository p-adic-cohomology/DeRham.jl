@testset "polynomial matrix recurrence" begin
    for modulus in (101, 7^3, ZZ(101)^25)
        ring, = residue_ring(ZZ, modulus)
        first_index = -257
        initial = modulus isa Int ? UInt[2, 3, 4] : ZZRingElem[ZZ(2), ZZ(3), ZZ(4)]
        for degree = 0:4
            coefficients = [
                let diagonal = Int(iszero(j))
                    matrix(ring, [diagonal j+1 j^2; 0 diagonal (j+1)^2; 0 0 diagonal])
                end for j = 0:degree
            ]
            recurrence = DeRham.PolynomialMatrixRecurrence(coefficients)
            at_zero = deepcopy(initial)
            DeRham._horner_prodeval_polynomial!(recurrence, 0, 0, at_zero)
            first_step = first(coefficients) * matrix(ring, 3, 1, initial)
            @test at_zero == [data(first_step[i, 1]) for i = 1:3]
            for steps in (0, 1, 3, 257)
                last_index = first_index + steps - 1
                expected = matrix(ring, 3, 1, initial)
                for y = last_index:-1:first_index
                    factor = sum(ring(y)^j * coefficients[j+1] for j = 0:degree)
                    expected = factor * expected
                end

                input = deepcopy(initial)
                @test DeRham.finitediff_prodeval_polynomial!(
                    recurrence,
                    first_index,
                    last_index,
                    input,
                ) === input
                @test input == [data(expected[i, 1]) for i = 1:3]

                if steps <= 3
                    short = deepcopy(initial)
                    @test DeRham._horner_prodeval_polynomial!(
                        recurrence,
                        first_index,
                        last_index,
                        short,
                    ) === short
                    @test short == input
                end

                if degree <= 1 && steps > 0
                    linear = deepcopy(initial)
                    constant = first(coefficients)
                    slope = degree == 0 ? zero(constant) : last(coefficients)
                    DeRham.finitediff_prodeval_linear!(
                        slope,
                        constant,
                        first_index,
                        last_index,
                        linear,
                        zero(constant),
                        deepcopy(linear),
                    )
                    @test input == linear
                end
            end
        end
    end
end

@testset "polynomial recurrence backend refusals" begin
    ring, = residue_ring(ZZ, 7)
    coefficient = matrix(ring, 1, 1, [1])
    recurrence = DeRham.PolynomialMatrixRecurrence(fill(coefficient, 3))
    @test_throws ArgumentError DeRham.finitediff_prodeval_polynomial!(
        recurrence,
        0,
        0,
        UInt[1];
        use_gpu = true,
    )
    @test_throws ArgumentError DeRham.finitediff_prodeval_polynomial!(
        recurrence,
        0,
        0,
        UInt[1];
        linear_recurrence_algorithm = :sqrt,
    )
end
