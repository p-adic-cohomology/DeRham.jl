
function _reference_ibm_floor_log(p, a)
    value = BigInt(a)
    base = BigInt(p)
    exponent = 0
    while value >= base
        value = div(value, base)
        exponent += 1
    end
    exponent
end

function _reference_ibm_f0(p, m, n)
    sum(_reference_ibm_floor_log(p, max(big(1), BigInt(m) - i)) for i = 1:n)
end

function _reference_vp(value, p)
    remaining = BigInt(value)
    prime = BigInt(p)
    exponent = 0
    while rem(remaining, prime) == 0
        remaining = div(remaining, prime)
        exponent += 1
    end
    exponent
end

function _reference_ibm_nn(p, m, n, bounds, K, l)
    index = (BigInt(m) + l) * p
    A = index <= K ? bounds[Int(index)] : _reference_ibm_f0(p, index, n)
    g = _reference_vp(binomial(BigInt(m) + l - 1, l), p)
    A - l - g
end

function _reference_ibm_constant(p, m, n, bounds, K)
    best = _reference_ibm_nn(p, m, n, bounds, K, big(1))
    L = big(2)
    while true
        exponent = L + best
        if BigInt(m) + L >= 2n + 1 &&
           exponent >= 0 &&
           (BigInt(p) * (BigInt(m) + L) - 1)^n <= BigInt(p)^exponent
            return best
        end
        best = max(best, _reference_ibm_nn(p, m, n, bounds, K, L))
        L += 1
    end
end

function _reference_ibm_crank_bound_h(p, n, K)
    bounds = BigInt[_reference_ibm_f0(p, k, n) for k = 1:K]
    for m = 1:div(K, p)
        pm = p * m
        N = _reference_ibm_constant(p, m, n, bounds, K)
        updated = min(bounds[pm], max(n - 1 + bounds[m], N))
        bounds[pm] = updated
        for k = (pm-p+1):pm
            bounds[k] = min(bounds[k], updated)
        end
    end
    bounds
end

function _independent_ibm_tail_majorant(p, m, n, l)
    n * (1 + _reference_ibm_floor_log(p, BigInt(m) + l - 1)) - l
end

function _independent_ibm_tail_supremum(p, m, n, l)
    exponent = _reference_ibm_floor_log(p, BigInt(m) + l - 1) + 1
    BigInt(p)^exponent * (p - 1) >= n || return nothing
    next_block_start = BigInt(p)^exponent - m + 1
    max(
        _independent_ibm_tail_majorant(p, m, n, l),
        _independent_ibm_tail_majorant(p, m, n, next_block_start),
    )
end

function _independent_ibm_constant(p, m, n, bounds, K)
    best = _reference_ibm_nn(p, m, n, bounds, K, big(1))
    l = big(2)
    while true
        if (BigInt(m) + l) * p > K
            tail = _independent_ibm_tail_supremum(p, m, n, l)
            tail !== nothing && tail <= best && return best
        end
        best = max(best, _reference_ibm_nn(p, m, n, bounds, K, l))
        l += 1
    end
end

function _independent_ibm_crank_bound_h(p, n, K)
    bounds = BigInt[_reference_ibm_f0(p, k, n) for k = 1:K]
    for m = 1:div(K, p)
        pm = p * m
        N = _independent_ibm_constant(p, m, n, bounds, K)
        updated = min(bounds[pm], max(n - 1 + bounds[m], N))
        bounds[(pm-p+1):pm] .= min.(bounds[(pm-p+1):pm], updated)
    end
    bounds
end

"""
    _independent_n2_tail_fixture()

For p=2, n=2, and m=57, all terms with l ≥ 10 use f₀ and have
g(m,l) ≥ 0, so they are at most `2log₂(2(m+l)) - l`. The finite terms
for l=1:9 have maximum 11, and `(2(m+10))^2 ≤ 2^(10+11)`. For
q=m+l ≥ 67, `(q+1)^2 < 2q^2`, so this inequality propagates to every
l ≥ 10 and proves the omitted terms are at most 11.
"""
function _independent_n2_tail_fixture()
    m = 57
    tail_start = 10
    bounds = [DeRham.ibm_derham_bound(2, k, 2) for k = 1:(2*(m+tail_start-1))]
    values = [
        _reference_ibm_f0(2, 2 * (m + l), 2) - l -
        _reference_vp(binomial(big(m + l - 1), big(l)), 2) for l = 1:(tail_start-1)
    ]

    (bounds, values, m, tail_start)
end

"""
The l ≥ 7 suffix in the tail fixture is bounded independently of the
production stopping certificate. With p=2, n=1, and m=57, every omitted term
is at most `floor(log₂(113 + 2l)) - l`. At l=7, `113 + 2l < 2^l`; if this
holds for l, then `113 + 2(l+1) < 2(113 + 2l) < 2^(l+1)`, so it holds for all
l ≥ 7. The omitted terms are therefore at most -1, below the maximum 2 found
among l=1:6.
"""
function test_akr_lattice_bound()
    for (p, k) in ((3, 5), (3, 10), (11, 7))
        power = p^k
        @test DeRham._ibm_floor_log(p, power) == k
        @test DeRham._ibm_floor_log(p, power - 1) == k - 1
    end

    @test DeRham.ibm_derham_bound(3, 244, 2) == 9
    for (p, n) in ((2, 1), (2, 4), (3, 2), (5, 5), (101, 3))
        for exponent = 0:4
            power = p^exponent
            for i = 1:n, offset = -1:1
                m = max(1, power + i + offset)
                @test DeRham.ibm_derham_bound(p, m, n) == _reference_ibm_f0(p, m, n)
            end
        end
    end
    @test DeRham.ibm_lattice_correction(2, 3) == 1
    @test DeRham.ibm_lattice_correction(2, 5) == 3
    @test DeRham.ibm_lattice_correction(5, 3) == 0

    @test DeRham._ibm_crank_bound_h(2, 2, 4) == [0, 0, 1, 2]
    @test DeRham.ibm_crank_bound(2, 2, 4) == [0, 0, 1, 2]
    @test DeRham._ibm_crank_bound_h(2, 3, 6) == [0, 0, 1, 2, 4, 5]
    @test DeRham.ibm_crank_bound(2, 3, 6) == [1, 1, 2, 3, 5, 6]

    tail_bounds = [DeRham.ibm_derham_bound(2, k, 1) for k = 1:120]
    tail_bounds[116] = 2
    tail_bounds[118] = 3
    tail_bounds[120] = 3
    tail_values = [
        (
            2 * (57 + l) <= 120 ? tail_bounds[2*(57+l)] :
            _reference_ibm_f0(2, 2 * (57 + l), 1)
        ) - l - _reference_vp(binomial(big(57 + l - 1), big(l)), 2) for l = 1:6
    ]
    @test tail_values == BigInt[1, 1, 0, 2, 1, 0]
    tail_maximum = maximum(tail_values)
    @test tail_maximum == 2
    @test 113 + 2 * 7 < 2^7
    @test 113 + 2 * (7 + 1) < 2 * (113 + 2 * 7)
    @test DeRham.ibm_constant(2, 57, tail_bounds, 1) == tail_maximum

    stored_bounds = [DeRham.ibm_derham_bound(2, k, 1) for k = 1:12]
    stored_bounds[12] = 6
    @test DeRham.ibm_constant(2, 1, stored_bounds, 1) == 1
    @test DeRham._ibm_constant(2, 1, stored_bounds, 1, false) == 1

    @test_throws ArgumentError DeRham.ibm_derham_bound(1, 1, 1)
    @test_throws ArgumentError DeRham.ibm_derham_bound(2, 0, 1)
    @test_throws ArgumentError DeRham.ibm_derham_bound(2, 1, 0)
    @test_throws ArgumentError DeRham.ibm_lattice_correction(1, 1)
    @test_throws ArgumentError DeRham.ibm_lattice_correction(2, 0)
    @test_throws ArgumentError DeRham.ibm_constant(1, 1, [0], 1)
    @test_throws ArgumentError DeRham.ibm_constant(2, 0, [0], 1)
    @test_throws ArgumentError DeRham.ibm_constant(2, 1, [0], 0)
    @test_throws ArgumentError DeRham.ibm_crank_bound(1, 1, 1)
    @test_throws ArgumentError DeRham.ibm_crank_bound(2, 0, 1)
    @test_throws ArgumentError DeRham.ibm_crank_bound(2, 1, 0)

    for (p, n, K) in ((2, 1, 120), (2, 3, 6), (3, 2, 12), (5, 2, 11))
        capped_bounds = DeRham._ibm_crank_bound_h(p, n, K)
        @test all(capped_bounds .<= [DeRham.ibm_derham_bound(p, k, n) for k = 1:K])
        for m = 1:div(K, p)
            @test DeRham._ibm_constant(p, m, capped_bounds, n, true) ==
                  DeRham.ibm_constant(p, m, capped_bounds, n)
        end
    end

    n2_tail_bounds, n2_tail_values, n2_m, n2_tail_start = _independent_n2_tail_fixture()
    @test n2_tail_values == BigInt[11, 10, 9, 8, 7, 6, 5, 3, 2]
    n2_tail_maximum = maximum(n2_tail_values)
    @test n2_tail_maximum == 11
    @test (2 * (n2_m + n2_tail_start))^2 <= 2^(n2_tail_start + n2_tail_maximum)
    @test (n2_m + n2_tail_start + 1)^2 < 2 * (n2_m + n2_tail_start)^2
    @test DeRham.ibm_constant(2, n2_m, n2_tail_bounds, 2) == n2_tail_maximum

    regression_cases = [
        (2, 3, 6),
        (2, 10, 1000),
        (3, 2, 732),
        (3, 2, 12),
        (2, 1, 120),
        (5, 2, 11),
        (101, 3, 303),
    ]
    for (p, n, K) in regression_cases
        H = DeRham._ibm_crank_bound_h(p, n, K)
        f0 = [DeRham.ibm_derham_bound(p, k, n) for k = 1:K]
        reference = _reference_ibm_crank_bound_h(p, n, K)
        c = DeRham.ibm_lattice_correction(p, n)

        @test length(H) == K
        @test eltype(H) === Int
        @test all(H .<= f0)
        @test BigInt.(H) == reference
        @test BigInt.(DeRham.ibm_crank_bound(p, n, K)) == reference .+ c
        @test BigInt.(H) == _independent_ibm_crank_bound_h(p, n, K)
    end

    for (p, n, K) in ((2, 3, 6), (2, 3, 18), (3, 3, 27), (2, 10, 1000), (101, 3, 303))
        f0 = [DeRham.ibm_derham_bound(p, k, n) for k = 1:K]
        H = DeRham._ibm_crank_bound_h(p, n, K)
        for m = 1:div(K, p)
            @test DeRham.ibm_constant(p, m, f0, n) ==
                  _independent_ibm_constant(p, m, n, f0, K)
            @test DeRham.ibm_constant(p, m, H, n) ==
                  _independent_ibm_constant(p, m, n, H, K)
        end
    end

    for p in (2, 3, 5, 101), n in (2, 3), multiplier in (1, 2, 3)
        K = p * n * multiplier
        H = DeRham._ibm_crank_bound_h(p, n, K)
        f0 = [DeRham.ibm_derham_bound(p, k, n) for k = 1:K]
        @test all(H .<= f0)
        @test BigInt.(H) == _reference_ibm_crank_bound_h(p, n, K)
        @test BigInt.(H) == _independent_ibm_crank_bound_h(p, n, K)
    end
end

function test_hodge_polygon_values()
    k3 = DeRham.SlopesPolygon([1, 20, 1])

    @test k3[1] == 0
    @test k3[2] == 1
    @test k3[10] == 9
    @test k3[21] == 20
    @test k3[22] == 22

    genus5 = DeRham.SlopesPolygon([5, 5])

    @test genus5[0] == 0
    @test genus5[2] == 0
    @test genus5[5] == 0
    @test genus5[6] == 1
    @test genus5[8] == 3
    @test genus5[10] == 5
end

function test_hodge_polygon_examples()
    R, (x, y, z, w) = polynomial_ring(GF(7), 4)

    f = x^4 + y^4 + z^4 + w^4

    @test DeRham.hodge_polygon(f) == DeRham.SlopesPolygon([1, 19, 1])
end

function test_hodge_polygon_data_form_matches_f_form()
    p = 11
    for (n, d) in [(2, 3), (3, 3), (2, 4), (3, 4)]
        f = DeRham.fermat_hypersurface(n + 1, d, p)
        @test DeRham.hodge_polygon(n, d) == DeRham.hodge_polygon(f)
    end
end

function test_user_relative_precision_bypasses_default_table()
    p = 3
    _, (x, y, z, w) = polynomial_ring(GF(p), 4)
    f = x^4 + y^4 + z^4 + w^4
    basis = DeRham.get_basis_of_cohomology(f)
    r_m = [0, 20, 20]

    calculated = DeRham.calculate_series_precision(p, 3, r_m)
    expected_user = max.(calculated, 1)
    default_table = DeRham.series_precision_default(p, 3, 4)

    user_info = DeRham.precision_information_user_r_m(f, r_m; basis = basis)
    @test calculated[1] == 3
    @test user_info[3] == expected_user
    @test user_info[3] != default_table

    uniform_r = fill(20, 3)
    uniform_info = DeRham.precision_information_user_r(f, 20; basis = basis)
    expected_uniform = max.(DeRham.calculate_series_precision(p, 3, uniform_r), 1)
    @test uniform_info[3] == expected_uniform

    auto_info = DeRham.precision_information_auto(f; basis = basis)
    @test auto_info[3] == default_table

    legacy_auto_info = DeRham.precision_information(f, basis)
    @test legacy_auto_info[3] == default_table

    small_user = zeros(Int, 3)
    small_max_auto_info =
        DeRham.precision_information_max_auto_r_m(f, small_user; basis = basis)
    @test small_max_auto_info[2] == auto_info[2]
    @test small_max_auto_info[3] == auto_info[3]
    @test small_max_auto_info[4] == auto_info[4]

    max_auto_info = DeRham.precision_information_max_auto_r_m(f, r_m; basis = basis)
    r_m_max = max.(auto_info[2], r_m)
    calculated_max = DeRham.calculate_series_precision(p, 3, r_m_max)
    expected_max = max.(default_table, calculated_max)
    expected_max[expected_max .== 0] .= 1
    @test max_auto_info[2] == r_m_max
    @test max_auto_info[3] == expected_max
    @test all(max_auto_info[3] .>= calculated_max)
end

function test_explicit_precision_information()
    P = DeRham.HypersurfaceQuotient(2, 3)
    polygon = DeRham.SlopesPolygon([1, 1])

    scalar_info = DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = 4,
        series_precision = 3,
        algorithm_precision = 7,
    )
    @test scalar_info == (polygon, [4, 4], [3, 3], 7)

    vector_info = DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = [2, 3],
        series_precision = [0, 2],
        algorithm_precision = 8,
    )
    @test vector_info == (polygon, [2, 3], [1, 2], 8)

    @test_throws ArgumentError DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = true,
        series_precision = 3,
        algorithm_precision = 7,
    )
    @test_throws ArgumentError DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = Bool[true, false],
        series_precision = 3,
        algorithm_precision = 7,
    )
    @test_throws ArgumentError DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = 4,
        series_precision = true,
        algorithm_precision = 7,
    )
    @test_throws ArgumentError DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = 4,
        series_precision = Bool[true, false],
        algorithm_precision = 7,
    )
    @test_throws ArgumentError DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = 4,
        series_precision = 3,
        algorithm_precision = true,
    )
    @test_throws ArgumentError DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        relative_precision = 4,
        series_precision = 3,
        algorithm_precision = Any[8, true],
    )

    automatic_relative = DeRham._explicit_precision_information(
        P,
        polygon,
        1,
        2;
        series_precision = 1,
        algorithm_precision = 5,
    )
    @test automatic_relative[2] == DeRham.calculate_relative_precision(polygon, 1, 2)
end

function test_max_auto_precision_without_default_table()
    p = 5
    _, (x, y, z, w) = polynomial_ring(GF(p), 4)
    f = x^3 + y^3 + z^3 + w^3
    basis = DeRham.get_basis_of_cohomology(f)

    @test DeRham.series_precision_default(p, 3, 3) === nothing

    auto_info = DeRham.precision_information_auto(f; basis = basis)
    user_r = zeros(Int, length(auto_info[2]))
    max_auto_info = DeRham.precision_information_max_auto_r_m(f, user_r; basis = basis)
    expected = max.(DeRham.calculate_series_precision(p, 3, auto_info[2]), 1)

    @test max_auto_info[2] == auto_info[2]
    @test max_auto_info[3] == expected
end

"""
    test_certified_series_precision()

Checks the repaired-bound selector and its all-tail certificate from “Certified
series precision: proof of the fixed algorithm.”
"""
function test_certified_series_precision()
    # r is indexed by pole order. The cubic fourfold has occupied poles 2:4.
    @test DeRham._series_and_working_precision(101, 5, 3, [0, 1, 2, 2, 0]) ==
          ([1, 3, 3, 2, 1], 4)
    @test DeRham._series_and_working_precision(17, 5, 2, [0, 0, 1, 0, 0]) ==
          (ones(Int, 5), 1)
    # An ineligible small prime and a K3 take the general selector.
    for (p, n, d, r) in ((7, 3, 3, [0, 1, 0]), (17, 3, 4, [1, 2, 2]))
        lengths = max.(DeRham.series_precision(p, n, d, r), 1)
        @test DeRham._series_and_working_precision(p, n, d, r) ==
              (lengths, DeRham.algorithm_precision(p, n, d, r, lengths))
    end
    @test_throws ArgumentError DeRham.calculate_series_precision(1, 2, [1, 1])
    @test_throws ArgumentError DeRham.calculate_series_precision(3, 0, [1, 1])
    @test_throws ArgumentError DeRham.calculate_series_precision(3, 2, [1])
    @test_throws ArgumentError DeRham.calculate_series_precision(3, 2, [1, -1])

    cached_request = [2, 3]
    cached_key = (3, 2, 4, (2, 3))
    lock(DeRham._series_precision_table_cache_lock) do
        pop!(DeRham._series_precision_table_cache, cached_key, nothing)
    end
    cached_result = DeRham.series_precision(3, 2, 4, cached_request)
    stored_result = copy(DeRham._series_precision_table_cache[cached_key])
    cached_result[1] = 0
    repeated_result = DeRham.series_precision(3, 2, 4, cached_request)
    @test repeated_result == stored_result
    @test repeated_result !== DeRham._series_precision_table_cache[cached_key]

    for (p, expected) in ((3, [4, 4]), (5, [3, 3]))
        f = DeRham.fermat_hypersurface(3, 4, p)
        relative_precision = [2, 3]
        selected = DeRham.calculate_series_precision(p, 2, relative_precision)
        @test selected == expected
        @test DeRham.series_precision_default(p, 2, 4) == expected
        @test DeRham.series_precision(p, 2, 4, relative_precision) == expected
        @test DeRham.precision_information_user_r_m(f, relative_precision)[3] == expected
        automatic_coefficients =
            DeRham.zeta_coefficients_with_precision(f, relative_precision)
        @test automatic_coefficients[1] == p^3
        @test automatic_coefficients[end] == 1
        if p == 3
            @test_throws ArgumentError(
                "handoff_pole_order exceeds the Frobenius source pole order",
            ) DeRham.zeta_coefficients_with_precision(
                f,
                relative_precision;
                S = [3],
                dense_reduction = :akr,
                handoff_pole_order = typemax(Int),
            )
        end

        cutoffs = [
            DeRham._ibm_certified_tail_cutoff(
                p,
                2,
                m,
                relative_precision[m],
                DeRham.ibm_lattice_correction(p, 2),
            ) for m = 1:2
        ]
        tail_end = maximum(cutoffs) + 32
        bound_length = maximum(p * (m + cutoffs[m] - 1) for m = 1:2)
        tail_bounds = DeRham.ibm_crank_bound(p, 2, bound_length; fixed_point = true)
        for m = 1:2
            @test selected[m] <= cutoffs[m]
            for i = selected[m]:tail_end
                bound = if i < cutoffs[m]
                    tail_bounds[p*(m+i)]
                else
                    DeRham.ibm_derham_bound(p, p * (m + i), 2) +
                    DeRham.ibm_lattice_correction(p, 2)
                end
                @test m - 1 + i - bound >= relative_precision[m]
            end
        end
    end

    floor_request = ones(Int, 3)
    floor_table = DeRham.series_precision_default(3, 3, 4)
    floor_calculated = DeRham.calculate_series_precision(3, 3, floor_request)
    @test all(floor_table .> floor_calculated)
    @test DeRham.series_precision(3, 3, 4, floor_request) == floor_table

    p_below_n = 2
    ambient_dimension = 5
    positive_requests = ones(Int, ambient_dimension)
    below_n_selected =
        DeRham.calculate_series_precision(p_below_n, ambient_dimension, positive_requests)
    below_n_cutoffs = [
        DeRham._ibm_certified_tail_cutoff(
            p_below_n,
            ambient_dimension,
            m,
            positive_requests[m],
            DeRham.ibm_lattice_correction(p_below_n, ambient_dimension),
        ) for m = 1:ambient_dimension
    ]
    below_n_bound_length =
        maximum(p_below_n * (m + below_n_cutoffs[m] - 1) for m = 1:ambient_dimension)
    below_n_bounds = DeRham.ibm_crank_bound(
        p_below_n,
        ambient_dimension,
        below_n_bound_length;
        fixed_point = true,
    )
    below_n_tail_end = maximum(below_n_cutoffs) + 16
    @test length(below_n_selected) == ambient_dimension
    @test below_n_selected == [23, 22, 21, 20, 19]
    for m = 1:ambient_dimension
        @test below_n_selected[m] <= below_n_cutoffs[m]
        for i = below_n_selected[m]:below_n_tail_end
            bound = if i < below_n_cutoffs[m]
                below_n_bounds[p_below_n*(m+i)]
            else
                DeRham.ibm_derham_bound(p_below_n, p_below_n * (m + i), ambient_dimension) + DeRham.ibm_lattice_correction(p_below_n, ambient_dimension)
            end
            @test m - 1 + i - bound >= positive_requests[m]
        end
    end

    f0_selected = [
        begin
            last_failure = maximum(
                i for i = 0:32 if
                m - 1 + i - DeRham.ibm_derham_bound(3, 3 * (m + i), 2) < [2, 3][m];
                init = -1,
            )
            last_failure + 1
        end for m = 1:2
    ]
    @test f0_selected == [6, 6]

    for p in (3, 5)
        f = DeRham.fermat_hypersurface(3, 4, p)
        coefficients = DeRham.zeta_coefficients_with_precision(f, [5, 6])
        @test length(coefficients) == 7
        @test coefficients[1] == p^3
        @test coefficients[end] == 1
    end

    elliptic_p = 7
    elliptic_ring, (elliptic_x, elliptic_y, elliptic_z) =
        polynomial_ring(GF(elliptic_p), ["x", "y", "z"])
    elliptic_curve =
        elliptic_y^2 * elliptic_z - elliptic_x^3 - elliptic_x * elliptic_z^2 - elliptic_z^3
    zero_relative_request = zeros(Int, 2)
    elliptic_zero_frobenius =
        DeRham.frobenius_matrix_with_precision(elliptic_curve, zero_relative_request)
    @test DeRham.frobenius_matrix_with_precision(
        elliptic_curve,
        0;
        dense_reduction = nothing,
        handoff_pole_order = nothing,
    ) == elliptic_zero_frobenius
    for request in (0, zero_relative_request)
        for options in (
            (; dense_reduction = :akr),
            (; handoff_pole_order = 2),
            (; dense_reduction = :akr, handoff_pole_order = typemax(Int)),
        )
            @test_throws r"all-zero relative precision" DeRham.frobenius_matrix_with_precision(
                elliptic_curve,
                request;
                options...,
            )
        end
    end
    elliptic_column_offsets = [1, 0]
    elliptic_column_precisions = BigInt[
        BigInt(elliptic_p)^(
            zero_relative_request[column] + elliptic_column_offsets[column]
        ) for column in eachindex(zero_relative_request)
    ]
    elliptic_reference = Matrix(ZZ[231 11; 294 17])
    @test elliptic_zero_frobenius isa MatElem
    @test size(elliptic_zero_frobenius) == size(elliptic_reference)
    @test modulus(base_ring(elliptic_zero_frobenius)) == maximum(elliptic_column_precisions)
    @test all(
        rem(
            lift(ZZ, elliptic_zero_frobenius[row, column]) -
            elliptic_reference[row, column],
            elliptic_column_precisions[column],
        ) == 0 for
        row in axes(elliptic_zero_frobenius, 1), column in axes(elliptic_zero_frobenius, 2)
    )

    quadric = DeRham.fermat_hypersurface(4, 2, 5)
    zero_frobenius = DeRham.frobenius_matrix_with_precision(quadric, [0, 0, 0])
    @test zero_frobenius isa MatElem
    @test size(zero_frobenius) == (1, 1)
    @test modulus(base_ring(zero_frobenius)) == 25
    @test iszero(zero_frobenius[1, 1])
    partial_zero_frobenius =
        DeRham.frobenius_matrix_with_precision(quadric, [0, 1, 0]; S = [3])
    @test partial_zero_frobenius !== false
    @test partial_zero_frobenius isa MatElem

    cubic_fourfold = DeRham.fermat_hypersurface(6, 3, 2)
    @test_throws ArgumentError DeRham.frobenius_matrix_with_precision(
        cubic_fourfold,
        zeros(Int, 5),
    )

    regression = DeRham.zeta_coefficients_with_precision(
        quadric,
        [0, 1, 0],
        [0, 1, 0],
        [1, 1, 1],
        1;
        givefrobmat = true,
        S = [3],
    )
    frobenius = regression[1]
    @test regression[2][1] == -5
    @test frobenius isa MatElem
    entry = lift(ZZ, frobenius[1, 1])
    @test modulus(base_ring(frobenius)) == 25
    @test rem(entry, ZZ(5)) == 0
    @test rem(divexact(entry, ZZ(5)), ZZ(5)) == 1
    @test rem(entry - 5, ZZ(25)) == 0
end
