using Test

@testset "priming config validation" begin
    thresholds = "[thresholds]\npresubmit_seconds = 1.0\nci_seconds = 2.0\n"
    tags = "\n[tags]\nallowed = []\n"
    valid_prefix = thresholds * tags
    cases = [
        (valid_prefix, "missing [priming] table"),
        ("priming = \"not-a-table\"\n" * valid_prefix, "[priming] must be a table"),
        (valid_prefix * "\n[priming]\n", "priming.records is required"),
        (valid_prefix * "\n[priming]\nrecords = \"record\"\n", "must be an array"),
        (valid_prefix * "\n[priming]\nrecords = [1]\n", "must contain only strings"),
        (valid_prefix * "\n[priming]\nrecords = [\"\"]\n", "must not contain empty names"),
        (
            valid_prefix * "\n[priming]\nrecords = [\"record\", \"record\"]\n",
            "must not contain duplicate names",
        ),
    ]
    mktempdir() do directory
        config_path = joinpath(directory, "config.toml")
        for (contents, expected_message) in cases
            write(config_path, contents)
            failure = try
                E2E.load_config(config_path)
                nothing
            catch exception
                exception
            end
            @test failure isa ErrorException
            if failure isa ErrorException
                @test occursin(expected_message, sprint(showerror, failure))
            end
        end
    end
end

@testset "presubmit smoke config validation" begin
    base =
        "[thresholds]\npresubmit_seconds = 1.0\nci_seconds = 2.0\n" *
        "[tags]\nallowed = []\n[priming]\nrecords = []\n"
    cases = [
        ("presubmit = 1\n" * base, "[presubmit] must be a table"),
        (base * "[presubmit]\n", "presubmit.records is required"),
        (base * "[presubmit]\nrecords = \"smoke\"\n", "must be an array"),
        (base * "[presubmit]\nrecords = [1]\n", "must contain only strings"),
        (base * "[presubmit]\nrecords = []\n", "must not be empty"),
        (base * "[presubmit]\nrecords = [\"\"]\n", "must not contain empty names"),
        (
            base * "[presubmit]\nrecords = [\"smoke\", \"smoke\"]\n",
            "must not contain duplicate names",
        ),
    ]
    mktempdir() do directory
        path = joinpath(directory, "config.toml")
        for (contents, message) in cases
            write(path, contents)
            failure = try
                E2E.load_config(path)
                nothing
            catch exception
                exception
            end
            @test failure isa ErrorException
            if failure isa ErrorException
                @test occursin(message, sprint(showerror, failure))
            end
        end
        write(path, base)
        @test E2E.load_config(path).presubmit_records === nothing
        write(path, base * "[presubmit]\nrecords = [\"smoke\"]\n")
        @test E2E.load_config(path).presubmit_records == ["smoke"]
    end
end

struct ProjectivePrecisionProbe end

DeRham.calculate_precision_information(::ProjectivePrecisionProbe) =
    ((; slopelengths = [1, 1]), [2, 1], [3, 2], 4)

function DeRham.zeta_coefficients_with_precision(
    ::ProjectivePrecisionProbe,
    hodge_numbers::AbstractVector,
    relative_precision::AbstractVector,
    series_precision::AbstractVector,
    algorithm_precision::Integer;
    kwargs...,
)
    return (;
        hodge_numbers,
        relative_precision,
        series_precision,
        algorithm_precision,
        options = Dict(kwargs),
    )
end

module StubE2EExecutor
const execute_calls = Ref(0)
const compare_calls = Ref(0)

function execute(input, parameters::AbstractDict)
    execute_calls[] += 1
    get(parameters, "behavior", "pass") == "throw" && error("stub executor failure")
    get(parameters, "behavior", "pass") == "normalize" && return :normalize_throw
    return 7
end

normalize(raw) = raw == :normalize_throw ? error("stub normalization failure") : raw
function compare(expected, actual)
    compare_calls[] += 1
    expected == :compare_throw && error("stub comparison failure")
    expected == :compare_nonboolean && return nothing
    return expected == actual
end
end

struct IsolatedE2ETestSet <: Test.AbstractTestSet
    results::Vector{Any}
end

IsolatedE2ETestSet(::AbstractString; kwargs...) = IsolatedE2ETestSet(Any[])
Test.record(testset::IsolatedE2ETestSet, result) = push!(testset.results, result)
Test.finish(testset::IsolatedE2ETestSet) = testset

@testset "E2E harness" begin
    @testset "selection" begin
        @test !E2E.record_selector_only(String[])
        @test E2E.record_selector_only(["--name=foo"])
        @test E2E.record_selector_only(["--tag=gpu"])
        @test !E2E.record_selector_only(["--workflow=ci"])
        @test !E2E.record_selector_only(["--bogus=1"])
        @test E2E.test_entrypoint_route(["--name=foo"]) == :record_only
        @test E2E.test_entrypoint_route(["--tag=gpu"]) == :record_only
        @test E2E.test_entrypoint_route(["--workflow=ci"]) == :full_suite
        @test E2E.test_entrypoint_route(String[]) == :full_suite

        for args in (["--name=foo"], ["--tag=gpu"])
            record_calls = Vector{String}[]
            full_suite_calls = Ref(0)
            E2E.dispatch_test_entrypoint(
                args,
                selected_args -> push!(record_calls, collect(selected_args)),
                () -> (full_suite_calls[] += 1),
            )
            @test record_calls == [args]
            @test full_suite_calls[] == 0
        end

        for args in (["--workflow=ci"], String[])
            record_calls = Vector{String}[]
            full_suite_calls = Ref(0)
            E2E.dispatch_test_entrypoint(
                args,
                selected_args -> push!(record_calls, collect(selected_args)),
                () -> (full_suite_calls[] += 1),
            )
            @test isempty(record_calls)
            @test full_suite_calls[] == 1
        end

        @test E2E.parse_selection(String[]) == E2E.Selection(:workflow, :ci)
        @test E2E.parse_selection(["--workflow=presubmit"]) ==
              E2E.Selection(:workflow, :presubmit)
        @test E2E.parse_selection(["--workflow=full"]) == E2E.Selection(:workflow, :full)
        @test E2E.parse_selection(["--name=foo"]) == E2E.Selection(:name, "foo")
        @test E2E.parse_selection(["--tag=gpu"]) == E2E.Selection(:tag, "gpu")

        @test_throws ErrorException E2E.parse_selection(["--workflow=nonsense"])
        @test_throws ErrorException E2E.parse_selection(["--bogus=1"])
        @test_throws ErrorException E2E.parse_selection(["--name=a", "--tag=b"])
        @test_throws ErrorException E2E.parse_selection(["--workflow=ci", "--name=a"])

        cfg = E2E.CatalogueConfig(
            5.0,
            90.0,
            Set(["gpu", "multithreading", "uint", "bigint", "karatsuba"]),
            String[],
        )
        mk(name, runtime; tags = String[]) = E2E.ExecutionRecord(
            name,
            "zeta_coefficients",
            tags,
            runtime,
            "ex",
            nothing,
            Dict{String,Any}(),
            "synthetic",
        )
        recs = [
            mk("fast", 1.0),
            mk("mid", 10.0),
            mk("slow", 200.0),
            mk("gpuslow", 200.0; tags = ["gpu"]),
        ]

        presubmit = E2E.select_records(recs, cfg, E2E.Selection(:workflow, :presubmit))
        ci = E2E.select_records(recs, cfg, E2E.Selection(:workflow, :ci))
        full = E2E.select_records(recs, cfg, E2E.Selection(:workflow, :full))
        presubmit_names = Set(r.name for r in presubmit.records)
        ci_names = Set(r.name for r in ci.records)
        full_names = Set(r.name for r in full.records)
        @test presubmit_names ⊆ ci_names
        @test ci_names ⊆ full_names
        @test presubmit_names == Set(["fast"])
        @test ci_names == Set(["fast", "mid"])
        @test full_names == Set(["fast", "mid", "slow", "gpuslow"])
        @test presubmit.broad && ci.broad && full.broad

        ci_config = E2E.load_config(joinpath(@__DIR__, "..", "config.toml"))
        @test ci_config.ci_seconds == 30.0
        zenodo_full_only_record = mk("zenodo_p7_full_only", 69.074)
        zenodo_full_only_ci = E2E.select_records(
            [zenodo_full_only_record],
            ci_config,
            E2E.Selection(:workflow, :ci),
        )
        zenodo_full_only_full = E2E.select_records(
            [zenodo_full_only_record],
            ci_config,
            E2E.Selection(:workflow, :full),
        )
        @test isempty(zenodo_full_only_ci.records)
        @test [record.name for record in zenodo_full_only_full.records] == ["zenodo_p7_full_only"]

        name_sel = E2E.select_records(recs, cfg, E2E.Selection(:name, "slow"))
        @test length(name_sel.records) == 1 && name_sel.records[1].name == "slow"
        @test !name_sel.broad
        @test_throws ErrorException E2E.select_records(
            recs,
            cfg,
            E2E.Selection(:name, "nope"),
        )

        tag_sel = E2E.select_records(recs, cfg, E2E.Selection(:tag, "gpu"))
        @test Set(r.name for r in tag_sel.records) == Set(["gpuslow"])
        @test tag_sel.broad
        @test_throws ErrorException E2E.select_records(
            recs,
            cfg,
            E2E.Selection(:tag, "not-a-tag"),
        )
        @test_throws ErrorException E2E.select_records(
            recs,
            cfg,
            E2E.Selection(:tag, "multithreading"),
        )
    end

    @testset "runtime summary" begin
        @test !E2E.runtime_drift(10.0, 5.0)
        @test !E2E.runtime_drift(10.0, 20.0)
        @test E2E.runtime_drift(10.0, 4.9)
        @test E2E.runtime_drift(10.0, 20.1)
        @test E2E.runtime_drift(0.0, 0.1)
        @test !E2E.runtime_drift(
            E2E.CaseOutcome("skip", false, true, "gpu required", 10.0, 0.0),
        )

        io = IOBuffer()
        E2E.print_runtime_summary(
            [
                E2E.CaseOutcome("slow", true, false, nothing, 1.0, 2.1),
                E2E.CaseOutcome("gpu_case", false, true, "gpu required", 1.0, 0.0),
                E2E.CaseOutcome(
                    "errored",
                    false,
                    false,
                    nothing,
                    "execution: stub executor failure",
                    1.0,
                    0.0,
                ),
            ],
            io,
        )
        summary = String(take!(io))
        @test occursin("declared (s)", summary)
        @test occursin("measured (s)", summary)
        @test occursin("slow", summary) && occursin("DRIFT", summary)
        @test occursin("gpu_case", summary) && occursin("SKIP", summary)
        @test occursin("errored", summary) && occursin("ERROR", summary)
    end

    @testset "single-run case checking" begin
        calls = Ref(0)
        comparisons = Ref(0)
        executor = (
            execute = (input, parameters) -> begin
                calls[] += 1
                calls[]
            end,
            normalize = identity,
            compare = (expected, actual) -> begin
                comparisons[] += 1
                expected == actual
            end,
        )
        result = E2E.evaluate_case(executor, nothing, Dict{String,Any}(), 1)
        @test calls[] == 1
        @test comparisons[] == 1
        @test result.passed
        @test result.result == 1
        @test result.actual_runtime >= 0

        mismatch = E2E.evaluate_case(
            (execute = (input, parameters) -> 7, normalize = identity, compare = ==),
            nothing,
            Dict{String,Any}(),
            6,
        )
        @test !mismatch.passed
        @test !mismatch.errored
    end

    @testset "record errors do not stop later records" begin
        variety = Dict{String,Any}(
            "coeff_domain" => Dict("kind" => "integer"),
            "dim" => 1,
            "non_middle_factors" => Dict(
                "kind" => "projective_lefschetz",
                "middle_factor_content" => "full",
            ),
            "model" => Dict(
                "kind" => "plane_curve",
                "vars" => ["x1", "x2", "x3"],
                "monomials" => [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
                "coeffs" => [1, 1, 1],
            ),
        )
        example = E2E.ExampleCase("stub", "synthetic.json", variety, Any[], "")
        catalogue = E2E.ExampleCatalogue(Dict("stub" => example))
        record(name, behavior) = E2E.ExecutionRecord(
            name,
            "zeta_coefficients",
            String[],
            0.1,
            "stub",
            7,
            Dict{String,Any}("behavior" => behavior),
            "synthetic.toml",
        )
        records = [
            record("record_error", "throw"),
            record("record_nonboolean", "pass"),
            record("record_pass", "pass"),
        ]
        expected = Dict{String,Any}(
            "record_error" => 7,
            "record_nonboolean" => :compare_nonboolean,
            "record_pass" => 7,
        )
        selected = (records = records, broad = false)
        original_executor = E2E.EXECUTOR_REGISTRY["zeta_coefficients"]
        E2E.EXECUTOR_REGISTRY["zeta_coefficients"] = StubE2EExecutor
        StubE2EExecutor.execute_calls[] = 0
        StubE2EExecutor.compare_calls[] = 0
        outcomes = Ref{Any}(nothing)
        isolated_testset = try
            Test.@testset IsolatedE2ETestSet "isolated E2E record errors" begin
                outcomes[] = E2E.run_selected(catalogue, selected, expected)
            end
        finally
            E2E.EXECUTOR_REGISTRY["zeta_coefficients"] = original_executor
        end

        isolated_failures = filter(result -> result isa Test.Fail, isolated_testset.results)
        @test length(isolated_failures) == 2
        @test occursin("record_error", sprint(show, isolated_failures[1]))
        @test occursin("stub executor failure", sprint(show, isolated_failures[1]))
        @test occursin("record_nonboolean", sprint(show, isolated_failures[2]))
        @test occursin(
            "comparison returned Nothing; expected Bool",
            sprint(show, isolated_failures[2]),
        )
        @test length(outcomes[]) == 3
        @test outcomes[][1].error_message !== nothing
        @test occursin("stub executor failure", outcomes[][1].error_message)
        @test occursin(
            "comparison returned Nothing; expected Bool",
            outcomes[][2].error_message,
        )
        @test outcomes[][3].passed
        @test outcomes[][3].error_message === nothing
        @test StubE2EExecutor.execute_calls[] == 3
        @test StubE2EExecutor.compare_calls[] == 2

        normalization_error = E2E.evaluate_case(
            StubE2EExecutor,
            nothing,
            Dict{String,Any}("behavior" => "normalize"),
            7,
        )
        comparison_error =
            E2E.evaluate_case(StubE2EExecutor, nothing, Dict{String,Any}(), :compare_throw)
        @test normalization_error.errored
        @test occursin("stub normalization failure", normalization_error.error_message)
        @test comparison_error.errored
        @test occursin("stub comparison failure", comparison_error.error_message)

        interrupting_executor = (
            execute = (input, parameters) -> throw(InterruptException()),
            normalize = identity,
            compare = (expected, actual) -> true,
        )
        @test_throws InterruptException E2E.evaluate_case(
            interrupting_executor,
            nothing,
            Dict{String,Any}(),
            7,
        )
        @test_throws InterruptException E2E.evaluate_case(
            (
                execute = (input, parameters) -> 7,
                normalize = raw -> throw(InterruptException()),
                compare = (expected, actual) -> true,
            ),
            nothing,
            Dict{String,Any}(),
            7,
        )
        @test_throws InterruptException E2E.evaluate_case(
            (
                execute = (input, parameters) -> 7,
                normalize = identity,
                compare = (expected, actual) -> throw(InterruptException()),
            ),
            nothing,
            Dict{String,Any}(),
            7,
        )
    end

    @testset "priming set and configuration coverage" begin
        @test E2E.should_run_priming(E2E.Selection(:workflow, :presubmit))
        @test E2E.should_run_priming(E2E.Selection(:workflow, :ci))
        @test E2E.should_run_priming(E2E.Selection(:workflow, :full))
        @test E2E.should_run_priming(E2E.Selection(:name, "record"))
        @test E2E.should_run_priming(E2E.Selection(:tag, "gpu"))

        example = E2E.ExampleCase("stub", "synthetic.json", Dict("dim" => 1), Any[], "")
        example_dim2 =
            E2E.ExampleCase("stub_dim2", "synthetic.json", Dict("dim" => 2), Any[], "")
        catalogue =
            E2E.ExampleCatalogue(Dict("stub" => example, "stub_dim2" => example_dim2))
        record(name, runtime, parameters; type = "zeta_coefficients", example = "stub") =
            E2E.ExecutionRecord(
                name,
                type,
                String[],
                runtime,
                example,
                nothing,
                parameters,
                "synthetic.toml",
            )
        primed = record(
            "primed",
            0.1,
            Dict{String,Any}("algorithm" => "depthfirst", "S" => [0, 1]),
        )
        same_configuration = record(
            "same_configuration",
            0.2,
            Dict{String,Any}("algorithm" => "depthfirst", "S" => [1, 2]),
        )
        uncovered = record("uncovered", 0.2, Dict{String,Any}("algorithm" => "pchunk"))
        threshold_boundary =
            record("threshold_boundary", 0.25, Dict{String,Any}("algorithm" => "varbyvar"))
        config = E2E.CatalogueConfig(0.1, 0.25, Set{String}(), ["primed"])

        priming_config =
            E2E.CatalogueConfig(0.1, 0.25, Set{String}(), ["primed", "uncovered"])
        priming_candidates = [primed, same_configuration, uncovered]
        presubmit_priming = E2E.priming_records_for(
            catalogue,
            priming_candidates,
            priming_config,
            E2E.Selection(:workflow, :presubmit),
            (broad = true, records = [same_configuration]),
        )
        @test [record.name for record in presubmit_priming] == ["primed"]
        ci_priming = E2E.priming_records_for(
            catalogue,
            priming_candidates,
            priming_config,
            E2E.Selection(:workflow, :ci),
            (broad = true, records = [same_configuration]),
        )
        @test [record.name for record in ci_priming] == ["primed", "uncovered"]

        budget_config = E2E.CatalogueConfig(0.25, 1.0, Set{String}(), ["primed"], 0.35)
        @test isempty(
            E2E.presubmit_budget_errors([primed, same_configuration], budget_config),
        )
        over_budget = E2E.presubmit_budget_errors(priming_candidates, budget_config)
        @test length(over_budget) == 1
        @test occursin("presubmit_budget_seconds=0.35", only(over_budget))
        @test isempty(E2E.presubmit_budget_errors(priming_candidates, config))

        smoke_config = E2E.CatalogueConfig(
            0.25,
            1.0,
            Set{String}(),
            ["primed"],
            0.21,
            ["same_configuration"],
        )
        smoke = E2E.select_records(
            priming_candidates,
            smoke_config,
            E2E.Selection(:workflow, :presubmit),
        )
        @test [record.name for record in smoke.records] == ["same_configuration"]
        @test isempty(E2E.presubmit_record_errors(priming_candidates, smoke_config))
        @test isempty(E2E.presubmit_budget_errors(priming_candidates, smoke_config))
        overfull_smoke = E2E.CatalogueConfig(
            0.25,
            1.0,
            Set{String}(),
            ["primed"],
            0.35,
            ["same_configuration", "uncovered"],
        )
        @test length(E2E.presubmit_budget_errors(priming_candidates, overfull_smoke)) == 1
        for workflow in (:ci, :full)
            selected = E2E.select_records(
                priming_candidates,
                smoke_config,
                E2E.Selection(:workflow, workflow),
            )
            @test length(selected.records) == length(priming_candidates)
        end
        exact = E2E.select_records(
            priming_candidates,
            smoke_config,
            E2E.Selection(:name, "uncovered"),
        )
        @test only(exact.records).name == "uncovered"
        for (names, message) in (
            (["unknown"], "unknown record"),
            (["primed"], "also a priming record"),
            (["threshold_boundary"], "runtime < presubmit_seconds"),
        )
            invalid = E2E.CatalogueConfig(0.25, 1.0, Set{String}(), ["primed"], 0.21, names)
            errors = E2E.presubmit_record_errors(
                [priming_candidates; threshold_boundary],
                invalid,
            )
            @test occursin(message, only(errors))
        end

        @test E2E.priming_configuration_key(primed, example) ==
              E2E.priming_configuration_key(same_configuration, example)
        empty_options = record("empty_options", 0.2, Dict{String,Any}())
        explicit_defaults = record(
            "explicit_defaults",
            0.2,
            Dict{String,Any}(
                "algorithm" => "default",
                "controlled_reduction_method" => "auto",
                "dense_reduction" => nothing,
                "linear_recurrence_algorithm" => "finitediff",
                "sqrt_linear_recurrence_min_length" => nothing,
                "fastevaluation" => true,
                "changef" => true,
                "always_use_bigints" => false,
                "use_gpu" => false,
                "use_threads" => false,
                "termorder" => "invlex",
                "k" => nothing,
            ),
        )
        @test E2E.priming_configuration_key(empty_options, example) ==
              E2E.priming_configuration_key(explicit_defaults, example)
        @test E2E.priming_configuration_key(primed, example) !=
              E2E.priming_configuration_key(uncovered, example)
        for (option, value) in (
            "algorithm" => "pchunk",
            "controlled_reduction_method" => "nondegenerate",
            "dense_reduction" => "akr_levelbylevel",
            "linear_recurrence_algorithm" => "sqrt",
            "fastevaluation" => false,
            "changef" => false,
            "always_use_bigints" => true,
            "use_gpu" => true,
            "use_threads" => true,
            "termorder" => "lex",
            "k" => 1,
        )
            changed = record("changed_$(option)", 0.2, Dict{String,Any}(option => value))
            @test E2E.priming_configuration_key(changed, example) !=
                  E2E.priming_configuration_key(primed, example)
            option_errors =
                E2E.priming_coverage_errors(catalogue, [primed, changed], config)
            @test length(option_errors) == 1
            @test occursin("changed_$(option)", only(option_errors))
        end

        sqrt_options = Dict{String,Any}("linear_recurrence_algorithm" => "sqrt")
        for parameters in (
            Dict{String,Any}(),
            merge(sqrt_options, Dict("fastevaluation" => false)),
            merge(sqrt_options, Dict("use_gpu" => true)),
            merge(sqrt_options, Dict("algorithm" => "varbyvar")),
        )
            no_cutoff = record("no_cutoff", 0.2, parameters)
            with_cutoff = record(
                "inactive_cutoff",
                0.2,
                merge(parameters, Dict("sqrt_linear_recurrence_min_length" => 1)),
            )
            @test E2E.priming_configuration_key(no_cutoff, example) ==
                  E2E.priming_configuration_key(with_cutoff, example)
        end

        sqrt_default = record("sqrt_default", 0.2, sqrt_options)
        sqrt_cutoff = record(
            "sqrt_cutoff",
            0.2,
            merge(sqrt_options, Dict("sqrt_linear_recurrence_min_length" => 1)),
        )
        @test E2E.priming_configuration_key(sqrt_default, example) !=
              E2E.priming_configuration_key(sqrt_cutoff, example)

        k_one = record("k_one", 0.2, Dict{String,Any}("k" => 1))
        k_two = record("k_two", 0.2, Dict{String,Any}("k" => 2))
        @test E2E.priming_configuration_key(k_one, example) ==
              E2E.priming_configuration_key(k_two, example)
        @test isempty(
            E2E.priming_coverage_errors(
                catalogue,
                [k_one, k_two],
                E2E.CatalogueConfig(0.1, 0.25, Set{String}(), ["k_one"]),
            ),
        )

        different_executor = record(
            "different_executor",
            0.2,
            Dict{String,Any}("algorithm" => "depthfirst"),
            type = "another_executor",
        )
        @test E2E.priming_configuration_key(different_executor, example) ==
              E2E.priming_configuration_key(primed, example)
        @test isempty(
            E2E.priming_coverage_errors(catalogue, [primed, different_executor], config),
        )

        different_dimension = record(
            "different_dimension",
            0.2,
            Dict{String,Any}("algorithm" => "depthfirst"),
            example = "stub_dim2",
        )
        @test E2E.priming_configuration_key(different_dimension, example_dim2) !=
              E2E.priming_configuration_key(primed, example)
        @test length(
            E2E.priming_coverage_errors(catalogue, [primed, different_dimension], config),
        ) == 1
        @test isempty(E2E.priming_record_errors(["primed"], [primed]))
        @test occursin("unknown", only(E2E.priming_record_errors(["missing"], [primed])))

        coverage_errors = E2E.priming_coverage_errors(
            catalogue,
            [primed, same_configuration, uncovered, threshold_boundary],
            config,
        )
        @test length(coverage_errors) == 1
        @test occursin("uncovered", only(coverage_errors))
        @test occursin("add a priming record", only(coverage_errors))

        e2e_root = dirname(@__DIR__)
        actual_config = E2E.load_config(joinpath(e2e_root, "config.toml"))
        actual_catalogue = E2E.load_example_catalogue(e2e_root)
        actual_records = E2E.load_execution_records(e2e_root)
        cubic_cover = actual_catalogue.examples["cyclic_cover_binary_cubic"]
        quartic_cover = actual_catalogue.examples["cyclic_cover_binary_quartic"]
        weighted_sextic = actual_catalogue.examples["cyclic_cover_binary_sextic"]
        cubic_key = E2E.priming_configuration_key(primed, cubic_cover)
        @test E2E.priming_configuration_key(primed, quartic_cover) != cubic_key
        @test E2E.priming_configuration_key(primed, weighted_sextic) == cubic_key

        fermat = actual_catalogue.examples["dim_1_deg_3_fermat_1"]
        degenerate = actual_catalogue.examples["dim_1_deg_3_random_2"]
        fixed_model = Dict{String,Any}("algorithm" => "depthfirst", "changef" => false)
        auto_fermat = record("auto_fermat", 0.1, fixed_model; example = fermat.id)
        auto_degenerate =
            record("auto_degenerate", 0.1, fixed_model; example = degenerate.id)
        explicit_smooth = record(
            "explicit_smooth",
            0.1,
            merge(fixed_model, Dict("controlled_reduction_method" => "Ssmooth"));
            example = degenerate.id,
        )
        @test E2E.priming_configuration_key(auto_fermat, fermat) !=
              E2E.priming_configuration_key(auto_degenerate, degenerate)
        @test E2E.priming_configuration_key(explicit_smooth, degenerate) ==
              E2E.priming_configuration_key(auto_degenerate, degenerate)
        fermat_priming = E2E.CatalogueConfig(0.1, 0.25, Set{String}(), [auto_fermat.name])
        method_errors = E2E.priming_coverage_errors(
            actual_catalogue,
            [auto_fermat, auto_degenerate],
            fermat_priming,
        )
        @test occursin(repr(auto_degenerate.name), only(method_errors))

        dense_example = actual_catalogue.examples["dense_handoff_fermat_p2"]
        dense_parameters = Dict{String,Any}(
            "algorithm" => "depthfirst",
            "dense_reduction" => "akr",
            "handoff_source_order" => 12,
            "relative_precision" => 2,
        )
        controlled_handoff = record(
            "controlled_handoff",
            0.1,
            merge(dense_parameters, Dict("handoff_pole_order" => 3));
            example = dense_example.id,
        )
        empty_selection = record(
            "empty_selection",
            0.1,
            Dict{String,Any}("algorithm" => "depthfirst", "S" => []);
            example = dense_example.id,
        )
        level_handoff = record(
            "level_handoff",
            0.1,
            merge(
                controlled_handoff.parameters,
                Dict("dense_reduction" => "akr_levelbylevel"),
            );
            example = dense_example.id,
        )
        @test E2E.priming_configuration_key(empty_selection, dense_example) ==
              E2E.priming_configuration_key(level_handoff, dense_example)
        dense_only = record(
            "dense_only",
            0.1,
            merge(dense_parameters, Dict("handoff_pole_order" => 12));
            example = dense_example.id,
        )
        terminal_handoff = record(
            "terminal_handoff",
            0.1,
            merge(dense_parameters, Dict("handoff_pole_order" => 2));
            example = dense_example.id,
        )
        alias_handoff = record(
            "alias_handoff",
            0.1,
            merge(controlled_handoff.parameters, Dict("dense_reduction" => "akr_naive"));
            example = dense_example.id,
        )
        @test E2E.priming_configuration_key(controlled_handoff, dense_example) ==
              E2E.priming_configuration_key(alias_handoff, dense_example)
        @test E2E._priming_handoff_route(controlled_handoff, dense_example) ===
              :controlled_to_dense
        @test E2E._priming_handoff_route(dense_only, dense_example) === :dense_only
        for (primer, unprimed) in (
            (controlled_handoff, dense_only),
            (dense_only, controlled_handoff),
            (terminal_handoff, controlled_handoff),
        )
            route_config = E2E.CatalogueConfig(0.1, 0.25, Set{String}(), [primer.name])
            route_errors = E2E.priming_coverage_errors(
                actual_catalogue,
                [primer, unprimed],
                route_config,
            )
            @test occursin(repr(unprimed.name), only(route_errors))
        end

        for (order, message) in (
            (1, r"handoff_pole_order=1 is below the terminal pole order"),
            (13, r"handoff_pole_order=13 exceeds handoff_source_order=12"),
        )
            invalid = record(
                "invalid_handoff",
                0.1,
                merge(dense_parameters, Dict("handoff_pole_order" => order));
                example = dense_example.id,
            )
            route_config = E2E.CatalogueConfig(0.1, 0.25, Set{String}(), [invalid.name])
            @test_throws message E2E.validate_catalogue(
                actual_catalogue,
                [invalid],
                route_config,
            )
        end

        point_record = record(
            "unsupported_point_counts_precision",
            0.1,
            merge(dense_only.parameters, Dict("k" => 1));
            example = dense_example.id,
            type = "point_counts",
        )
        route_config = E2E.CatalogueConfig(0.1, 0.25, Set{String}(), [point_record.name])
        @test_throws r"relative_precision is unsupported for point_counts handoffs" E2E.validate_catalogue(
            actual_catalogue,
            [point_record],
            route_config,
        )

        matrix_record = only(
            filter(
                r -> r.name == "akr_nonfermat_k3_p7_matrix_akr_levelbylevel",
                actual_records,
            ),
        )
        matrix_executor = E2E.EXECUTOR_REGISTRY[matrix_record.type]
        matrix_input = E2E.Common.build_input(
            actual_catalogue.examples[matrix_record.example],
            matrix_record,
        )
        matrix_parameters = merge(
            matrix_record.parameters,
            Dict("handoff_pole_order" => 21, "handoff_source_order" => 35),
        )
        @test_throws r"handoff_source_order=35 must match the maximum Frobenius source pole order 21" matrix_executor.execute(
            matrix_input,
            matrix_parameters,
        )

        @test !isempty(actual_config.priming_records)
        @test isempty(
            E2E.priming_record_errors(actual_config.priming_records, actual_records),
        )
        @test isempty(
            E2E.priming_coverage_errors(actual_catalogue, actual_records, actual_config),
        )
        invalid_priming_config = E2E.CatalogueConfig(
            actual_config.presubmit_seconds,
            actual_config.ci_seconds,
            actual_config.allowed_tags,
            ["unknown_priming_record"],
        )
        invalid_priming_error = try
            E2E.validate_catalogue(actual_catalogue, actual_records, invalid_priming_config)
            nothing
        catch error
            error
        end
        @test invalid_priming_error isa E2E.CatalogueValidationError
        @test occursin("unknown_priming_record", sprint(showerror, invalid_priming_error))

        source_record =
            first(filter(record -> record.type == "zeta_coefficients", actual_records))
        invalid_parameters = copy(source_record.parameters)
        invalid_parameters["algorithm"] = 1
        invalid_algorithm_record = E2E.ExecutionRecord(
            "invalid_algorithm",
            source_record.type,
            source_record.tags,
            source_record.runtime,
            source_record.example,
            source_record.p,
            invalid_parameters,
            source_record.source_path,
        )
        invalid_algorithm_config = E2E.CatalogueConfig(
            actual_config.presubmit_seconds,
            actual_config.ci_seconds,
            actual_config.allowed_tags,
            ["invalid_algorithm"],
        )
        invalid_algorithm_error = try
            E2E.validate_catalogue(
                actual_catalogue,
                [invalid_algorithm_record],
                invalid_algorithm_config,
            )
            nothing
        catch exception
            exception
        end
        @test invalid_algorithm_error isa E2E.CatalogueValidationError
        @test occursin("algorithm", sprint(showerror, invalid_algorithm_error))

        variety = Dict{String,Any}(
            "coeff_domain" => Dict("kind" => "integer"),
            "dim" => 1,
            "non_middle_factors" => Dict(
                "kind" => "projective_lefschetz",
                "middle_factor_content" => "full",
            ),
            "model" => Dict(
                "kind" => "plane_curve",
                "vars" => ["x1", "x2", "x3"],
                "monomials" => [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
                "coeffs" => [1, 1, 1],
            ),
        )
        e2e_example = E2E.ExampleCase("stub", "synthetic.json", variety, Any[], "")
        e2e_catalogue = E2E.ExampleCatalogue(Dict("stub" => e2e_example))
        execution_record(name) = E2E.ExecutionRecord(
            name,
            "zeta_coefficients",
            String[],
            0.1,
            "stub",
            7,
            Dict{String,Any}(),
            "synthetic.toml",
        )
        primer = execution_record("primer")
        selected_record = execution_record("selected")
        original_executor = E2E.EXECUTOR_REGISTRY["zeta_coefficients"]
        E2E.EXECUTOR_REGISTRY["zeta_coefficients"] = StubE2EExecutor
        StubE2EExecutor.execute_calls[] = 0
        try
            outcomes = E2E.run_selected(
                e2e_catalogue,
                (records = [primer, selected_record], broad = false),
                Dict{String,Any}("primer" => 7, "selected" => 7);
                priming_records = [primer],
            )
            @test [outcome.name for outcome in outcomes] == ["primer", "selected"]
            @test all(outcome.passed for outcome in outcomes)
            @test StubE2EExecutor.execute_calls[] == 2
        finally
            E2E.EXECUTOR_REGISTRY["zeta_coefficients"] = original_executor
        end

        gpu_primer = E2E.ExecutionRecord(
            "gpu_primer",
            "zeta_coefficients",
            ["gpu"],
            0.1,
            "stub",
            7,
            Dict{String,Any}(),
            "synthetic.toml",
        )
        unavailable = _ -> false
        @test_throws ErrorException E2E.run_selected(
            e2e_catalogue,
            (records = [gpu_primer], broad = false),
            Dict{String,Any}("gpu_primer" => 7);
            priming_records = [gpu_primer],
            capability_available = unavailable,
        )
        skipped_primer = E2E.run_selected(
            e2e_catalogue,
            (records = E2E.ExecutionRecord[], broad = true),
            Dict{String,Any}("gpu_primer" => 7);
            priming_records = [gpu_primer],
            capability_available = unavailable,
        )
        @test only(skipped_primer).skipped
    end

    @testset "projective zeta working precision" begin
        exec = E2E.ZetaCoefficientsExecutor
        probe = ProjectivePrecisionProbe()
        for algorithm in ("akr", "akr_naive", "akr_levelbylevel")
            worked = exec.execute(
                probe,
                Dict(
                    "algorithm" => algorithm,
                    "algorithm_precision" => 12,
                    "termorder" => "lex",
                ),
            )
            @test worked.hodge_numbers == [1, 1]
            @test worked.relative_precision == [2, 1]
            @test worked.series_precision == [3, 2]
            @test worked.algorithm_precision == 12
            @test worked.options ==
                  Dict(:algorithm => Symbol(algorithm), :termorder => :lex)
        end
        @test_throws r"only for AKR" exec.execute(probe, Dict("algorithm_precision" => 12))
        @test_throws r"only for AKR" exec.execute(
            probe,
            Dict("algorithm" => "depthfirst", "algorithm_precision" => 12),
        )
        @test_throws r"use automatic relative and series precisions" exec.execute(
            probe,
            Dict(
                "algorithm" => "akr",
                "algorithm_precision" => 12,
                "series_precision" => 1,
            ),
        )
        @test_throws r"only accept the AKR algorithm_precision override" exec.execute(
            probe,
            Dict("relative_precision" => 1),
        )
    end

    @testset "AKR matrix executor validation" begin
        exec = E2E.AKRFrobeniusMatrixAgreementExecutor
        base_parameters = Dict("algorithm" => "akr", "relative_precision" => 1)
        parameters = merge(base_parameters, Dict("changef" => false))
        @test exec.validate_parameters("matrix", parameters) === nothing
        controlled = merge(parameters, Dict("algorithm" => "depthfirst"))
        @test_throws r"depthfirst with S=" exec.validate_parameters("matrix", controlled)
        @test exec.validate_parameters("matrix", merge(controlled, Dict("S" => []))) ===
              nothing
        @test exec.validate_parameters(
            "matrix",
            merge(parameters, Dict("termorder" => "invlex")),
        ) === nothing
        @test_throws r"termorder must be" exec.validate_parameters(
            "matrix",
            merge(parameters, Dict("termorder" => "neglex")),
        )
        @test_throws r"relative_precision must be 1" exec.validate_parameters(
            "matrix",
            merge(parameters, Dict("relative_precision" => 2)),
        )
        @test_throws r"changef must be false" exec.validate_parameters(
            "matrix",
            base_parameters,
        )
        @test_throws r"changef must be false" exec.validate_parameters(
            "matrix",
            merge(parameters, Dict("changef" => true)),
        )
        for (key, value) in
            ("algorithm_precision" => 12, "series_precision" => 2, "givefrobmat" => false)
            @test_throws r"parameter .* is unsupported" exec.validate_parameters(
                "matrix",
                merge(parameters, Dict(key => value)),
            )
        end
        path = joinpath(@__DIR__, "..", "examples", "migrated", "dim_2_deg_4_many.json")
        cases = E2E._read_example_document(path)
        case = only(filter(case -> case["id"] == "dim_2_deg_4_many_1", cases))
        example = E2E._parse_example_case(case, path, 1)
        record = E2E.ExecutionRecord(
            "matrix",
            "akr_frobenius_matrix",
            String[],
            0.1,
            example.id,
            7,
            parameters,
            "synthetic.toml",
        )
        for value in ("[\"12\",\"34\"]", "[[98]]")
            malformed = E2E.ExampleCase(
                example.id,
                example.source_path,
                example.variety,
                example.results,
                "derham-invariants: {\"7\":{\"akr_frobenius_matrix\":$value}}",
            )
            @test_throws r"must be a 21 × 21 matrix" exec.expected(malformed, record)
        end
        expected = [zeros(BigInt, 21) for _ = 1:21]
        rows = deepcopy(expected)
        column_moduli = BigInt[27; fill(9, 19); 3]
        rows[21][2] = 9
        @test exec.compare(expected, (; rows, column_moduli))
        rows[21][1] = 9
        @test !exec.compare(expected, (; rows, column_moduli))
    end

    @testset "Cubic-surface Frobenius executor validation" begin
        exec = E2E.CubicSurfaceFrobeniusExecutor
        @test isnothing(
            exec.validate_parameters(
                "cubic",
                Dict("precision_theorem" => "CostaPrecision"),
            ),
        )
        for (key, value) in (
            "relative_precision" => 1,
            "series_precision" => 2,
            "algorithm_precision" => 3,
            "givefrobmat" => true,
        )
            @test_throws r"parameter .* is unsupported" exec.validate_parameters(
                "cubic",
                Dict(key => value),
            )
        end

        path = joinpath(@__DIR__, "..", "examples", "cyclic_covers.json")
        cases = E2E._read_example_document(path)
        case = only(filter(case -> case["id"] == "cyclic_cover_ternary_cubic", cases))
        example = E2E._parse_example_case(case, path, 1)
        catalogue = E2E.ExampleCatalogue(Dict(example.id => example))
        config = E2E.CatalogueConfig(0.05, 0.2, Set{String}(), ["cubic"])
        record(theorem, parameters = Dict{String,Any}()) = E2E.ExecutionRecord(
            "cubic",
            "cubic_surface_frobenius",
            String[],
            0.1,
            example.id,
            13,
            merge(Dict("precision_theorem" => theorem), parameters),
            "synthetic.toml",
        )
        @test_throws r"AKRPrecision requires a smooth projective hypersurface" E2E.validate_catalogue(
            catalogue,
            [record("AKRPrecision")],
            config,
        )
        @test_throws r"S=\[\] leaves too few exponents" E2E.validate_catalogue(
            catalogue,
            [record("CostaPrecision", Dict("S" => []))],
            config,
        )
        @test_throws r"algorithm supportcone is not yet supported" E2E.validate_catalogue(
            catalogue,
            [record("auto", Dict("algorithm" => "supportcone"))],
            config,
        )
        for theorem in ("auto", "CostaPrecision", "AKRToricPrecision")
            @test haskey(
                E2E.validate_catalogue(catalogue, [record(theorem)], config),
                "cubic",
            )
        end
    end

    @testset "cyclic-cover zeta catalogue validation" begin
        path = joinpath(@__DIR__, "..", "examples", "cyclic_covers.json")
        cases = E2E._read_example_document(path)
        case = only(filter(case -> case["id"] == "cyclic_cover_binary_cubic", cases))
        example = E2E._parse_example_case(case, path, 1)
        catalogue = E2E.ExampleCatalogue(Dict(example.id => example))
        auto_record = only(
            record for record in E2E.load_execution_records(dirname(@__DIR__)) if
            record.name == "cyclic_cover_cubic_p7_auto"
        )
        config = E2E.CatalogueConfig(0.05, 0.2, Set(auto_record.tags), [auto_record.name])
        record(parameters) = E2E.ExecutionRecord(
            auto_record.name,
            auto_record.type,
            auto_record.tags,
            auto_record.runtime,
            auto_record.example,
            auto_record.p,
            parameters,
            auto_record.source_path,
        )
        @test_throws r"record .*cyclic_cover_cubic_p7_auto.*AKRPrecision requires a smooth projective hypersurface" E2E.validate_catalogue(
            catalogue,
            [
                record(
                    merge(
                        auto_record.parameters,
                        Dict("precision_theorem" => "AKRPrecision"),
                    ),
                ),
            ],
            config,
        )
        varbyvar = Dict("algorithm" => "varbyvar")
        for parameters in (varbyvar, merge(varbyvar, Dict("S" => [0])))
            @test_throws r"record .*cyclic_cover_cubic_p7_auto.*S must be \[1\] for varbyvar" E2E.validate_catalogue(
                catalogue,
                [record(parameters)],
                config,
            )
        end
        @test_throws r"S=\[\] leaves too few exponents" E2E.validate_catalogue(
            catalogue,
            [record(Dict("S" => []))],
            config,
        )
        for algorithm in ("supportcone", "akr", "akr_naive", "akr_levelbylevel")
            @test_throws r"algorithm .* is not yet supported" E2E.validate_catalogue(
                catalogue,
                [record(Dict("algorithm" => algorithm))],
                config,
            )
        end
        for algorithm in ("default", "depthfirst", "pchunk", "varbyvar")
            @test haskey(
                E2E.validate_catalogue(
                    catalogue,
                    [record(Dict("S" => [1], "algorithm" => algorithm))],
                    config,
                ),
                auto_record.name,
            )
        end
    end

    @testset "zeta_coefficients executor validation" begin
        exec = E2E.ZetaCoefficientsExecutor

        good_variety(
            kind = "plane_curve",
            vars = ["x1", "x2", "x3"];
            dim = 1,
            middle_factor_content = "full",
        ) = Dict{String,Any}(
            "coeff_domain" => Dict("kind" => "integer"),
            "dim" => dim,
            "non_middle_factors" => Dict(
                "kind" => "projective_lefschetz",
                "middle_factor_content" => middle_factor_content,
            ),
            "model" => Dict(
                "kind" => kind,
                "vars" => vars,
                "monomials" => [
                    [i == j ? 3 : 0 for j in eachindex(vars)] for i in eachindex(vars)
                ],
                "coeffs" => ones(Int, length(vars)),
            ),
        )
        example(variety, results) =
            E2E.ExampleCase("ex1", "synthetic.json", variety, results, "")
        record(; p = nothing, params = Dict{String,Any}()) = E2E.ExecutionRecord(
            "rec1",
            "zeta_coefficients",
            String[],
            0.1,
            "ex1",
            p,
            params,
            "synthetic.toml",
        )

        # correct ascending orientation round-trips to DeRham's descending
        # convention.
        ex = example(
            good_variety(),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
        )
        @test exec.expected(ex, record()) == BigInt[7, 1, 1]
        catalogue = E2E.ExampleCatalogue(Dict(ex.id => ex))
        config = E2E.CatalogueConfig(0.05, 0.2, Set{String}(), ["rec1"])
        override = Dict("algorithm" => "akr", "algorithm_precision" => 12)
        @test E2E.validate_catalogue(catalogue, [record(; params = override)], config)["rec1"] ==
              BigInt[7, 1, 1]
        handoff = Dict(
            "algorithm" => "depthfirst",
            "dense_reduction" => "akr",
            "handoff_pole_order" => 3,
            "handoff_source_order" => 21,
            "relative_precision" => 1,
        )
        @test E2E.validate_catalogue(catalogue, [record(; params = handoff)], config)["rec1"] ==
              BigInt[7, 1, 1]
        for (params, expected_message) in (
            (merge(override, Dict("algorithm" => "depthfirst")), r"only for AKR"),
            (
                merge(handoff, Dict("series_precision" => 1)),
                r"only accept the AKR algorithm_precision override",
            ),
            (merge(override, Dict("algorithm_precision" => 0)), r"must be positive"),
            (merge(override, Dict("algorithm_precision" => -1)), r"must be positive"),
            (
                merge(override, Dict("series_precision" => 1)),
                r"use automatic relative and series precisions",
            ),
            (
                Dict("relative_precision" => 1),
                r"only accept the AKR algorithm_precision override",
            ),
        )
            @test_throws expected_message E2E.validate_catalogue(
                catalogue,
                [record(; params)],
                config,
            )
        end
        bool_lpoly = example(
            good_variety(),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => Any[1, true, 7]))],
        )
        @test_throws r"boolean values are not valid integer coefficients" exec.expected(
            bool_lpoly,
            record(),
        )
        primitive_curve = example(
            good_variety(; middle_factor_content = "primitive"),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
        )
        @test exec.expected(primitive_curve, record()) == BigInt[7, 1, 1]

        curve_variety = good_variety("hyperelliptic", ["x", "z"])
        curve_variety["genus"] = 1
        curve_variety["model"]["f_coeffs_asc"] = [1, 1, 0, 1]
        curve_variety["model"]["h_coeffs_asc"] = Int[]
        hyperelliptic_curve = example(
            curve_variety,
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
        )
        @test exec.expected(hyperelliptic_curve, record()) == BigInt[7, 1, 1]
        surface_variety =
            good_variety("double_cover_P2"; dim = 2, middle_factor_content = "primitive")
        surface_variety["model"]["branch_vars"] = ["x", "y", "z"]
        surface_variety["model"]["branch_monomials"] = [[4, 0, 0], [0, 4, 0], [0, 0, 4]]
        surface_variety["model"]["branch_coeffs"] = [1, 1, 1]
        double_cover_surface = example(
            surface_variety,
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 0, 0, 0, 0, 0, 7]))],
        )
        @test length(exec.expected(double_cover_surface, record())) == 7

        full_threefold = example(
            good_variety(
                "projective_hypersurface",
                ["x1", "x2", "x3", "x4", "x5"];
                dim = 3,
            ),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
        )
        @test exec.expected(full_threefold, record()) == BigInt[7, 1, 1]

        primitive_surface = example(
            good_variety(
                "projective_hypersurface",
                ["x1", "x2", "x3", "x4"];
                dim = 2,
                middle_factor_content = "primitive",
            ),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 0, 0, 0, 0, 0, 7]))],
        )
        @test length(exec.expected(primitive_surface, record())) == 7

        full_surface = example(
            good_variety("projective_hypersurface", ["x1", "x2", "x3", "x4"]; dim = 2),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 0, 0, 0, 0, 0, 7]))],
        )
        @test_throws r"primitive middle factor" exec.expected(full_surface, record())

        # reversed (descending) coeffs_asc is caught as the specific
        # orientation mistake, not a generic error.
        bad = example(
            good_variety(),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [7, 1, 1]))],
        )
        @test_throws r"orientation mistake" exec.expected(bad, record())

        # unsupported model kind / coeff domain / non_middle_factors convention.
        unsupported_kind = example(
            good_variety("not_a_supported_kind"),
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
        )
        @test_throws ErrorException exec.expected(unsupported_kind, record())

        v = good_variety()
        v["coeff_domain"] = Dict("kind" => "number_field")
        unsupported_domain =
            example(v, [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))])
        @test_throws ErrorException exec.expected(unsupported_domain, record())

        v2 = good_variety()
        v2["non_middle_factors"] = Dict("kind" => "explicit")
        unsupported_nmf = example(v2, [Dict("p" => 7, "l_factors" => Dict())])
        @test_throws ErrorException exec.expected(unsupported_nmf, record())

        # multi-result example requires an explicit p on the record.
        multi = example(
            good_variety(),
            [
                Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7])),
                Dict("p" => 11, "Lpoly" => Dict("coeffs_asc" => [1, 0, 11])),
            ],
        )
        @test_throws ErrorException exec.expected(multi, record())
        @test exec.expected(multi, record(; p = 11)) == BigInt[11, 0, 1]

        # parameter validation.
        @test isnothing(
            exec.validate_parameters(
                "rec",
                Dict("algorithm" => "depthfirst", "S" => [0, 1]),
            ),
        )
        @test_throws ErrorException exec.validate_parameters(
            "rec",
            Dict("algorithm" => "not-an-algorithm"),
        )
        @test_throws ErrorException exec.validate_parameters(
            "rec",
            Dict("not_a_real_param" => 1),
        )

        # capability requirement derivation.
        @test :gpu in
              E2E.Common.required_capabilities(record(; params = Dict("use_gpu" => true)))
        @test isempty(E2E.Common.required_capabilities(record()))
        gpu_tagged = E2E.ExecutionRecord(
            "rec2",
            "zeta_coefficients",
            ["gpu"],
            0.1,
            "ex1",
            nothing,
            Dict{String,Any}(),
            "synthetic.toml",
        )
        @test :gpu in E2E.Common.required_capabilities(gpu_tagged)
        @test exec.INVARIANT_NAME == "zeta_coefficients"
        @test exec.EXPECTED_SOURCE == :lpoly
    end

    @testset "shared executor parameter validation" begin
        validate = E2E.Common.validate_common_parameters
        @test isnothing(
            validate(
                "shared",
                Dict{String,Any}("algorithm" => "depthfirst", "S" => [1, 2]),
            ),
        )
        for algorithm in ("akr", "akr_naive", "akr_levelbylevel")
            params = Dict{String,Any}("algorithm" => algorithm)
            @test isnothing(validate("shared", params))
            @test E2E.Common.parse_kwargs(params) ==
                  Dict{Symbol,Any}(:algorithm => Symbol(algorithm))
        end
        for method in ("auto", "Ssmooth", "nondegenerate")
            params = Dict("controlled_reduction_method" => method)
            @test isnothing(validate("shared", params))
            @test E2E.Common.parse_kwargs(params) ==
                  Dict(:controlled_reduction_method => Symbol(method))
        end
        @test_throws r"controlled_reduction_method must be a string" validate(
            "invalid method",
            Dict("controlled_reduction_method" => "unsupported"),
        )
        for (name, theorem) in (
            ("auto", :auto),
            ("AKRPrecision", DeRham.AKRPrecision()),
            ("AKRToricPrecision", DeRham.AKRToricPrecision()),
            ("CostaPrecision", DeRham.CostaPrecision()),
        )
            params = Dict("precision_theorem" => name)
            @test isnothing(validate("shared", params))
            @test E2E.Common.parse_kwargs(params) == Dict(:precision_theorem => theorem)
        end
        @test_throws r"precision_theorem must name" validate(
            "invalid theorem",
            Dict("precision_theorem" => 1),
        )
        @test_throws r"precision_theorem cannot be combined" validate(
            "conflicting precision",
            Dict("precision_theorem" => "AKRPrecision", "algorithm_precision" => 3),
        )
        dense_parameters = Dict{String,Any}(
            "dense_reduction" => "akr_levelbylevel",
            "handoff_pole_order" => 3,
            "handoff_source_order" => 12,
        )
        @test isnothing(validate("shared", dense_parameters))
        @test E2E.Common.parse_kwargs(dense_parameters) == Dict{Symbol,Any}(
            :dense_reduction => :akr_levelbylevel,
            :handoff_pole_order => DeRham._DenseHandoffRequest(3, 12),
        )
        @test_throws r"execution record .*missing order.*: handoff_pole_order is required" validate(
            "missing order",
            Dict("algorithm" => "depthfirst", "dense_reduction" => "akr"),
        )
        @test_throws r"execution record .*missing method.*: handoff_pole_order requires dense_reduction" validate(
            "missing method",
            Dict{String,Any}(
                "algorithm" => "depthfirst",
                "handoff_pole_order" => 3,
                "handoff_source_order" => 12,
            ),
        )
        @test_throws r"execution record .*mismatched preset.*: algorithm=akr selects dense_reduction=akr_naive" validate(
            "mismatched preset",
            Dict("algorithm" => "akr", "dense_reduction" => "akr_levelbylevel"),
        )
        @test isnothing(
            validate(
                "matching preset",
                Dict("algorithm" => "akr", "dense_reduction" => "akr_naive"),
            ),
        )
        @test isnothing(
            validate(
                "implicit method",
                Dict{String,Any}(
                    "algorithm" => "akr",
                    "handoff_pole_order" => 3,
                    "handoff_source_order" => 12,
                ),
            ),
        )
        @test_throws r"requires a positive integer handoff_source_order" validate(
            "missing source order",
            Dict{String,Any}("algorithm" => "akr", "handoff_pole_order" => 3),
        )
        @test_throws r"handoff_source_order requires handoff_pole_order" validate(
            "source order without handoff",
            Dict("handoff_source_order" => 12),
        )
        for invalid_method in ("precomputed", 1, true)
            @test_throws r"dense_reduction must be a string" validate(
                "shared",
                Dict{String,Any}("dense_reduction" => invalid_method),
            )
        end
        for invalid_handoff in (true, 3.0, "3")
            @test_throws r"handoff_pole_order must be an integer" validate(
                "shared",
                Dict{String,Any}("handoff_pole_order" => invalid_handoff),
            )
        end
        @test_throws r"unknown parameter" validate(
            "shared",
            Dict{String,Any}("not_a_parameter" => 1),
        )
        @test_throws r"unknown algorithm" validate(
            "shared",
            Dict{String,Any}("algorithm" => "not_an_algorithm"),
        )
        @test_throws r"termorder must be a string" validate(
            "shared",
            Dict{String,Any}("termorder" => 1),
        )
        for invalid_s in (["x"], [1.5], [true], 1)
            @test_throws r"S must be an array of integers" validate(
                "shared",
                Dict{String,Any}("S" => invalid_s),
            )
        end
        @test isnothing(validate("shared", Dict{String,Any}("verbose" => 3)))
        @test isnothing(
            validate(
                "shared",
                Dict{String,Any}(
                    "relative_precision" => [1, 2],
                    "series_precision" => 3,
                    "algorithm_precision" => 5,
                ),
            ),
        )
        precision_kwargs = E2E.Common.parse_kwargs(
            Dict{String,Any}(
                "relative_precision" => [1, 2],
                "series_precision" => 3,
                "algorithm_precision" => 5,
            ),
        )
        @test precision_kwargs == Dict{Symbol,Any}(
            :relative_precision => [1, 2],
            :series_precision => 3,
            :algorithm_precision => 5,
        )
        @test eltype(precision_kwargs[:relative_precision]) == Int
        for (parameter, value) in (
            ("relative_precision", "2"),
            ("relative_precision", Any[1, true]),
            ("series_precision", [1.5]),
            ("series_precision", true),
        )
            @test_throws r"must be an integer or an array of integers" validate(
                "shared",
                Dict{String,Any}(parameter => value),
            )
        end
        for invalid_algorithm_precision in ([1, 2], true, "4")
            @test_throws r"algorithm_precision must be an integer" validate(
                "shared",
                Dict{String,Any}("algorithm_precision" => invalid_algorithm_precision),
            )
        end
        for invalid_verbose in ("3", true, 1.5)
            @test_throws r"verbose must be an integer" validate(
                "shared",
                Dict{String,Any}("verbose" => invalid_verbose),
            )
        end
        for parameter in (
            "changef",
            "givefrobmat",
            "vars_reversed",
            "fastevaluation",
            "always_use_bigints",
            "use_gpu",
            "use_threads",
        )
            @test isnothing(validate("shared", Dict{String,Any}(parameter => true)))
            @test_throws r"must be a boolean" validate(
                "shared",
                Dict{String,Any}(parameter => "true"),
            )
        end
        @test isnothing(validate("shared", Dict{String,Any}("S" => [1, 2])))
    end

    @testset "derived invariant executors" begin
        function variety(kind, dimension, vars, monomials, coefficients)
            return Dict{String,Any}(
                "coeff_domain" => Dict("kind" => "integer"),
                "dim" => dimension,
                "non_middle_factors" => Dict(
                    "kind" => "projective_lefschetz",
                    "middle_factor_content" => "primitive",
                ),
                "model" => Dict(
                    "kind" => kind,
                    "vars" => vars,
                    "monomials" => monomials,
                    "coeffs" => coefficients,
                ),
            )
        end
        function example_case(id, v, p, coeffs_desc)
            return E2E.ExampleCase(
                id,
                "synthetic.json",
                v,
                [Dict("p" => p, "Lpoly" => Dict("coeffs_asc" => reverse(coeffs_desc)))],
                "",
            )
        end
        function record(type; params = Dict{String,Any}())
            return E2E.ExecutionRecord(
                "record_$(type)",
                type,
                String[],
                0.1,
                "synthetic",
                nothing,
                params,
                "synthetic.toml",
            )
        end

        curve = example_case(
            "curve",
            variety(
                "plane_curve",
                1,
                ["x1", "x2", "x3"],
                [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
                [1, 1, 1],
            ),
            7,
            BigInt[7, 1, 1],
        )
        curve_input_record = E2E.ExecutionRecord(
            "curve_input",
            "newton_polygon",
            String[],
            0.1,
            "curve",
            nothing,
            Dict{String,Any}(),
            "synthetic.toml",
        )
        curve_F = E2E.Common.build_input(curve, curve_input_record)
        newton = E2E.NewtonPolygonExecutor
        expected_newton = newton.expected(curve, curve_input_record)
        actual_newton = newton.normalize(newton.execute(curve_F, Dict{String,Any}()))
        @test newton.compare(expected_newton, actual_newton)
        @test !newton.compare(expected_newton, E2E.DeRham.SlopesPolygon([0, 2]))
        @test newton.INVARIANT_NAME == "newton_polygon"
        @test newton.EXPECTED_SOURCE == :lpoly
        @test isnothing(newton.validate_parameters("newton", Dict{String,Any}()))

        point_counts = E2E.PointCountsExecutor
        point_params = Dict{String,Any}("k" => 2)
        point_record = record("point_counts"; params = point_params)
        point_expected = point_counts.expected(curve, point_record)
        point_actual = point_counts.normalize(point_counts.execute(curve_F, point_params))
        @test point_counts.compare(point_expected, point_actual)
        @test point_expected == BigInt[9, 63]
        @test isnothing(point_counts.validate_parameters("counts", point_params))
        @test_throws r"requires parameter 'k'" point_counts.validate_parameters(
            "counts",
            Dict{String,Any}(),
        )
        @test_throws r"positive integer" point_counts.validate_parameters(
            "counts",
            Dict{String,Any}("k" => 0),
        )
        @test_throws r"unknown parameter" point_counts.validate_parameters(
            "counts",
            Dict{String,Any}("k" => 2, "other" => 1),
        )
        unsupported_curve = deepcopy(curve)
        unsupported_curve.variety["model"]["kind"] = "hyperelliptic"
        @test newton.expected(unsupported_curve, curve_input_record) == expected_newton
        @test point_counts.expected(unsupported_curve, point_record) == point_expected

        cubic_surface = example_case(
            "cubic_surface",
            variety(
                "projective_hypersurface",
                2,
                ["x1", "x2", "x3", "x4"],
                [[3, 0, 0, 0], [0, 3, 0, 0], [0, 0, 3, 0], [0, 0, 0, 3]],
                [1, 1, 1, 1],
            ),
            11,
            BigInt[-1771561, 0, 43923, 0, -363, 0, 1],
        )
        bound = E2E.PicardRankBoundExecutor
        bound_record = record("picard_rank_bound")
        @test bound.expected(cubic_surface, bound_record) == 7
        @test bound.EXPECTED_SOURCE == :lpoly
        @test isnothing(bound.validate_parameters("bound", Dict{String,Any}()))
        @test_throws r"requires dimension 2" bound.expected(curve, bound_record)
        malformed_surface = deepcopy(cubic_surface)
        malformed_surface.variety["model"]["kind"] = "plane_curve"
        @test_throws r"requires model.kind .*projective_hypersurface" bound.expected(
            malformed_surface,
            bound_record,
        )

        k3_desc = vcat(BigInt[-7^21], zeros(BigInt, 20), BigInt[1])
        k3 = example_case(
            "k3",
            variety(
                "projective_hypersurface",
                2,
                ["x1", "x2", "x3", "x4"],
                [[4, 0, 0, 0], [0, 4, 0, 0], [0, 0, 4, 0], [0, 0, 0, 4]],
                [1, 1, 1, 1],
            ),
            7,
            k3_desc,
        )
        height = E2E.ArtinMazurHeightExecutor
        geo = E2E.K3GeometricPicardRankExecutor
        rank = E2E.K3PicardRankExecutor
        realization = E2E.K3PicardRealizationDegreeExecutor
        @test height.expected(k3, record("artin_mazur_height")) == Inf
        @test geo.expected(k3, record("k3_geometric_picard_rank")) == 22
        rank_params = Dict{String,Any}("k" => 2)
        @test rank.expected(k3, record("k3_picard_rank"; params = rank_params)) == 2
        @test isnothing(rank.validate_parameters("rank", rank_params))
        @test_throws r"requires parameter 'k'" rank.validate_parameters(
            "rank",
            Dict{String,Any}(),
        )
        @test_throws r"positive integer" rank.validate_parameters(
            "rank",
            Dict{String,Any}("k" => 0),
        )
        @test realization.expected(k3, record("k3_picard_realization_degree")) == 21
        @test_throws r"homogeneous degree-4" geo.expected(
            cubic_surface,
            record("k3_geometric_picard_rank"),
        )
        @test_throws r"homogeneous degree-4" height.expected(
            cubic_surface,
            record("artin_mazur_height"),
        )
        @test_throws r"homogeneous degree-4" rank.expected(
            cubic_surface,
            record("k3_picard_rank"; params = rank_params),
        )
        @test_throws r"homogeneous degree-4" realization.expected(
            cubic_surface,
            record("k3_picard_realization_degree"),
        )
        malformed_k3 = deepcopy(k3)
        malformed_k3.variety["model"]["kind"] = "plane_curve"
        @test_throws r"requires model.kind .*projective_hypersurface" geo.expected(
            malformed_k3,
            record("k3_geometric_picard_rank"),
        )
        for executor in (newton, bound, geo, realization, height)
            @test_throws r"unknown parameter" executor.validate_parameters(
                "unsupported",
                Dict{String,Any}("not_a_parameter" => 1),
            )
        end
        @test_throws r"unknown parameter" point_counts.validate_parameters(
            "unsupported",
            Dict{String,Any}("k" => 2, "not_a_parameter" => 1),
        )
        @test_throws r"unknown parameter" rank.validate_parameters(
            "unsupported",
            Dict{String,Any}("k" => 2, "not_a_parameter" => 1),
        )
        @test all(
            executor.EXPECTED_SOURCE == :lpoly for
            executor in (bound, geo, rank, realization, height)
        )
    end

    @testset "a_number notes executor" begin
        executor = E2E.ANumberExecutor
        @test executor.INVARIANT_NAME == "a_number"
        @test executor.EXPECTED_SOURCE == :notes
        @test E2E.INVARIANT_REGISTRY["a_number"] === executor
        @test isnothing(executor.validate_parameters("a_number_notes", Dict{String,Any}()))
        @test_throws r"unknown parameter" executor.validate_parameters(
            "a_number_notes",
            Dict{String,Any}("verbose" => 1),
        )

        variety = Dict{String,Any}(
            "coeff_domain" => Dict("kind" => "integer"),
            "dim" => 1,
            "non_middle_factors" => Dict(
                "kind" => "projective_lefschetz",
                "middle_factor_content" => "full",
            ),
            "model" => Dict(
                "kind" => "plane_curve",
                "vars" => ["x1", "x2", "x3"],
                "monomials" => [[0, 2, 1], [3, 0, 0], [1, 0, 2], [0, 0, 3]],
                "coeffs" => [1, -1, -1, -1],
            ),
        )
        function example(notes)
            return E2E.ExampleCase(
                "a_number_curve",
                "synthetic.json",
                deepcopy(variety),
                [Dict("p" => 7)],
                notes,
            )
        end
        record = E2E.ExecutionRecord(
            "a_number_notes",
            "a_number",
            String[],
            0.1,
            "a_number_curve",
            7,
            Dict{String,Any}(),
            "synthetic.toml",
        )

        valid = example("derham-invariants: {\"7\":{\"a_number\":0}}")
        @test executor.expected(valid, record) == 0
        cfg = E2E.CatalogueConfig(
            5.0,
            90.0,
            Set(["gpu", "multithreading", "uint", "bigint", "karatsuba"]),
            ["a_number_notes"],
        )
        expected = E2E.validate_catalogue(
            E2E.ExampleCatalogue(Dict(valid.id => valid)),
            [record],
            cfg,
        )
        @test expected[record.name] == 0

        @test_throws r"notes have no derham-invariants values" executor.expected(
            example("smooth plane curve"),
            record,
        )
        @test_throws r"malformed derham-invariants tag" executor.expected(
            example("derham-invariants: {broken}"),
            record,
        )
        @test_throws r"must be an integer" executor.expected(
            example("derham-invariants: {\"7\":{\"a_number\":true}}"),
            record,
        )
        @test_throws r"must be nonnegative" executor.expected(
            example("derham-invariants: {\"7\":{\"a_number\":-1}}"),
            record,
        )

        curve = E2E.Common.build_input(valid, record)
        actual = executor.normalize(executor.execute(curve, record.parameters))
        @test executor.compare(expected[record.name], actual)
    end

    @testset "catalogue validation aggregates errors" begin
        cfg = E2E.CatalogueConfig(
            5.0,
            90.0,
            Set(["gpu", "multithreading", "uint", "bigint", "karatsuba"]),
            ["r_ok", "r_bad_type"],
        )
        variety = Dict{String,Any}(
            "coeff_domain" => Dict("kind" => "integer"),
            "dim" => 1,
            "non_middle_factors" => Dict(
                "kind" => "projective_lefschetz",
                "middle_factor_content" => "full",
            ),
            "model" => Dict(
                "kind" => "plane_curve",
                "vars" => ["x1", "x2", "x3"],
                "monomials" => [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
                "coeffs" => [1, 1, 1],
            ),
        )
        good_example = E2E.ExampleCase(
            "ok",
            "s.json",
            variety,
            [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
            "",
        )
        catalogue = E2E.ExampleCatalogue(Dict("ok" => good_example))

        records = [
            E2E.ExecutionRecord(
                "r_ok",
                "zeta_coefficients",
                String[],
                0.1,
                "ok",
                nothing,
                Dict{String,Any}(),
                "s.toml",
            ),
            E2E.ExecutionRecord(
                "r_missing_ref",
                "zeta_coefficients",
                String[],
                0.1,
                "does_not_exist",
                nothing,
                Dict{String,Any}(),
                "s.toml",
            ),
            E2E.ExecutionRecord(
                "r_bad_tag",
                "zeta_coefficients",
                ["not-a-tag"],
                0.1,
                "ok",
                nothing,
                Dict{String,Any}(),
                "s.toml",
            ),
            E2E.ExecutionRecord(
                "r_bad_type",
                "not-a-type",
                String[],
                0.1,
                "ok",
                nothing,
                Dict{String,Any}(),
                "s.toml",
            ),
            E2E.ExecutionRecord(
                "r_bad_runtime",
                "zeta_coefficients",
                String[],
                -1.0,
                "ok",
                nothing,
                Dict{String,Any}(),
                "s.toml",
            ),
        ]

        bad_records_cfg = E2E.CatalogueConfig(
            5.0,
            90.0,
            Set(["gpu", "multithreading", "uint", "bigint", "karatsuba"]),
            ["r_bad_type", "r_bad_tag"],
        )

        err = nothing
        try
            E2E.validate_catalogue(catalogue, records, cfg)
            error("expected CatalogueValidationError")
        catch e
            err = e
        end
        @test err isa E2E.CatalogueValidationError
        @test length(err.errors) == 4
        joined = join(err.errors, "\n")
        @test occursin("r_missing_ref", joined)
        @test occursin("r_bad_tag", joined)
        @test occursin("r_bad_type", joined)
        @test occursin("r_bad_runtime", joined)

        for (option, value) in ("fastevaluation" => "true", "use_gpu" => 0)
            malformed_flag = E2E.ExecutionRecord(
                "r_bad_$option",
                "zeta_coefficients",
                String[],
                cfg.ci_seconds,
                "ok",
                nothing,
                Dict{String,Any}("linear_recurrence_algorithm" => "sqrt", option => value),
                "flags.toml",
            )
            failure = try
                E2E.validate_catalogue(catalogue, [records; malformed_flag], cfg)
                nothing
            catch exception
                exception
            end
            @test failure isa E2E.CatalogueValidationError
            if failure isa E2E.CatalogueValidationError
                @test all(error -> error in failure.errors, err.errors)
                @test occursin(
                    "flags.toml (record \"r_bad_$option\"):",
                    last(failure.errors),
                )
                @test occursin(
                    "parameter \"$option\" must be a boolean",
                    last(failure.errors),
                )
            end
        end

        malformed_result = E2E.ExampleCase(
            "bad_result",
            "bad.json",
            deepcopy(variety),
            [Dict("Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
            "",
        )
        malformed_catalogue = E2E.ExampleCatalogue(
            Dict("ok" => good_example, "bad_result" => malformed_result),
        )
        malformed_error = nothing
        try
            E2E.validate_catalogue(malformed_catalogue, records[2:end], bad_records_cfg)
            error("expected CatalogueValidationError")
        catch e
            malformed_error = e
        end
        @test malformed_error isa E2E.CatalogueValidationError
        malformed_joined = join(malformed_error.errors, "\n")
        @test occursin("bad_result", malformed_joined)
        @test occursin("valid prime values", malformed_joined)
        @test occursin("r_missing_ref", malformed_joined)

        for (id, p) in (("bad_boolean_prime", true), ("bad_composite_prime", 9))
            invalid_prime_example = E2E.ExampleCase(
                id,
                "bad.json",
                deepcopy(variety),
                [Dict("p" => p, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
                "",
            )
            invalid_prime_catalogue = E2E.ExampleCatalogue(
                Dict("ok" => good_example, id => invalid_prime_example),
            )
            invalid_prime_error = nothing
            try
                E2E.validate_catalogue(
                    invalid_prime_catalogue,
                    records[2:end],
                    bad_records_cfg,
                )
                error("expected CatalogueValidationError")
            catch e
                invalid_prime_error = e
            end
            @test invalid_prime_error isa E2E.CatalogueValidationError
            invalid_prime_joined = join(invalid_prime_error.errors, "\n")
            @test occursin("valid prime values", invalid_prime_joined)
            if p isa Bool
                @test occursin("non-boolean integer", invalid_prime_joined)
            else
                @test occursin("p=9 must be prime", invalid_prime_joined)
            end
            @test occursin("r_missing_ref", invalid_prime_joined)
        end

        expected_cfg = E2E.CatalogueConfig(
            cfg.presubmit_seconds,
            cfg.ci_seconds,
            cfg.allowed_tags,
            ["r_ok"],
        )
        expected = E2E.validate_catalogue(catalogue, [records[1]], expected_cfg)
        @test expected["r_ok"] == BigInt[7, 1, 1]

        validate_notes(notes) = begin
            ex = E2E.ExampleCase(
                "notes",
                "notes.json",
                deepcopy(variety),
                [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
                notes,
            )
            note_record = E2E.ExecutionRecord(
                "r_notes",
                "zeta_coefficients",
                String[],
                0.1,
                "notes",
                nothing,
                Dict{String,Any}(),
                "notes.toml",
            )
            notes_cfg = E2E.CatalogueConfig(
                cfg.presubmit_seconds,
                cfg.ci_seconds,
                cfg.allowed_tags,
                ["r_notes"],
            )
            E2E.validate_catalogue(
                E2E.ExampleCatalogue(Dict("notes" => ex)),
                [note_record],
                notes_cfg,
            )
        end

        valid_notes = "prose\nderham-invariants: {\"7\":{\"a_number\":0}}\n"
        parsed_notes = E2E.Common.parse_notes_invariants(valid_notes)
        @test parsed_notes == Dict("7" => Dict("a_number" => 0))
        @test_throws r"canonical prime string" E2E.Common.parse_notes_invariants(
            "derham-invariants: {\"9\":{\"a_number\":1}}",
        )
        @test E2E.Common.notes_invariant_value(
            E2E.ExampleCase(
                "notes",
                "notes.json",
                deepcopy(variety),
                [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
                valid_notes,
            ),
            7,
            "a_number",
        ) == 0
        @test_throws r"malformed derham-invariants tag" validate_notes(
            "derham-invariants: {broken}",
        )
        @test_throws r"malformed derham-invariants tag" validate_notes(
            "derham-invariants {\"7\":{}}",
        )
        @test_throws r"only one tag line is allowed" validate_notes(
            "derham-invariants: {}\nderham-invariants: {}",
        )
        @test_throws r"prime 11 with no result in the case" validate_notes(
            "derham-invariants: {\"11\":{\"a_number\":1}}",
        )
        @test_throws r"unregistered invariant" validate_notes(
            "derham-invariants: {\"7\":{\"not_registered\":1}}",
        )
        @test_throws r"derived from Lpoly" validate_notes(
            "derham-invariants: {\"7\":{\"zeta_coefficients\":[7,1,1]}}",
        )
    end

    @testset "artin_invariant notes executor" begin
        executor = E2E.ArtinInvariantExecutor
        @test executor.INVARIANT_NAME == "artin_invariant"
        @test executor.EXPECTED_SOURCE == :notes
        @test E2E.INVARIANT_REGISTRY["artin_invariant"] === executor
        @test isnothing(
            executor.validate_parameters("artin_invariant_notes", Dict{String,Any}()),
        )
        @test_throws r"artin_invariant accepts no parameters" executor.validate_parameters(
            "artin_invariant_notes",
            Dict{String,Any}("S" => [0, 1, 2]),
        )

        examples_path = joinpath(
            @__DIR__,
            "..",
            "examples",
            "zenodo",
            "zenodo_22784396_quartic_k3.json",
        )
        cases = E2E._read_example_document(examples_path)
        parse_case(id) = E2E._parse_example_case(
            only(filter(case -> case["id"] == id, cases)),
            examples_path,
            1,
        )
        with_notes(example, notes) = E2E.ExampleCase(
            example.id,
            example.source_path,
            example.variety,
            example.results,
            notes,
        )
        sigma_case = parse_case("zenodo_22784396_p5_r6")
        ordinary_case = parse_case("zenodo_22784396_p5_r172")
        function artin_record(example; p = nothing, params = Dict{String,Any}())
            return E2E.ExecutionRecord(
                "artin_invariant_$(example.id)",
                "artin_invariant",
                String[],
                0.1,
                example.id,
                p,
                params,
                "synthetic.toml",
            )
        end

        record = artin_record(sigma_case)
        @test executor.expected(sigma_case, record) == 9
        @test executor.compare(9, executor.normalize(9))
        @test_throws r"requires an odd prime field" executor.expected(
            sigma_case,
            artin_record(sigma_case; p = 2),
        )
        @test_throws r"requires a supersingular quartic K3" executor.expected(
            ordinary_case,
            artin_record(ordinary_case; p = 5),
        )

        missing_tag =
            with_notes(sigma_case, "Zenodo 22784396 quartic K3 without its invariant note")
        @test_throws r"no derham-invariants values" executor.expected(missing_tag, record)
        malformed_tag = with_notes(sigma_case, "derham-invariants: {broken}")
        @test_throws r"malformed derham-invariants tag" executor.expected(
            malformed_tag,
            record,
        )
        @test_throws r"must be in 1:10" executor.expected(
            with_notes(sigma_case, "derham-invariants: {\"5\":{\"artin_invariant\":0}}"),
            record,
        )
        @test_throws r"must be in 1:10" executor.expected(
            with_notes(sigma_case, "derham-invariants: {\"5\":{\"artin_invariant\":11}}"),
            record,
        )
    end

    @testset "loader — example documents" begin
        good_variety = Dict{String,Any}(
            "coeff_domain" => Dict("kind" => "integer"),
            "dim" => 1,
            "non_middle_factors" => Dict(
                "kind" => "projective_lefschetz",
                "middle_factor_content" => "full",
            ),
            "model" => Dict(
                "kind" => "plane_curve",
                "vars" => ["x1", "x2", "x3"],
                "monomials" => [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
                "coeffs" => [1, 1, 1],
            ),
        )
        good_case(id) = Dict{String,Any}(
            "id" => id,
            "variety" => good_variety,
            "results" => [Dict("p" => 7, "Lpoly" => Dict("coeffs_asc" => [1, 1, 7]))],
            "notes" => "",
        )

        mktempdir() do dir
            bad = joinpath(dir, "bad.json")
            write(bad, "{ not valid json")
            @test_throws r"failed to parse as JSON" E2E._read_example_document(bad)

            notobj = joinpath(dir, "notobj.json")
            write(notobj, "[1, 2, 3]")
            @test_throws r"top level must be a JSON object" E2E._read_example_document(
                notobj,
            )

            wrongver = joinpath(dir, "wrongver.json")
            write(wrongver, """{"schema_version": "2", "cases": []}""")
            @test_throws r"schema_version must be" E2E._read_example_document(wrongver)

            nocases = joinpath(dir, "nocases.json")
            write(nocases, """{"schema_version": "3"}""")
            @test_throws r"missing required key 'cases'" E2E._read_example_document(nocases)

            casesnotarr = joinpath(dir, "casesnotarr.json")
            write(casesnotarr, """{"schema_version": "3", "cases": {}}""")
            @test_throws r"'cases' must be an array" E2E._read_example_document(casesnotarr)

            good = joinpath(dir, "good.json")
            write(good, """{"schema_version": "3", "cases": [{"id": "x"}]}""")
            cases = E2E._read_example_document(good)
            @test length(cases) == 1
            @test cases[1]["id"] == "x"
        end

        @test E2E._parse_example_case(good_case("ex1"), "p.json", 1).id == "ex1"

        missing_key = Dict{String,Any}(
            "id" => "ex1",
            "variety" => good_variety,
            "results" => [Dict("p" => 7)],
        )
        @test_throws r"missing required key 'notes'" E2E._parse_example_case(
            missing_key,
            "p.json",
            1,
        )

        empty_id = merge(good_case("ex1"), Dict{String,Any}("id" => ""))
        @test_throws r"empty or non-string id" E2E._parse_example_case(
            empty_id,
            "p.json",
            1,
        )

        bad_variety_type = merge(good_case("ex1"), Dict{String,Any}("variety" => "nope"))
        @test_throws r"'variety' must be an object" E2E._parse_example_case(
            bad_variety_type,
            "p.json",
            1,
        )

        missing_variety_key = merge(
            good_case("ex1"),
            Dict{String,Any}("variety" => Dict{String,Any}("coeff_domain" => Dict())),
        )
        @test_throws r"variety is missing required key" E2E._parse_example_case(
            missing_variety_key,
            "p.json",
            1,
        )

        empty_results = merge(good_case("ex1"), Dict{String,Any}("results" => []))
        @test_throws r"'results' must be a nonempty array" E2E._parse_example_case(
            empty_results,
            "p.json",
            1,
        )

        non_array_results =
            merge(good_case("ex1"), Dict{String,Any}("results" => "notarray"))
        @test_throws r"'results' must be a nonempty array" E2E._parse_example_case(
            non_array_results,
            "p.json",
            1,
        )

        case_json(id) = """
        {"id": "$(id)", "variety": {"coeff_domain": {"kind": "integer"}, "dim": 1, "non_middle_factors": {"kind": "projective_lefschetz", "middle_factor_content": "full"}, "model": {"kind": "plane_curve", "vars": ["x1", "x2", "x3"], "monomials": [[3, 0, 0], [0, 3, 0], [0, 0, 3]], "coeffs": [1, 1, 1]}}, "results": [{"p": 7, "Lpoly": {"coeffs_asc": [1, 1, 7]}}], "notes": ""}
        """
        document_json(cases_json) = """{"schema_version": "3", "cases": [$(cases_json)]}"""

        mktempdir() do dir
            dup_within = joinpath(dir, "dup_within.json")
            write(dup_within, document_json(case_json("dup") * ", " * case_json("dup")))
            into = Dict{String,E2E.ExampleCase}()
            @test_throws r"duplicate example id" E2E._load_examples_into!(into, dup_within)

            f1 = joinpath(dir, "a.json")
            write(f1, document_json(case_json("shared")))
            f2 = joinpath(dir, "b.json")
            write(f2, document_json(case_json("shared")))
            into2 = Dict{String,E2E.ExampleCase}()
            E2E._load_examples_into!(into2, f1)
            @test_throws r"duplicate example id" E2E._load_examples_into!(into2, f2)
        end
    end

    @testset "loader — execution records" begin
        mktempdir() do dir
            records_dir = joinpath(dir, "records")
            mkpath(records_dir)

            bad = joinpath(records_dir, "bad.toml")
            write(bad, "name = \"unterminated")
            @test_throws r"failed to parse as TOML" E2E.load_execution_records(dir)
            rm(bad)

            missing_key = joinpath(records_dir, "missing_key.toml")
            write(missing_key, "[[tests]]\nname = \"x\"\n")
            @test_throws r"missing required key 'test'" E2E.load_execution_records(dir)
            rm(missing_key)

            not_array = joinpath(records_dir, "not_array.toml")
            write(not_array, "test = \"nope\"\n")
            @test_throws r"'test' must be an array of tables" E2E.load_execution_records(
                dir,
            )
            rm(not_array)

            missing_field = joinpath(records_dir, "missing_field.toml")
            write(missing_field, "[[test]]\nname = \"r1\"\ntype = \"zeta_coefficients\"\n")
            @test_throws r"missing required key 'example'" E2E.load_execution_records(dir)
            rm(missing_field)

            empty_name = joinpath(records_dir, "empty_name.toml")
            write(
                empty_name,
                "[[test]]\nname = \"\"\ntype = \"zeta_coefficients\"\nexample = \"ex\"\n",
            )
            @test_throws r"empty or non-string name" E2E.load_execution_records(dir)
            rm(empty_name)

            r1 = joinpath(records_dir, "r1.toml")
            write(
                r1,
                "[[test]]\nname = \"dup\"\ntype = \"zeta_coefficients\"\nexample = \"ex\"\n",
            )
            r2 = joinpath(records_dir, "r2.toml")
            write(
                r2,
                "[[test]]\nname = \"dup\"\ntype = \"zeta_coefficients\"\nexample = \"ex\"\n",
            )
            @test_throws r"duplicate execution record name" E2E.load_execution_records(dir)
            rm(r1)
            rm(r2)

            ok = joinpath(records_dir, "ok.toml")
            write(
                ok,
                "[[test]]\nname = \"ok1\"\ntype = \"zeta_coefficients\"\nexample = \"ex\"\nruntime = 1.0\n",
            )
            recs = E2E.load_execution_records(dir)
            @test length(recs) == 1 && recs[1].name == "ok1"
        end
    end
end

@testset "double-cover model conversion" begin
    catalogue = E2E.load_example_catalogue(dirname(@__DIR__))
    hyperelliptic = catalogue.examples["g2_d5_a"]
    curve = E2E.DoubleCoverModels.build_input(hyperelliptic, 3)
    x, z = Oscar.gens(parent(curve))
    @test Oscar.total_degree(curve) == 6
    @test curve == x^5 * z - x * z^5 + z^6
    @test DeRham.check_smoothness(curve)
    curve_record = E2E.ExecutionRecord(
        "double_cover_curve",
        "zeta_coefficients",
        String[],
        0.1,
        hyperelliptic.id,
        3,
        Dict{String,Any}(),
        "synthetic.toml",
    )
    curve_frontend = E2E.Common.build_input(hyperelliptic, curve_record)
    @test curve_frontend isa DeRham.DoubleCover
    @test DeRham.polynomial(curve_frontend) == curve
    @test_throws r"does not support model.kind" E2E.Common.validate_geometry(
        hyperelliptic,
        "point_counts",
    )

    h_model = Dict{String,Any}(
        "kind" => "hyperelliptic",
        "f_coeffs_asc" => [1, 0, 1, 1],
        "h_coeffs_asc" => [1, 1],
    )
    h_variety = Dict{String,Any}(
        "coeff_domain" => Dict("kind" => "integer"),
        "dim" => 1,
        "genus" => 1,
        "model" => h_model,
    )
    h_example = E2E.ExampleCase("nonzero_h", "synthetic.json", h_variety, Any[], "")
    curve_with_h = E2E.DoubleCoverModels.build_input(h_example, 3)
    x, z = Oscar.gens(parent(curve_with_h))
    @test curve_with_h == x^3 * z + 2 * x^2 * z^2 + 2 * x * z^3 + 2 * z^4
    @test DeRham.check_smoothness(curve_with_h)

    zero_h_model = Dict{String,Any}(
        "kind" => "hyperelliptic",
        "f_coeffs_asc" => [1, 0, 1, 1],
        "h_coeffs_asc" => Int[],
    )
    zero_h_variety = Dict{String,Any}(
        "coeff_domain" => Dict("kind" => "integer"),
        "dim" => 1,
        "genus" => 1,
        "model" => zero_h_model,
    )
    zero_h_example = E2E.ExampleCase("zero_h", "synthetic.json", zero_h_variety, Any[], "")
    curve_without_h = E2E.DoubleCoverModels.build_input(zero_h_example, 3)
    x, z = Oscar.gens(parent(curve_without_h))
    @test curve_without_h == x^3 * z + x^2 * z^2 + z^4

    degree_drop_model = Dict{String,Any}(
        "kind" => "hyperelliptic",
        "f_coeffs_asc" => [1, 0, 0, 3],
        "h_coeffs_asc" => [0],
    )
    degree_drop_variety = Dict{String,Any}(
        "coeff_domain" => Dict("kind" => "integer"),
        "dim" => 1,
        "genus" => 1,
        "model" => degree_drop_model,
    )
    degree_drop =
        E2E.ExampleCase("degree_drop", "synthetic.json", degree_drop_variety, Any[], "")
    @test_throws r"singular at infinity" E2E.DoubleCoverModels.build_input(degree_drop, 3)
    @test_throws r"p=2" E2E.DoubleCoverModels.build_input(hyperelliptic, 2)

    double_sextic = catalogue.examples["p7_dc_sextic_sparse_fk_001"]
    surface = E2E.DoubleCoverModels.build_input(double_sextic, 7)
    x, y, z = Oscar.gens(parent(surface))
    @test Oscar.total_degree(surface) == 6
    @test surface ==
          x^6 + 3 * x^3 * y^2 * z + x * y^2 * z^3 + y^6 + y^5 * z + 4 * y^4 * z^2 + z^6
    @test DeRham.check_smoothness(surface)
    @test_throws r"p=2" E2E.DoubleCoverModels.build_input(double_sextic, 2)

    p2_example =
        (model, dim) -> E2E.ExampleCase(
            "synthetic_p2",
            "synthetic.json",
            Dict{String,Any}(
                "coeff_domain" => Dict("kind" => "integer"),
                "dim" => dim,
                "model" => model,
            ),
            Any[],
            "",
        )
    p2_model = Dict{String,Any}(
        "kind" => "double_cover_P2",
        "branch_vars" => ["x", "y", "z"],
        "branch_monomials" => [[6, 0, 0]],
        "branch_coeffs" => [1],
    )
    @test_throws ArgumentError E2E.DoubleCoverModels.build_input(p2_example(p2_model, 1), 7)
    @test_throws ArgumentError E2E.DoubleCoverModels.build_input(
        p2_example(merge(copy(p2_model), Dict("branch_vars" => ["x", "y"])), 2),
        7,
    )
    @test_throws ArgumentError E2E.DoubleCoverModels.build_input(
        p2_example(merge(copy(p2_model), Dict("branch_coeffs" => [1, 2])), 2),
        7,
    )
    @test_throws ArgumentError E2E.DoubleCoverModels.build_input(
        p2_example(
            merge(
                copy(p2_model),
                Dict("branch_monomials" => [[3, 0, 0]], "branch_coeffs" => [1]),
            ),
            2,
        ),
        7,
    )
    @test_throws ArgumentError E2E.DoubleCoverModels.build_input(
        p2_example(
            merge(
                copy(p2_model),
                Dict(
                    "branch_monomials" => [[6, 0, 0], [0, 5, 0]],
                    "branch_coeffs" => [1, 1],
                ),
            ),
            2,
        ),
        7,
    )

    surface_record = E2E.ExecutionRecord(
        "double_cover_surface",
        "zeta_coefficients",
        String[],
        0.1,
        double_sextic.id,
        7,
        Dict{String,Any}(),
        "synthetic.toml",
    )
    surface_frontend = E2E.Common.build_input(double_sextic, surface_record)
    @test surface_frontend isa DeRham.DoubleCover
    @test DeRham.polynomial(surface_frontend) == surface
    @test_throws r"does not support model.kind" E2E.Common.validate_geometry(
        double_sextic,
        "point_counts",
    )
end
