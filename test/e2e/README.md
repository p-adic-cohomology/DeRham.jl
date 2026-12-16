# E2E test catalogue

A declarative, metadata-driven catalogue for DeRham's end-to-end
zeta-coefficient and invariant tests. Example data (the mathematical variety
plus stored `Lpoly` results and optional invariant notes) is separate from
execution records (which invariant executor to run, with which parameters,
tags, and runtime). `Pkg.test()` runs the catalogue as part of the conventional
test suite; see `test/runtests.jl`.

## Add local JSON example data

Add a file under `test/e2e/examples/` (any subdirectory — placement has no
execution semantics) containing one or more grouped cases in the
[zeta_test_suite v3 schema](https://github.com/jjgarzella/zeta_test_suite)
(`schema.json` there is the normative definition):

```json
{
  "schema_version": "3",
  "cases": [
    {
      "id": "my_new_example",
      "variety": {
        "coeff_domain": { "kind": "integer" },
        "dim": 1,
        "non_middle_factors": {
          "kind": "projective_lefschetz",
          "middle_factor_content": "full"
        },
        "model": {
          "kind": "plane_curve",
          "pretty": "x1^3 + x2^3 + x3^3 = 0",
          "vars": ["x1", "x2", "x3"],
          "monomials": [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
          "coeffs": [1, 1, 1]
        }
      },
      "results": [
        { "p": 7, "Lpoly": { "coeffs_asc": [1, 1, 7] } }
      ],
      "notes": "why this case exists"
    }
  ]
}
```

The `zeta_coefficients` executor supports `model.kind` of `plane_curve` (3
variables), `projective_hypersurface` (>= 2 variables), `hyperelliptic`,
`double_cover_P2`, or `cyclic_cover`, with `coeff_domain.kind == "integer"`.
Cover models supply homogeneous branch polynomials. The
`cubic_surface_frobenius` executor also supports cubic covers. DeRham
returns the **primitive** middle factor. Set `middle_factor_content` to
`"primitive"` for surfaces. Odd-dimensional varieties may use `"primitive"`
or `"full"` because those factors coincide. `Lpoly.coeffs_asc` is
**ascending** (constant term first); DeRham's own `zeta_coefficients` return
value is **descending** (leading coefficient first) — the executor reverses
the stored coefficients and rejects an accidentally-reversed `coeffs_asc` (its
first entry must be `1`).

Example ids must be nonempty and globally unique across every local file and
the pinned artifact.

## Add a TOML execution record

Add (or append to) a `[[test]]` array-of-tables entry under
`test/e2e/records/` (any subdirectory):

```toml
[[test]]
name = "my_new_example_default"
type = "zeta_coefficients"
tags = []
runtime = 0.1
example = "my_new_example"
parameters = { algorithm = "depthfirst", fastevaluation = true }
```

- `name` must be nonempty and globally unique across every record file.
- `runtime` is the measured execution time in seconds, used only for
  `--workflow=` membership. Record the harness's `actual_runtime` from a primed
  workflow on the shared development host under its usual load, where the tiers
  run. Identify the workflow and source revision because their warmed paths can
  differ. Use Julia 1.13.2; update
  affected records in the same change when an implementation change affects
  their speed.
- `example` must match an example `id`. If that example has more than one
  prime result, also set `p = <prime>` to disambiguate.
- `tags` must be a subset of the `[tags]` allowed list in `config.toml`.
  Use `--tag=sqrt_linear_recurrence` for the square-root DepthFirst and PChunk
  cases, `--tag=sextic_k3` for the degree-2 K3 sextic records, and
  `--tag=double_cover` for the double-cover catalogue and `--tag=cyclic_cover`
  for the cubic and quartic cover regressions. A `gpu` tag
  (or `parameters.use_gpu = true`) marks the record as requiring a functional
  CUDA device.
- Use the record-specific parameters below. `point_counts` and `k3_picard_rank`
  require a positive integer `k`. The notes-based `a_number` and
  `artin_invariant` executors accept no parameters.

### Supported record types

| `type` | Expected value and input | Record-specific parameters |
| --- | --- | --- |
| `zeta_coefficients` | Stored `Lpoly`; hypersurfaces and supported cover models | None required |
| `cubic_surface_frobenius` | Stored primitive `Lpoly` Tate-twisted and reduced modulo `p`; cubic surfaces | None required |
| `akr_frobenius_matrix` | Frobenius matrix stored in `derham-invariants` notes; quartic K3 | `algorithm`, `relative_precision = 1`, `changef = false` |
| `sperber_voight_frobenius` | Stored primitive `Lpoly` evaluated at `p*T`; integral plane curves or projective hypersurfaces | `algorithm = "sperber_voight"`, integer `algorithm_precision` ≥ 2 |
| `newton_polygon` | Stored `Lpoly` and the example polynomial | None required |
| `point_counts` | Stored `Lpoly` and the example dimension | `k`: positive extension degree |
| `picard_rank_bound` | Stored `Lpoly`; projective surface | None required |
| `k3_geometric_picard_rank` | Stored `Lpoly`; quartic K3 surface | None required |
| `k3_picard_rank` | Stored `Lpoly`; quartic K3 surface | `k`: positive extension degree |
| `k3_picard_realization_degree` | Stored `Lpoly`; quartic K3 surface | None required |
| `artin_mazur_height` | Stored `Lpoly`; quartic K3 surface | None required |
| `a_number` | `derham-invariants` notes value; plane curve | None |
| `artin_invariant` | `derham-invariants` notes value; supersingular quartic K3 over an odd prime | None; note value must be in `1:10` |

An `akr_frobenius_matrix` fixture stores a 21 × 21 array of matrix rows in
the `derham-invariants` notes. Entries are integer residues lifted to
`ZZ`, in DeRham's internal cohomology basis with `termorder = "invlex"` and
relative precision 1. Use a fixed model
`F` that is already smooth for the selected `S`, and set `changef=false`
in the record and in the reference computation. Generate the reference with
`DeRham.frobenius_matrix_with_precision(F, 1; algorithm = :default, changef = false, termorder = :invlex)`
and the same remaining computation options as the record. Omit
`dense_reduction`, `handoff_pole_order`, and the catalogue-only
`handoff_source_order` from the reference. Use the default `S` in the reference
for an empty-selection record. Lift and store each row in the returned order.
The record accepts `akr`, `akr_naive`, `akr_levelbylevel`, and `depthfirst` with
`S=[]`. The executor fixes the basis order, precision request and return type.
For a column whose basis vector has pole order `m`, the
comparison uses modulus `p^(4 - m)` from requested relative precision 1.
Leave `algorithm_precision`, `series_precision`, and `givefrobmat` unset for
these records.

The `sperber_voight_frobenius` parameters must contain exactly
`algorithm = "sperber_voight"` and an integer `algorithm_precision` of at
least 2. Use a `plane_curve` or `projective_hypersurface` model with
`coeff_domain.kind = "integer"`. Use a smooth reduction of degree at least
two over an odd prime field of characteristic prime to the degree. Set
`non_middle_factors.kind = "projective_lefschetz"` and
`middle_factor_content = "primitive"`. In odd dimension, `"full"` is also
accepted because the full and primitive middle factors coincide. The executor
compares `det(1 - T*α)` with `Lpoly(p*T)` modulo `p^algorithm_precision`.
Use `--tag=sperber_voight` to select these records together.

The other `Lpoly`-derived record types share the DeRham computation options
`S`, `verbose`, `changef`, `givefrobmat`,
`algorithm`, `controlled_reduction_method`, `dense_reduction`, `handoff_pole_order`,
`termorder`, `vars_reversed`,
`fastevaluation`, `always_use_bigints`, `use_gpu`, `use_threads`,
`linear_recurrence_algorithm`, and `sqrt_linear_recurrence_min_length`.
`algorithm` accepts `default`, `depthfirst`, `varbyvar`, `pchunk`, `akr`, `akr_naive`,
`akr_levelbylevel`, or `supportcone`. The two handoff options and `supportcone`
apply to projective hypersurfaces. For cyclic covers, `algorithm` accepts
`default`, `depthfirst`, `pchunk`, or `varbyvar`. `dense_reduction` accepts
`akr`, `akr_naive`, or `akr_levelbylevel`. `handoff_pole_order` must be an integer
between the quotient's terminal pole order and the maximum generated Frobenius
source pole order.
It requires a dense method, which an AKR preset can select implicitly.
An explicit dense method must agree with the AKR preset.
A controlled policy with an explicitly chosen dense method requires an
explicit handoff order. For projective hypersurfaces with `S=[]`, the default,
DepthFirst, PChunk, VarByVar, and SupportCone policies choose the level-by-level
method and hand off at pole order `n+1` when both options are omitted.
Every explicit handoff also supplies `handoff_source_order`, the maximum
Frobenius source pole order at the executor's series precision. Catalogue
validation checks that the handoff lies between the terminal and declared
source orders. Execution checks the declaration against the generated bound
before reduction.
`S` must be an array and `termorder` must be a string. Cyclic covers of degree
greater than two require a nonempty selection.
`controlled_reduction_method` accepts `"auto"`, `"Ssmooth"`, or
`"nondegenerate"`. Select explicit nondegenerate records with
`--tag=nondegenerate`.
`linear_recurrence_algorithm` accepts `"finitediff"` or `"sqrt"`. Set
`sqrt_linear_recurrence_min_length` to a positive integer to enable the
square-root method with `"sqrt"`. Omitting the cutoff uses finite differences.
The common option parser also accepts
`relative_precision`, `series_precision`, and `algorithm_precision`.
Set `precision_theorem` to `"auto"`, `"AKRPrecision"`, `"AKRToricPrecision"`,
or `"CostaPrecision"`. An explicit theorem uses its own series and working
precisions. Use `--tag=precision_theorem` for the forced-theorem records.
`relative_precision` and `series_precision` take an integer or an array of
integers, while `algorithm_precision` takes an integer. For a double-cover
zeta record in the automatic domain ($p > 2n+1$ and unit branch degree over
the prime field), omit both `series_precision` and `algorithm_precision` to
exercise the automatic choice. Explicit records supply both values.
`relative_precision` defaults to the Weil-bound formula.
For a projective `zeta_coefficients` record with `akr`, `akr_naive`, or
`akr_levelbylevel`, a positive `algorithm_precision` overrides working precision and
the executor computes the relative and series precisions automatically.
A projective `zeta_coefficients` record with both `dense_reduction` and
`handoff_pole_order` can specify `relative_precision` by itself.
The `cubic_surface_frobenius` executor always uses relative precision 1.
It accepts a precision theorem and computes the series and working precisions.
Its parameters exclude `relative_precision`, `series_precision`,
`algorithm_precision`, and `givefrobmat`.

## Reference an example from the pinned artifact

Artifact examples (from the `zeta_test_suite` Julia artifact, resolved lazily
— `using DeRham` alone never downloads it) load into the same catalogue as
local examples, keyed by their own `id`. Reference one from a TOML record
exactly as you would a local example; there is no separate syntax.

## Run tests by name, tag, or workflow

`Pkg.test` passes `test_args` straight through to `ARGS`. Exactly one
selector may be given; a bare `Pkg.test()` defaults to `--workflow=ci`.
An invocation with only a `--name=` or `--tag=` selector runs the selected E2E
record(s) without running the conventional testsets, E2E harness tests, or
quality gates. Bare `Pkg.test()` and `--workflow=` invocations also run the
unit test files of that workflow's tier (`UNIT_TEST_TIERS` in
`test/runtests.jl`): `presubmit` runs the files marked `:presubmit`, while `ci`
and `full` run every unit test file and the quality gates.

`--unit=<file>` (a path relative to `test/`, repeatable) runs only those unit
test files, whatever their tier, and can be combined with `--name=` and
`--tag=` to run specific records as well. Use it to run the tests for the code
you changed:

```julia
Pkg.test("DeRham")                                    # --workflow=ci (default)
Pkg.test("DeRham"; test_args = ["--workflow=presubmit"])
Pkg.test("DeRham"; test_args = ["--workflow=full"])
Pkg.test("DeRham"; test_args = ["--name=my_new_example_default"])
Pkg.test("DeRham"; test_args = ["--tag=bigint"])
Pkg.test("DeRham"; test_args = ["--unit=reduction/AKR.jl"])
Pkg.test("DeRham"; test_args = ["--unit=reduction/Selection.jl", "--name=pchunk__dim_1_deg_3_fermat_1"])
```

`--workflow=presubmit` runs the explicit smoke records in `[presubmit].records`
that declare `runtime < presubmit_seconds`. The list must contain known names,
fit within `presubmit_budget_seconds` (the 35-second E2E share), and exclude
priming records so that smoke execution stays inside the measured budget.
Without an explicit list, legacy configurations select by the threshold alone.
`ci` selects every record below `ci_seconds`, and `full` selects everything;
`presubmit ⊆ ci ⊆ full` is preserved.

Presubmit fails when the combined wall time of its selected E2E records and
unit test files after priming exceeds 60 seconds, including any remaining
compilation. Setup, loading and priming are reported separately. Choose fewer
or faster smoke records when the tier exceeds its budget; do not raise the
budget or move selected computations into priming.
`--name=` and `--tag=` ignore workflow restrictions; a `--tag=` selection (like
a workflow) silently skips cases whose capability (e.g. `gpu`) is
unavailable, while an unavailable `--name=` selection fails.

Each selected record that is not skipped for an unavailable capability runs
once, timed. The harness normalizes the result and compares it with the
expected value. The `[e2e]` case line and runtime summary report that measured
execution time; the summary remains informational.

## Prime compiled code paths

`config.toml` lists the fixed priming set under `[priming].records`. The harness
runs those ordinary records before `ci` and `full` workflows and before
`--name=` or `--tag=` selections. `presubmit` runs only the priming records
whose configuration matches one of its selected records. In presubmit,
priming and selected E2E execution happen together before the unit test files,
so test method definitions do not intervene between priming and E2E execution.
CI/full run their unit files after priming and before selected E2E execution,
then run the quality gates. Each
priming result is checked like any other record, and a priming record that is
also selected runs only once. A priming-only record that requires an unavailable
capability is skipped; when explicitly selected by `--name=`, it follows the
exact-selection rule above and fails if the capability is unavailable.

Keep the complete priming set under five minutes in one fresh Julia 1.13.2
process. A validation guard requires a priming record for every configuration
whose cheapest catalogue record has `runtime < ci_seconds`; configurations
whose records all meet or exceed that threshold are exempt. A configuration
uses variety dimension and the code-path options `algorithm`,
`controlled_reduction_method`, `dense_reduction`,
`linear_recurrence_algorithm`, `sqrt_linear_recurrence_min_length`,
`fastevaluation`, `changef`, `always_use_bigints`, `use_gpu`, `use_threads`,
`termorder`, and `k`. The cutoff contributes when the record requests
`linear_recurrence_algorithm="sqrt"`, enables fast evaluation on the CPU, and
its `algorithm` is `default`, `depthfirst`, or `pchunk`. An omitted `algorithm`
counts as `default` in the key even when it selects VarByVar at runtime, as it
can for a projective hypersurface with `S=[n]`. Executors share the compiled pipeline
for a dimension and option set, so executor type does not split configurations.
Integer `k` values are keyed by type, so `k=1` and `k=2` share a configuration
while an absent `k` remains distinct. The priming key uses the resolved dense
method, so `akr` and `akr_naive` share a configuration when used as
`dense_reduction`. For explicit handoffs, the key distinguishes terminal
controlled reduction, intermediate controlled-to-dense reduction, and
dense-only reduction at the maximum. It derives the route from the record's
orders. The executor verifies the bound at its effective precision during the
timed run. The key uses the controlled reduction method for the input model
and execution options. Automatic cases that would search for a nondegenerate
model have their own key because selection can succeed or fall back to S-smooth.
The selection `S` contributes through the method and handoff route.
The `cyclic_cover` model contributes its frontend and cover degree `m` to the
key.
For a projective record with `S=[]` and a controlled policy, omitting both
handoff options uses the level-by-level method and the intermediate route in
the priming key. The `empty_selection` tag selects the corresponding regressions.

When adding a record, check whether it creates a configuration that needs
priming. Add the shortest suitable existing record for that configuration to
`config.toml` before running it by name, then confirm the measured priming total
stays below five minutes. The guard reports the uncovered configuration and
asks for a priming entry when one is missing.


## Adding an executor

Add one module under `test/e2e/executors/` and register it with one `include`
and one entry in `EXECUTOR_REGISTRY` in `E2E.jl`. Keep the module's functions
focused on one invariant:

- `validate_parameters(name, parameters)` rejects unsupported record
  parameters before execution.
- `expected(example, record)` returns the expected value in the form that
  executor compares.
- `execute(input, parameters)` computes the invariant from the example's
  defining polynomial.
- `normalize(raw)` and `compare(expected, actual)` make result representation
  and equality explicit.
- `INVARIANT_NAME` identifies the invariant for notes-tag validation.
- `EXPECTED_SOURCE` is `:lpoly` when `expected` derives its value from the
  stored `Lpoly`, or `:notes` when it reads a value from the notes tag.

`Common.jl` supplies prime/result resolution, polynomial construction,
parameter conversion, capability checks, notes-tag parsing, and the stored
descending-order `Lpoly` accessor with its orientation check. Use these shared
helpers instead of duplicating catalogue behavior.

Derive expected values from the stored `Lpoly` whenever that polynomial
determines the invariant, applying DeRham's data-form function. Do not store a
second expected value for a derivable invariant. Put only values not determined
by `Lpoly` in the optional notes line:

    derham-invariants: {"5": {"a_number": 1, "artin_invariant": 2}}

The JSON object is keyed by prime strings, then invariant names. Free prose may
appear on other notes lines. Catalogue validation rejects malformed tags,
primes without a case result, unregistered invariant names, and values for
invariants derived from `Lpoly`. Do not add provenance fields or new example
file kinds.

Keep short tests on precomputed data in `test/invariants/`. Put longer
examples computed from the defining polynomial in E2E records, with an accurate
measured runtime. Run `Pkg.test(test_args=["--name=<record>"])` for each record
added or changed, plus the prescribed workflow test tier. The end-of-run
runtime table flags cases whose measured time is more than twice or less than
half their declared runtime; this is informational and does not change a test
result.

The November 25, 2026 tier refresh uses 346 measured records from the loaded-host
CI logs `20261124T142034Z-land-main-34f2ccb.log` and
`20261125T042125Z-epic4-supportcone-0ea3750.log` (kept in the coordinator's
`dispatch/medium-test-runs/logs/` evidence directory). Each declaration uses the
smaller available post-priming measurement, rounded to milliseconds. Forty-two
of those declarations are replaced by the newer post-priming measurements in
`tiers-presubmit-codex-2.log`, on source `59bb6df` under the usual shared-host
load; priming measurements are excluded. The later 40.155-second observation
for `double_cover_hyperelliptic_g2_p11` on source `93618e6` supersedes its
earlier measurement and moves it into `full`. Records without a measurement
retain their existing declaration. Seventeen formerly CI-eligible records cross
the unchanged 30-second CI threshold into `full`.

The smoke pair `double_cover_conic_nonsplit_p3` and
`double_cover_conic_split_p3` declares 14.574 and 12.009 seconds from the
loaded-host presubmit run on source `87c4af3`. This replaces their older CI
measurements, whose broader prefix had already warmed more paths. That run
passed the combined post-priming budget in 31.857 seconds, including 4.806
seconds of remaining compilation. Priming took 245.803 seconds separately.
The presubmit unit files are HodgePolygon, CharPolyFrob and Refusals.
Admit files using their timings after presubmit's own priming and preceding
tests: a broad CI prefix can hide substantial compilation cost. Slower files
remain in CI/full and are available individually through `--unit=<file>`.
The complete smoke-plus-unit budget is checked in every presubmit run.

The 20 AKR and dense handoff declarations use the harness's post-priming
actual_runtime from Julia 1.13.2 on the shared development host. The
measurement used source tree `eee9d8349ac83a302399637f693210661185e986`
and completed the fixed priming set in 81.204 seconds.
Each affected record ran once after priming. Bead `dr-qxllg` records
the command, source fingerprint, and timing log.

The pole-bound update in dr-btg9j.4 measured 89 affected CPU records with
Julia 1.13.2 on source `a6cdf074327ca2d7330b447e6ddb70394d1b76bc`. The fixed
priming set took 176.091 seconds. The affected records use the harness's
post-priming `actual_runtime`, including a separate warm measurement of the
three affected priming records. The longest wall times include periods of
shared-host contention. The affected CUDA record requires a CUDA-capable host
for a new measurement.

The AKR and dense handoff records that use the shared cutoff table were timed
alongside the Sperber–Voight records on source `4cf0e37` with Julia 1.13.2 on
the shared host. The targeted timing run completed the fixed priming set in
108.313 seconds and checked each selected record using the harness's
post-priming `actual_runtime`. Bead `dr-ayb5j.2` records the commands and raw
timing log.

The four Sperber–Voight declarations use the harness's post-priming
`actual_runtime` from the same serial 23-record selection on source `958d1bf`
with Julia 1.13.2 on the shared host. Fixed priming took 100.955 seconds.
Bead `dr-ayb5j.3` records the command and raw timing log.

The empty-selection curve declarations use post-priming `actual_runtime`
from the stock `--tag=empty_selection` run on source tree
`e5329f0dd413821caa3dd1cc52c5869dfbe72ee5`. The K3 declaration uses the same
record's checked execution after its isolated primer in the shared-image
session on that tree. Both measurements used Julia 1.13.2 on the shared host.
Bead `dr-vnezy` records the commands and timings.

The VarByVar empty-selection cubic declaration uses the harness's
post-priming `actual_runtime` from stock Julia 1.13.2 on the shared host.
The same record ran once as an isolated primer before the measured run on
source tree `e0699d5b88b63ee697f99c9dd542b25fe8527b70`. Bead `dr-rkgrn.2`
records the command and timings.

The SupportCone empty-selection declarations use post-priming
`actual_runtime` from stock Julia 1.13.2 on the shared host.
`--tag=empty_selection` measured the quartic after the cubic primer on tree
`e72d9c913f60893ce543c9732b57ff173633449a`.
`--name=empty_s_supportcone_fermat_cubic_p7` measured the cubic after the
quartic primer on tree `7847a4f86d688aa45d8526e983f871a7467a7f55`.

The sparse quartic, Fermat cubic surface, and pole-order-eight handoff
declarations use catalogue `actual_runtime` on source `73df0af` with stock
Julia 1.13.2 on the shared host. The run used the fixed priming set, which
includes the cubic surface, and then ran the two quartic cases. The explicit
handoff uses the stored quartic reference, independently verified by counting
11, 83, and 296 points over F7, F49, and F343, respectively.

The December 10, 2026 refresh of 100 declarations uses the harness's
post-priming `actual_runtime` from exact-name selections on source
`8d6518fc804db34c3981c6536a5625d85add3949` with Julia 1.13.2 on the shared
development host. The fixed priming set took 83.898 seconds. Fixed seeds
selected the nondegenerate engine for records whose default searches for a
model.

The small-characteristic quartic selection update uses the median of three
post-priming `actual_runtime` measurements for each of the 59 Artin-invariant
records and `baseline__vanishing_3`. The exact-name runs used Julia 1.13.2
on source `d255a0d0e45a4e29ba0178dadf1f39773289859b` and on main at
`0efa60f13b05edc3e45cc43dce3a6ef8c976a7e5`. Both arms ran the fixed priming
list from that main revision plus `zenodo_artin_invariant_p5_r135`.

The Sperber–Voight runtime refresh uses Julia 1.13.2 and source `b8de73e`
on the shared host. The boundary cubic and dense quartic declarations use
post-priming `actual_runtime` from stock `--tag=sperber_voight`. The Fermat
cubic and threefold are themselves primers, so their declarations use the
harness's checked execution after their isolated priming set.

The precision-theorem declarations use post-priming `actual_runtime` from
`--tag=precision_theorem` with Julia 1.13.2 on the shared host and source tree
`5aee99362036cd46e2e59a8cdfdd8cc3f72ebdfc` (commit `1363a61`). All 15 selected
records passed, including the five sextic double planes. Their measured
execution times total 22.822 seconds. The 41 runnable primers took 60.786
seconds, and two GPU primers were skipped.

The matrix-only runtime refresh uses post-priming `actual_runtime` from
Julia 1.13.2 on the shared host and source tree
`d3b115a78c0b39292e1f1a155ba3827274d9c791` (commit `5fb0025`). The exact-name
selection covered the four records in
`records/invariants/akr_matrix_agreement.toml`,
`empty_s_depthfirst_fermat_k3_p3_matrix`, and all 59 records in
`records/invariants/artin_invariant.toml`. The four affected catalogue
primers ran in their configured order and took 33.373 seconds. All 64
post-priming measurements passed in 151.804 seconds of wall time. The existing
executors used relative precision 1 for matrix agreement and `[0, 1, 2]`
for Artin invariants.

The follow-up compared `f1a0705` and `0512898` in one Julia 1.13.2 process on
the shared host. Both versions ran the same fixed priming set. The 41 runnable
primers took 127.811 seconds on the base and 84.854 seconds on the head. Two GPU
primers were skipped on each revision.

All 40 exact-name records passed on both revisions, covering 14 a-number
records, 24 Artin–Mazur height records, and two quartic K3 Newton polygon
records. Each pair used the same random seed and ran back to back, alternating
which revision went first. Records in the priming set also had a separate
checked execution after priming.

The catalogue uses the head's `actual_runtime` for 24 records. Fifteen records
use the `f1a0705` declarations because the base measurement differed from its
declaration by more than a factor of two. The `derived_newton_k3f3_full` record
uses its `f1a0705` declaration to preserve its workflow tier.
`derived_artin_mazur_height_k3f3_full` and `zenodo_artin_mazur_height_p3_h10`
run in CI with declarations of 10.276 and 9.869 seconds. Bead `dr-0fw7v` records
the commands and timing log.

The 39 cyclic-cover records from commit `0594c21` use the harness's post-priming
`actual_runtime` on source tree `516b1cc94bd29cf310d002b987af5c4310d3af47`
(commit `0594c21`) with stock Julia 1.13.2 on the shared development host.
The `--tag=cyclic_cover` run completed the fixed priming set in 197.233
seconds, with two GPU primers skipped, and then checked 36 records.
A separate run executed the three cyclic-cover primers in their configured
order before measuring each once. Bead `dr-vq6kz` records the commands and
timings.

The negative-sign cubic surface declares 1.478 seconds from the harness's
post-priming `--name=cyclic_cover_cubic_surface_p11_negative_sign` run with
Julia 1.13.2 on the shared host and source tree
`10996857c92c52475b455c153d3107e8b2b2a3af`.
