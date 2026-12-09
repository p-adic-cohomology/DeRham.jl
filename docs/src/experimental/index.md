# Experimental algorithms

Algorithms documented in this section have no proof of correctness, and their
precision choices are not certified. Their symbols are public but not exported.

## Support-cone reduction

Projective hypersurfaces can select the experimental CPU policy with
`algorithm=:supportcone` in `DeRham.zeta_coefficients`. The policy builds exact
plans from the exponent vectors in the defining polynomial's support, sorting
those vectors lexicographically. To bound construction cost, it always includes
the lexicographically first full-rank subcone when one exists, searches at most
the first 256 support-index combinations for more candidates, and retains at
most 64. Candidate subcones may overlap and do not form a triangulation. For a
chain key it takes the first retained subcone containing the key, uses floored
Cramer coordinates for chunk lengths, and lowers the largest length first
(lowest index breaks ties) until the plan reaches the terminal pole order.
Planned chunks are checked against the frontend's `V_S(u,k)` predicate. Keys
without a valid retained support plan fall back to the depth-first direction
rule. An impossible fallback direction raises an error before calling the
shared direction chooser.

With `controlled_reduction_method=:Ssmooth`, the support-cone policy uses the
caller's `S`, and the default `S=[-1]` expands to all ambient indices.
Explicit `S=[]` uses the
[empty-selection dense handoff](@ref "Empty-selection dense handoff") for
nondegenerate models. At pole order `n+1` the sparse phase hands off to
`:akr_levelbylevel` by default. With an empty selection, candidate support
chunks only need to fit the key and the remaining pole orders. The policy
runs on the CPU for projective hypersurfaces using the standard reduction
context. Compare its results with a proven policy such as `:depthfirst`
for the varieties and primes of interest.

## AKR pole reduction

Projective hypersurfaces accept three experimental AKR algorithm symbols:
`:akr`, `:akr_naive`, and `:akr_levelbylevel`. The first two select the
original method, which reduces each monomial's pole-order chain separately.
`:akr_levelbylevel` combines terms at each pole order. It stores the nonzero
working-ring residues by exponent tuple when cutoff relations are available.
It applies the shifted relations and their derivatives to active monomials
and combines the results with any terms already at the next pole. Coefficients
that cancel disappear from the dictionary. This works with UInt64 and BigInt
and can use storage proportional to the full graded dimension on dense inputs.

In the original method, cached UInt64 maps differentiate coefficient vectors
and cached BigInt maps differentiate polynomials. Both integer representations
differentiate shifted monomials directly when a cutoff map exceeds the cache
budget.

These algorithms are selected with `zeta_coefficients(...; algorithm=...)`.
They are not part of the default reduction heuristic.

When `S` contains all variables and the characteristic does not divide the
hypersurface degree, AKR builds one Jacobian relation table at degree
`(n + 1)(d - 2) + 1` and obtains higher-degree relations by multiplying those
cutoff relations by monomials. For a proper variable subset or a characteristic
dividing the degree, AKR keeps the per-pole-order pseudo-inverse path, which
differentiates polynomials.

The level-by-level schedule converts the terminal dictionary, including input
terms at that pole, to a polynomial. The catalogue compares both AKR schedules
against the default reduction on the fixed Fermat quartic over `F₃` with
`changef=false`, `termorder=:invlex`, and requested relative precision 1.
The comparison uses the requested absolute precision of each column.

In earlier runs, entry `(21, 1)` was 18 modulo 27 with level-by-level AKR and
9 with default and chain-by-chain reduction. The original per-pole-order loop
and the earlier cutoff loop both skipped the terminal-pole input. The original
full-matrix calculation reached the time limit, leaving its entry unverified.

## Dense reduction handoff

Projective hypersurfaces also accept the experimental keywords
`dense_reduction` and `handoff_pole_order`. The controlled policy reduces to the
handoff order. Terms at or below the handoff bypass the controlled policy
and join its output before the selected AKR method reduces to the terminal
pole order. This dense stage uses all projective variables, regardless of
the `S` used earlier, so it can use the cutoff path when the characteristic
is coprime to the degree. Explicitly setting `handoff_pole_order` to the
maximum source order selects the dense model setup and bypasses the controlled
policy and its `S` validation. With both handoff keywords omitted, an AKR
preset still validates `S` and uses it to select the cutoff or per-pole setup.
If an explicit handoff finds a nonsmooth model, it raises
`ArgumentError` with `changef=false` and returns `false` with `changef=true`.
The per-pole dense fallback requires the partial derivatives to span the
numerator space through the Jacobian reduction map. When the characteristic
divides the degree, a smooth hypersurface can have a common projective zero
of the partial derivatives outside the hypersurface. At a maximum handoff
above the terminal order, model setup rejects this case with an
`ArgumentError`. The final stage projects
each numerator to cohomology at its actual pole order and adds the prescaled
projections in the working ring. It then removes the common prescale from the
combined Frobenius column. The handoff order ranges from the terminal pole
order to the greatest pole order among the generated Frobenius source terms.
Dense reduction projects the returned numerators directly and reuses basis
inverses and cofactor monomials when multiple contributions visit the same
pole order within one Frobenius matrix. The controlled-only path can
precompute a projection matrix for the highest pole order.

Both the scalar and vector overloads of [`frobenius_matrix_with_precision`](@ref)
accept the dense handoff keywords when at least one Hodge-filtered piece
requests positive relative precision. Any zero entry requires
`p ≥ nvars(parent(f)) - 1`. An all-zero request requires both handoff
keywords to be `nothing`. With an experimental reduction, the requested
relative precision sets the working precision and the accuracy of the
returned Frobenius matrix is uncertified.

`dense_reduction` accepts `:akr_naive` or `:akr_levelbylevel`; `:akr` is an
alias for `:akr_naive`. A controlled policy requires an explicit
`handoff_pole_order` when `dense_reduction` is specified. An AKR `algorithm`
preset selects its dense method implicitly. If you also supply an explicit
method, it must match the preset after alias resolution. With an explicit
`handoff_pole_order`, the preset first reduces to that intermediate order and
then continues to the terminal pole order. A preconfigured `context` allows
only the terminal handoff order.

With `:Ssmooth`, nonempty `S`, and both handoff keywords omitted, `algorithm`
selects these stages.

| `algorithm` | Controlled policy | Handoff | Dense method | Final step |
| --- | --- | --- | --- | --- |
| `:default` | Existing automatic policy | Terminal order | None | Cohomology projection |
| `:pchunk`, `:depthfirst`, `:varbyvar` | Selected policy | Terminal order | None | Cohomology projection |
| `:akr`, `:akr_naive` | None | Top source order | `:akr_naive` | Cohomology projection |
| `:akr_levelbylevel` | None | Top source order | `:akr_levelbylevel` | Cohomology projection |

Use `zeta_coefficients(f; algorithm=:depthfirst,
dense_reduction=:akr_levelbylevel, handoff_pole_order=4)` to start from a
defining polynomial, run controlled reduction to pole order 4, and continue
with level-by-level AKR reduction.

For dense-only execution, take the maximum of
the terminal order and `p * (m + N_m[m] - 1)` over the cohomology basis
pole orders `m` whose effective series precision `N_m[m]` is positive.
This example computes the maximum using the same relative precision as the
coefficient calculation. The cubic has basis elements at orders 1 and 2,
with terminal order 2.

```julia
using DeRham, Oscar

_, (x, y, z) = polynomial_ring(GF(2), ["x", "y", "z"])
f = x^2*y + y^2*z + z^2*x
relative_precision = 2
_, _, N_m, _ = DeRham.precision_information_max_auto_r(f, relative_precision)
handoff = maximum((2 * (m + N_m[m] - 1) for m in (1, 2) if N_m[m] > 0); init = 2)
DeRham.zeta_coefficients_with_precision(
    f,
    relative_precision;
    algorithm = :depthfirst,
    dense_reduction = :akr_levelbylevel,
    handoff_pole_order = handoff,
    changef = false,
)
```

Here the maximum is 12 and the coefficients are `ZZRingElem[2, 0, 1]`.

The reduction pipeline prepares the working-ring numerators and context for
`dense_reduce`. Direct calls use these prepared inputs, including the AKR
relation cache for pole reduction or the exponent cache for final projection.
These methods have no proof of correctness and their precision choices are
not certified.

```@docs
DeRham.AbstractDenseReduction
DeRham.dense_reduce
DeRham.AKRNaiveDenseReduction
DeRham.AKRLevelByLevelDenseReduction
DeRham.PrecomputedDenseReduction
```

## Empty-selection dense handoff

Projective hypersurfaces accept explicit `S=[]` with DepthFirst, PChunk,
VarByVar, or SupportCone. The direction support condition is vacuous for an
empty selection.
See [Costa's Proposition 1.15](https://math.mit.edu/~edgarc/files/EdgarCosta-PhDthesis.pdf#page=21).
The controlled model check uses the ideal generated by
`x_i ∂f/∂x_i` for every variable. A fixed model must be nondegenerate for
this check. The usual `changef` option controls whether model setup may
try a change of variables.

With both handoff keywords omitted, `S=[]` selects a handoff at pole order
`n+1` and continues with `:akr_levelbylevel`. The default algorithm selects
DepthFirst for this selection. At pole order `m`, the controlled key has
degree `d(m-n)-1`. This gives enough exponents for a degree-`d` direction
above the handoff and leaves degree `d-1` at the handoff. VarByVar and
SupportCone bound their chunks by the remaining pole orders and the number
of times the direction fits the key.
The dense stage receives the unshifted, prescaled numerators and reduces them
to order `n` before the final cohomology projection. To choose a different
dense method, supply it with an explicit handoff order of at least `n+1`.
