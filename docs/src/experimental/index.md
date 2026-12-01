# Experimental algorithms

Algorithms documented in this section have no proof of correctness, and their
precision choices are not certified. Their symbols are public but not exported.

## AKR pole reduction

Projective hypersurfaces accept three experimental AKR algorithm symbols:
`:akr`, `:akr_naive`, and `:akr_levelbylevel`. The first two select the
original method, which reduces each monomial's pole-order chain separately.
`:akr_levelbylevel` combines terms at each pole order before applying the
reduction map. Cached UInt64 maps differentiate coefficient vectors. When a
cutoff map exceeds the remaining cache budget, both integer representations
differentiate shifted monomials directly. Cached BigInt maps and the
pseudo-inverse path differentiate polynomials.

These algorithms are selected with `zeta_coefficients(...; algorithm=...)`.
They are not part of the default reduction heuristic.

When `S` contains all variables and the characteristic does not divide the
hypersurface degree, AKR builds one Jacobian relation table at degree
`(n + 1)(d - 2) + 1` and obtains higher-degree relations by multiplying those
cutoff relations by monomials. For a proper variable subset or a characteristic
dividing the degree, AKR keeps the per-pole-order pseudo-inverse path.

The level-by-level schedule adds input terms already at the terminal pole to
the reduced numerator. The catalogue compares both AKR schedules against the
default reduction on the fixed Fermat quartic over `F₃` with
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
is coprime to the degree. At the maximum source order, the pipeline uses
the dense model setup and skips controlled reduction. The final stage projects
each numerator to cohomology at its actual pole order and adds the prescaled
projections in the working ring. It then removes the common prescale from the
combined Frobenius column. The handoff order ranges from the terminal pole
order to the greatest pole order among the generated Frobenius source terms.

`dense_reduction` accepts `:akr_naive` or `:akr_levelbylevel`; `:akr` is an
alias for `:akr_naive`. A controlled policy requires an explicit
`handoff_pole_order` when `dense_reduction` is specified. An AKR `algorithm`
preset selects its dense method implicitly. If you also supply an explicit
method, it must match the preset after alias resolution. With an explicit
`handoff_pole_order`, the preset first reduces to that intermediate order and
then continues to the terminal pole order. A preconfigured `context` allows
only the terminal handoff order.

With both handoff keywords omitted, `algorithm` selects these stages.

| `algorithm` | Controlled policy | Handoff | Dense method | Final step |
| --- | --- | --- | --- | --- |
| `:default` | Existing automatic policy | Terminal order | None | Precomputed |
| `:pchunk`, `:depthfirst`, `:varbyvar` | Selected policy | Terminal order | None | Precomputed |
| `:akr`, `:akr_naive` | None | Top source order | `:akr_naive` | Precomputed |
| `:akr_levelbylevel` | None | Top source order | `:akr_levelbylevel` | Precomputed |

Use `zeta_coefficients(f; algorithm=:depthfirst,
dense_reduction=:akr_levelbylevel, handoff_pole_order=4)` to start from a
defining polynomial, run controlled reduction to pole order 4, and continue
with level-by-level AKR reduction.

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
