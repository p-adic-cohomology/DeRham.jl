# Sperber–Voight Frobenius

`DeRham.sperber_voight_frobenius_matrix` computes the projective Dwork–Cartier
operator for smooth hypersurfaces over odd prime fields with `p ∤ d` and
`d ≥ 2`. The algorithm accepts arbitrary monomial support. Its grouped
coefficient calculation expands ordinary powers of the defining polynomial,
so the cost grows with the number of monomials in those powers.

The caller supplies the working precision. The default output-pole cutoff
uses the linear splitting bound. An explicit `series_precision` may request
a shorter truncation for experiments.

## Basis and normalization

Write `N` for the number of variables, `d` for the degree, and `f̂` for the
coefficientwise Teichmüller lift. Set `W = πw` with `π^(p-1) = -p`. In the
positive-exponent projective complex, the monomial `W^h x^μ` has
`sum(μ) = dh`. Its de Rham representative is
`(h-1)! x^(μ-1) Ω/(-f̂)^h`, where `μ-1` subtracts one from each coordinate.

After removing the product of the variables, the graded quotient is the
ordinary Jacobian quotient in numerator degrees `dh-N`. Smoothness and Euler's
identity give a regular sequence of partial derivatives of degree `d-1`.
Their quotient vanishes at and above `N(d-2)+1`. The sparse elimination uses
unit pivots modulo `p` and takes the unpivoted monomials as the basis below
this cutoff. Higher numerator monomials use shifted relations from the
single cutoff table. Reduction applies
`W^k g ∂ᵢf̂ ≡ -W^(k-1) ∂ᵢg`, which requires no division by the pole order.
The Cartier calculation passes each column to `dense_reduce` with target
`:basis`. The strategy shares the shifted-derivative operation with
level-by-level AKR and uses the Dwork sign and Jacobian complements to
assemble the Cartier coordinates.

Columns express the images under `α = ψₚ ∘ F`, where `F` multiplies by the
splitting product and `ψₚ` divides the exponents of surviving monomials by
`p`. In this convention, `det(1 - Tα) = P(pT)` for the primitive
middle factor `P`. The projective trace includes all coordinate strata. The
alternating trace on the positive-exponent complex gives
`Tr(α^r) = (-1)^N q(#X(F_q) - Σᵢ₌₀ᴺ⁻² q^i)` for `q = p^r`. To see the
sign, let `S_I` be the exponential sum of `wf` over the stratum where
exactly the coordinates in `I` are nonzero and `w ≠ 0`.
The trace on the closed face is `S_I/(q-1)^(|I|+1)`. Inclusion–exclusion
for the required positive exponents and the factors `(-q)^j` in
homological degree `j` give each face the multiplier
`(-1)^(N-|I|)(1-q)^|I|`. The sum over all faces becomes `(-1)^N/(q-1)`
times the exponential sum over all `x ∈ F_q^N` and `w ≠ 0`. Summing first
over `w` gives `q(1+(q-1)#X(F_q)) - q^N`.
The sign cancels the middle-cohomology sign `(-1)^(N-2)` in the projective
point count. The Jacobian smoothness check concerns the full hypersurface,
and coordinate sections may be singular.
See [Sperber–Voight, §5](https://jvoight.github.io/articles/sparse-dwork-073025.pdf)
and the four-variable derivation in the
[dense Dwork prototype](https://github.com/Ahuchala/DeRham.jl/blob/61d0ecc64fc03dfe80b71734ab7452513c973c9f/docs/src/experimental/dense_dwork.md).

## Splitting and precision

Over the prime field, the Teichmüller coefficients satisfy `a^p = a`.
Grouping the two exponentials in the splitting product and pulling the
second through Cartier gives the coefficient at output pole `K`

```math
\sum_{k+b=K,\;pk\ge h}
\frac{(-p)^k(-1)^b}{(pk-h)!\,b!}\,
\hat f^b C_p(x^\mu \hat f^{pk-h}).
```

Some individual summands can have a negative valuation. The implementation
adds guard digits from the largest factorial denominator loss, accumulates
each complete output layer, and then divides out the guard power of `p`.
The same Teichmüller lift supplies the reduction relations at the working
modulus.

[Sperber–Voight (1.4)](https://jvoight.github.io/articles/sparse-dwork-073025.pdf)
bounds the valuation of an output coefficient at pole `K` from an input
pole `h` by

```math
L_p(K,h) = (pK-h)(p-1)/p^2 + (h-K)/(p-1).
```

For odd `p`, this lower bound increases with both `K` and `h`. The
coefficients are rational over the prime field lift, so their valuations
are integers. The default retains the last `K` with `L_p(K,1) ≤ M-1`
for working modulus `p^M`. Integral reduction preserves this truncation bound.

```@docs
DeRham.sperber_voight_frobenius_matrix
```
