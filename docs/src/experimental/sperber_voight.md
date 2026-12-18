# Sperber–Voight Frobenius

`DeRham.sperber_voight_frobenius_matrix` computes the projective Dwork–Cartier
operator for smooth hypersurfaces over odd prime fields with `p ∤ d` and
`d ≥ 2`. Both Cartier methods accept arbitrary monomial support.
`cartier_method = :residue_classes` enumerates the solutions of a congruence
on the support exponents. `cartier_method = :grouped` expands ordinary powers
of the defining polynomial. The default `:auto` uses residue enumeration
when the support matrix has at most one free residue index, giving at most
`p` classes per basis vector, and uses grouped powers for denser supports.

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

### Residue classes

Let `a_j x^u_j` be the monomials of the Teichmüller lift and let `S` have
columns `u_j`. Write `c_e = [t^e] exp(t + t^p/p)`. A splitting term on input
`W^h x^μ` survives Cartier if `S e + μ ≡ 0 (mod p)`. Because the support is
homogeneous and `p ∤ d`, this congruence also gives `sum(e) + h ≡ 0 (mod p)`.
A compatible right-hand side has `p^(s - rank(S mod p))` residue classes
for a support of size `s`. For each representative `r` with entries in
`0:p-1`, enumerate `e = r + p*q` with nonnegative `q` up to the last
retained pole. The resulting pole is `K = k₀ + sum(q)`, where
`k₀ = (h + sum(r)) ÷ p`, and the ordinary numerator exponent is
`(S e + μ)/p - 1` coordinatewise. The coefficient is

```math
(-1)^K p^{k_0} \prod_j a_j^{e_j} \bigl(p^{q_j}c_{e_j}\bigr).
```

The free splitting indices are shared across basis vectors. Their partial
products with the same index sum `u` and exponent sum are combined before
solving for the pivot residues. This is possible because those sums determine
the contribution to both congruences. A partial product at index sum `u` is
normalized by `p^floor(u/p)`. Multiplying two partial products supplies an
extra factor of `p` when their index residues carry. The pivot congruence
then fixes the remaining residues, and only their nonnegative lifts up to
the retained pole contribute.

The splitting bound gives `v_p(c_e) + e/p ≥ 0`. Since the valuation is
integral and `0 ≤ e/p - floor(e/p) < 1`, each `p^floor(e/p) c_e` is
integral. To compute these values, set `v_e = v_p(e!)` and use
`e c_e = c_(e-1) + c_(e-p)` with out-of-range terms set to zero.
The recurrence for `p^v_e c_e` uses only powers of `p` and inverses of
units. Legendre's formula gives `v_e - floor(e/p) = v_p(floor(e/p)!)`.
For maximum splitting index `E`, computing the recurrence modulo
`p^(M + v_p(floor(E/p)!))` allows this last power to be divided out exactly
while retaining `M` digits. Thus the residue calculation uses the
Teichmüller coefficients at the same working modulus as reduction.

### Grouped powers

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

### Output-pole cutoff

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

## Experimental powered inputs

Select `cartier_method = :powered_faces` explicitly. This option covers plane
quartics, quartic K3s and cubic fourfolds at primes from 7 to 101, with 3 to 5
working digits on 64-bit systems. It requires smooth coordinate sections
(including nonzero pure powers), the automatic cutoff and a bounded polynomial
power. A failed guard raises `ArgumentError`. Retry the default method when
appropriate. The default selection is unchanged.

Here “smooth coordinate sections” means that the partial derivatives of the
restriction to every nonempty set of coordinate variables have no common
nonzero zero over the algebraic closure. Smoothness of the full hypersurface
alone does not ensure this condition. For example,
`x^4 + y^4 + z^4 + 2x^2y^2 + x^3z` is smooth over `F_7`, but its `z = 0`
section is `(x^2 + y^2)^2`; the powered method refuses it.

For a positive basis exponent μ of pole h the input is replaced by pμ.
After removing the positive shift once, its ordinary numerator is x^(pμ−1).
The powered basis matrix T is reduced one variable at a time with the
remaining monomial shift included in every derivative. The corresponding
Cartier column is the reduction of x^(μ−1) times the common scalar series
times (−p)^h. With s the minimum pole and M the requested digits, only
layers 0 through M−s−1 are needed. Artin–Hasse integrality gives valuation
at least k below k=p and at least p−2 thereafter. Every stripped factorial
in these layers is inverted as a unit. The result A satisfies A T = B, where
B contains the Cartier columns. Both the unit determinant of T and the
residual are checked. This is a matrix computation with the same normalization
as above. It does not certify exact polynomial recovery.

A dense plane quartic example is:

```julia
using DeRham, Oscar
R, (x, y, z) = polynomial_ring(GF(7), ["x", "y", "z"])
f = sum(x^i * y^j * z^(4-i-j) for i in 0:4 for j in 0:(4-i))
result = DeRham.sperber_voight_frobenius_matrix(
    f; algorithm_precision = 5, cartier_method = :powered_faces
)
result.matrix, result.basis
```
