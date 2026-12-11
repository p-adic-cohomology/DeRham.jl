# Double covers (experimental)

The double-cover frontend is experimental.
`DeRham.DoubleCover` and `DeRham.get_basis_of_cohomology` are public but not
exported.

Given a smooth double cover of projective space branched along a homogeneous
polynomial $F$ of even degree over a finite field of odd characteristic,
`DeRham.zeta_coefficients` computes the L-polynomial of the primitive,
anti-invariant middle cohomology. Its weight is the dimension $n$ of the base
projective space. The supported input has even branch degree, odd
characteristic, and a smooth branch polynomial over $\mathbb{F}_p$.

Over the prime field, automatic precision is available for smooth branch
degree $2w$ with $p\nmid 2w$ and $p > 2n + 1$. Choose an applicable
[Frobenius precision theorem](@ref "Frobenius precision theorems") with
`precision_theorem`. With `precision_theorem = :auto`, supplying both
`series_precision` and `algorithm_precision` uses an uncertified explicit
plan. Supply this pair for an automatic request outside its domain.
`relative_precision` is optional and defaults to the Weil-bound formula.
A supplied relative precision raises the theorem's request wherever it
exceeds the Weil requirement.

The depth-first CPU algorithm is used by default. The VarByVar algorithm is
also supported when
requested explicitly with `S=[n]`, where `n` is the dimension of the base
projective space. The `:pchunk` algorithm supports both CPU integer
representations. It uses big integers when the working residue-ring modulus
is at least `2^64` or when `always_use_bigints=true`. All three algorithms
require CPU execution and use the built-in reduction context.

`relative_precision` accepts an integer for all pole orders or a vector with
one entry for each pole order from $1$ through $n+1$ in ascending order,
including empty Hodge pieces. The automatic plan requires nonnegative integers.
`series_precision` accepts an integer for all pole orders or a vector with one
entry per pole order in ascending order.
`algorithm_precision` is a single integer.

This frontend supports `DeRham.zeta_coefficients`,
`DeRham.zeta_coefficients_with_precision`, `DeRham.frobenius_matrix_with_precision`,
`DeRham.get_basis_of_cohomology`, and the precision-information functions.

## Automatic precision for double covers

Use the bound $e_{n+1}(m)$ from [Automatic precision estimates](@ref), with
weighted ambient space $\mathbb{P}(1,\dots,1,w)$ and defining equation
$t=y^2-F$. On a chart with a weight-one coordinate fixed at $1$, residue sends
$g\Omega_w/t^m$ to
$\frac12\binom{-1/2}{m-1}g\Omega/y^{2m-1}$ up to orientation sign.
With the frontend prescale $c_m=(2m-3)!!/2^{m-1}$ and $c_1=1$, this scalar
is $\pm c_m/(2(m-1)!)$. At basis poles $1,\dots,n+1$ these factors are units
under the prime restriction above.

For a column of basis pole $h$, expansion index $j\ge0$ has source pole
$m=p(h+j-1)+(p+1)/2$. The half-integral binomial coefficients are $p$-integral
because their upper arguments belong to $\mathbb{Z}_p$. Converting the raw
term at $y^{2m-1}$ to the Batyrev–Cox coordinates adds the loss

```math
\eta_p(m)=v_p(c_m)-v_p((m-1)!)=v_p\!\binom{2m-2}{m-1}.
```

For relative precision $r_h$ the omitted terms satisfy
$h+j-1-e_{n+1}(m)-\eta_p(m)\ge r_h$. If $u=h+j-1$, then
$m-1=pu+(p-1)/2$. Doubling its lowest digit makes no carry, so
$\eta_p(m)=v_p\binom{2u}{u}$, at most the number of base-$p$ digits of $u$.
Adding this to the envelope for $e_{n+1}(m)$ bounds the whole tail by the
same digit-interval argument.

With $m_*$ the last retained source pole, undoing the terminal prescale and
restoring $p^n$ leaves $M+n-v_p(c_{m_*})$ absolute digits. The working
modulus is chosen to give at least $r_h+n-h+1$ digits in each occupied column
and to leave a positive absolute precision for its residue ring.
The guaranteed absolute precision of a returned column is the minimum of the
series-tail bound in absolute digits and the arithmetic bound from the working
modulus. The returned matrix stores all columns in the ring with the largest
column modulus.

## A hyperelliptic example

The quartic branch polynomial below defines a smooth genus-one double cover over
$\mathbb{F}_3$. The coefficient vector is in descending order.

```jldoctest double_cover_curve
julia> using DeRham, Oscar

julia> R, (x, z) = Oscar.polynomial_ring(Oscar.GF(3), [:x, :z]);

julia> F = x^4 + z^4;

julia> DeRham.zeta_coefficients(
           DeRham.DoubleCover(F);
           algorithm = :depthfirst,
           series_precision = 2,
           algorithm_precision = 5,
       )
3-element Vector{ZZRingElem}:
 3
 0
 1
```

## Frontend and computation docstrings

```@docs
DeRham.DoubleCover
DeRham.zeta_coefficients(::DeRham.ZetaFrontend)
DeRham.get_basis_of_cohomology(::DeRham.ZetaFrontend)
```
