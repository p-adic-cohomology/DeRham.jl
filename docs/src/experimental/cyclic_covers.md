# Cyclic covers (experimental)

The experimental frontend `DeRham.CyclicCover(f, r)` computes the L-polynomial
of the primitive middle cohomology of $y^r=f(x_0,\ldots,x_n)$, combining all
nontrivial characters. If $f$ is homogeneous of degree $d$ with $r\mid d$,
then $y$ has weight $w=d/r$ and the cover lies in
$\mathbb{P}(1,\ldots,1,w)$. The cohomology has weight $n$.

For $r>2$ the frontend requires a smooth branch hypersurface over
$\mathbb{F}_p$, with $p\nmid rd$ and $p>r(n+1)-1$. Choose an applicable
[Frobenius precision theorem](@ref "Frobenius precision theorems") with
`precision_theorem`. The default `:auto` uses `CostaPrecision()` in its
domain. Supplying both `series_precision` and `algorithm_precision` with
`:auto` selects an uncertified plan.
`relative_precision` is optional and defaults to the Weil-bound formula.
A supplied relative precision raises the theorem's request wherever it
exceeds the Weil requirement.

For character $j\in\{1,\ldots,r-1\}$ and pole order $h$, the basis is the
degree $d(h-1)+jw-(n+1)$ piece of the Jacobian ring of $f$. The Frobenius
matrix is ordered by character and then by ascending pole order. Frobenius
sends character $j$ to $pj\bmod r$. The corresponding basis entries have
the form `[monomial, pole_order, character]` when $r>2$.

The depth-first CPU algorithm is used by default. The VarByVar algorithm is
also supported when
requested explicitly with `S=[n]`, where `n` is the dimension of the base
projective space. The `:pchunk` algorithm supports both CPU integer
representations. It uses big integers when the working residue-ring modulus
is at least `2^64` or when `always_use_bigints=true`. All three algorithms
require CPU execution and use the built-in reduction context.
For covers of degree greater than two, select at least one variable in `S`.
The final controlled reduction step requires a direction of degree `d`,
while an empty selection leaves only `d-1` available exponents.

`relative_precision` accepts an integer for all pole orders or a vector with
one entry for each pole order from $1$ through $n+1$ in ascending order,
including empty Hodge pieces. The automatic plan requires nonnegative integers.
`series_precision` accepts an integer for all pole orders or a vector with one
entry per pole order in ascending order. Each entry applies to every
character at that pole order.
`algorithm_precision` is a single integer.

This frontend supports `DeRham.zeta_coefficients`,
`DeRham.zeta_coefficients_with_precision`, `DeRham.frobenius_matrix_with_precision`,
`DeRham.get_basis_of_cohomology`, and the precision-information functions.

## Automatic precision for cyclic covers

Use the bound $e_{n+1}(m)$ from [Automatic precision estimates](@ref), with
weighted ambient space $\mathbb{P}(1,\dots,1,w)$ and defining equation
$t=y^r-f$. On a chart with a weight-one coordinate fixed at $1$, residue
sends $g y^{r-j-1}\Omega_w/t^m$ to
$\frac1r\binom{-j/r}{m-1}g\Omega/y^{r(m-1)+j}$ up to orientation sign.
The frontend prescale is $c_{m,j}=\prod_{v=0}^{m-2}(rv+j)/r$ with
$c_{1,j}=1$. The basis conversion factor has valuation zero for
$1\le m\le n+1$ under the prime restriction above.

For a source column of character $j$ and pole order $h$, write
$pj=rb+j'$ with $1\le j'<r$. Index $i\ge0$ in the Frobenius series has
$u=h+i-1$ and lands at character $j'$ and pole $m$ with $m-1=pu+b$.
The generalized binomial coefficients are $p$-integral since their upper
arguments belong to $\mathbb{Z}_p$. Converting the raw term to Batyrev–Cox
coordinates adds the loss

```math
\eta_{p,j'}(m)=v_p(c_{m,j'})-v_p((m-1)!).
```

The factors $rv+j'$ divisible by $p$ for $0\le v<pu+b$ occur exactly at
$v=b+pz$ with $0\le z<u$. Dividing those factors by $p$ gives $rz+j$.
The multiples of $p$ in $(pu+b)!$ contribute $p^u u!$. Therefore
$\eta_{p,j'}(m)=v_p(c_{u+1,j})-v_p(u!)$. At each power $p^\ell$ the
progression $rz+j$ contains one divisible term per complete block of length
$p^\ell$. The partial block contributes at most one additional term.
If $u>0$ has $a$ base-$p$ digits, then $r(u-1)+j<p^{a+1}$, so only the
first $a$ powers can contribute. This is the same digit bound as for double
covers. When $r=2$, $\eta_{p,j'}(m)=v_p\binom{2u}{u}$.

For relative precision $r_h$, the Costa selector bounds the omitted terms
using $u-e_{n+1}(m)-\eta_{p,j'}(m)$. It takes the longest required series over
the occupied characters at each pole. For the toric selector, the valuation
of $\binom{-(r(h-1)+j)/r}{i}$ is $v_p(c_{u+1,j})-v_p(i!)$. This is at
least $\eta_{p,j'}(m)$, so the binomial factor covers the conversion loss
and the toric series lengths apply unchanged.

With $m_*$ the last retained pole, undoing the terminal prescale and
restoring $p^n$ leaves $M+n-v_p(c_{m_*,j'})$ absolute digits. The working
modulus is chosen to give at least $r_h+n-h+1$ digits in each occupied column
and to leave a positive absolute precision for its residue ring.
The guaranteed absolute precision of a returned column is the minimum of the
series-tail bound in absolute digits and the arithmetic bound from the working
modulus. The returned matrix stores all columns in the ring with the largest
column modulus.

## Double covers

`DeRham.DoubleCover(f)` is the degree-two frontend. Its primitive middle
cohomology is the anti-invariant piece, and its basis entries remain
`[monomial, pole_order]` pairs. A smooth double cover in odd characteristic
can use explicit precisions at small primes. Automatic precision over the
prime field requires $p\nmid d$ and $p>2n+1$.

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
DeRham.CyclicCover
DeRham.DoubleCover
DeRham.zeta_coefficients(::DeRham.ZetaFrontend)
DeRham.get_basis_of_cohomology(::DeRham.ZetaFrontend)
```
