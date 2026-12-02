# Zeta function

Let $X$ be a smooth projective hypersurface of dimension $m$ over $\mathbb{F}_q$. Its
zeta function records the point counts over finite extensions of $\mathbb{F}_q$:

```math
Z(X,T) = \exp\left(\sum_{k\geq 1} \#X(\mathbb{F}_{q^k})\frac{T^k}{k}\right).
```

## Projective hypersurfaces

For a projective hypersurface,
the middle-cohomology L-polynomial $P_m(T)$ is the only interesting factor.
This factor is computed by
`zeta_coefficients`. With the convention used here,

```math
Z(X,T) = \frac{P_m(T)^{(-1)^{m+1}}}{\prod_{i=0}^{m}(1-q^iT)}.
```

Coefficient vectors are written in descending powers of $T$; the last entry
of the raw vector is the constant coefficient `1`. For example, the output
`[7, 1, 1]` corresponds to the polynomial
```math
7T^2 + T + 1.
```
For the methods below which take as input a homogeneous polynomial $f$, a
nonsmooth hypersurface currently produces `false`.

## API

The relative precision passed to `DeRham.zeta_coefficients_with_precision` is
the requested relative precision of the Frobenius matrix. With a proven
algorithm, the intermediate matrix, or the returned matrix when
`givefrobmat=true`, meets at least that precision on each Hodge-filtered piece.
The computation may use greater precision to recover the zeta coefficients.
See [Dense reduction handoff](@ref) for the precision status of the
experimental options.

```@docs
DeRham.zeta_coefficients
DeRham.zeta_coefficients_with_precision
DeRham.zeta_function
DeRham.L_polynomial
DeRham.point_counts
```

## Shorter projective Frobenius expansions

For a smooth degree-$d$ hypersurface in projective $n$-space, the occupied
primitive poles run from $a=\lceil(n+1)/d\rceil$ to $b=n+1-a$, by the
Jacobian Hilbert series. Put $s=n-b$. When $s>0$ and
$p>2n+\max_m r_m$, the projective precision planner uses
$N_m=\max(1,r_m+n-m-s)$ terms at each occupied pole. Here $r_m$ is
relative precision, so the required absolute precision is $r_m+n-m$.
The automatic route respects existing default table floors.

**Tail estimate.** Let $f(k)$ denote the pole loss into the integral
logarithmic lattice $H$ in [Abbott–Kedlaya–Roe, §3.4](https://arxiv.org/abs/math/0601508).
In this range $p>n$ and $p$ is prime to $d$ on the eligible shapes,
so the projective Jacobian basis spans $H$. Write $F$ for the complement
pullback divided by $p$. Start with $F(H)\subset H$. Given
$F(H)\subset p^cH$, Proposition 3.4.9, with the extra $c$ digits in
its pullback branch, gives for $k\le p$
``f(pk)\le\max(n-1-c,\sup_{l\ge1}(f(p(k+l))-l))``
because $f(k)=0$ there and binomial valuations are nonnegative.
For every $k\ge1$ this implies
``f(pk)\le\max(n-1-c,k-p+2n).``
Indeed, for $k\ge p$ Proposition 3.4.6 gives $f(pk)\le n\log_p(pk)
\le 2n+k-p$: the logarithmic bound has derivative at most one there.
For $k<p$ descend from $p$ using the displayed recurrence.

The term of index $j$ in the binomial expansion of the pole-$m$ column
has order at least $n-1+j-f(p(m+j))$, hence at least
$\min(c+j,p-n-m-1)$. The $j=0$ term also has order at least $n-m$
by Corollary 3.4.7 applied to $(pm-1)!$. For $c<s$, combining this first
term with the bound on every $j\ge1$ gives $F(H)\subset p^{c+1}H$.
Thus $c=s$ by induction. Every $j\ge N_m$ now meets the absolute target.

Finally the finite computation has denominator $(p(m+N_m-1)-1)!$ and
prefactor $p^{n-1}$. Its denominator valuation is $m+N_m-2$ in this prime
range. Working modulo $p^M$ with $M=\max(1,\max_{a\le m\le b}(r_m+N_m-1))$
therefore supplies the required column precision after final scaling.
