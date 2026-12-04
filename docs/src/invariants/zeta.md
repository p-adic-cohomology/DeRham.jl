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

## Automatic precision estimates

For a smooth degree-$D$ hypersurface in $\mathbb{P}^n$ over $\mathbb{F}_p$ with
$D>1$ and $p\nmid D$, the selector uses the reviewed pole-denominator bound.
In ambient dimension $a$, a form with integral numerator at defining-equation
pole $m\ge1$ loses at most

```math
e_a(m)=\sum_{k\ge 1}\min\left(a-1,\left\lfloor\frac{m-1}{p^k}\right\rfloor\right)
```

base-$p$ digits on reduction to pole $a$. The cap counts the at most $a-1$
distinct denominators that contribute to the residue. Here $a=n$. The change
to the monomial Jacobian basis adds $c=v_p((n-1)!)$ to the loss bound. For
$p\ge n$, including $p=n$, the factors $1,\dots,n-1$ are units and $c=0$.
Outside the degree and field hypotheses, the established projective estimates
apply.
[Reviewed pole-denominator proof](https://github.com/p-adic-cohomology/DeRham.jl/blob/f6fcd7614186482321e40baa8affaaab79d510bb/docs/reviews/double-cover-pole-denominators.md)

In a column of basis pole $h$, expansion index $j\ge 0$ has source pole
$m=p(h+j)$. The Frobenius defect supplies $j$ powers of $p$ in addition to the
common factor $p^{n-1}$. For relative precision $r_h$ the required absolute
precision is $r_h+n-h$, so an omitted index must satisfy
$h+j-1-e_n(m)\ge r_h+c$. The selector checks all potentially failing indices.
In the tail, writing $t=h+j-1$ gives a loss bound of $(n-1)$ times the number
of base-$p$ digits of $t$. On each interval of fixed digit count the resulting
precision lower bound increases. Beyond $t\ge n-1$ the interval minima are
nondecreasing as well. Automatic zeta calculations also honor the tabulated
minimum series lengths where available.

The working modulus is $p^M$. The reduction pipeline prescales each column by
$(m_*-1)!$, where $m_*$ is the final retained source pole for that column.
Undoing this prescale and restoring $p^{n-1}$ leaves
$M+n-1-v_p((m_*-1)!)$ absolute digits. The selector chooses $M$ to meet each
occupied column's requested precision and to leave at least one absolute
digit in each residue ring.
With a proven reduction, the absolute precision guaranteed for a returned
column is the minimum of the series-tail bound and the arithmetic bound from
the working modulus. The returned matrix stores all columns in the ring with
the largest column modulus. See [Dense reduction handoff](@ref) for the
uncertified precision of AKR presets and dense handoffs.

## API

The relative precision passed to `DeRham.zeta_coefficients_with_precision` is
the requested relative precision of the Frobenius matrix. With a proven
algorithm, the intermediate matrix, or the returned matrix when
`givefrobmat=true`, meets at least that precision on each Hodge-filtered piece.
The computation may use greater precision to recover the zeta coefficients.

```@docs
DeRham.zeta_coefficients
DeRham.zeta_coefficients_with_precision
DeRham.zeta_function
DeRham.L_polynomial
DeRham.point_counts
```
