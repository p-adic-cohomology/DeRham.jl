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
For the methods below, the model search can return `false` when it cannot
find a smooth equation. An explicit `:nondegenerate` request raises
`ArgumentError` when the search cannot find an eligible model.

## Controlled reduction methods

Use `controlled_reduction_method` with `zeta_coefficients`,
`zeta_coefficients_with_precision`, and `frobenius_matrix_with_precision`.
The polynomial overloads of `L_polynomial` and `zeta_function` forward it.
Choose the pole reduction policy separately with `algorithm`.

- `:auto` prefers `:nondegenerate` on a compatible nondegenerate equation.
  With the default or DepthFirst policy, it chooses `:Ssmooth` for plane curves
  of degree $d \geq 7$ with all degree-$d$ monomials present and characteristic
  at most eleven. With `changef=true`, the same policies choose `:Ssmooth` for
  quartic surfaces of characteristic at most seven whose equations have at
  least 27 terms or require a change of coordinates for nondegenerate reduction.
  With `changef=true`, the frontend can try changes of coordinates to find
  a nondegenerate model and computes the cohomology basis of the chosen
  equation. With `changef=false`, a degenerate equation uses `:Ssmooth`
  in its original coordinates.
- `:Ssmooth` uses Costa's Proposition 1.15 with the selected `S`.
  This includes the [empty-selection dense handoff](@ref "Empty-selection dense handoff")
  for explicit `S=[]`.
- `:nondegenerate` uses Proposition 1.18, with $d^n$ chain coordinates for
  degree $d$ in ambient dimension $n$. It supports CPU DepthFirst, VarByVar,
  PChunk, and SupportCone over prime fields, using the certified working
  precision below. An explicit request requires an eligible model and
  options. [Costa's thesis, §1.4](https://edgarcosta.org/assets/articles/EdgarCosta-PhDthesis.pdf#page=23)

The default sentinel `S=[-1]` allows automatic nondegenerate selection.
A non-default `S`, GPU execution, threads, a square-root recurrence,
an AKR preset, a precomputed context, or an explicit dense handoff selects
`:Ssmooth` under `:auto`. Double covers use `:Ssmooth`.

## Frobenius precision theorems

Use `precision_theorem` to select the bound for the Frobenius series lengths
and working precision. The keyword is available on `zeta_coefficients`,
`zeta_coefficients_with_precision`, `frobenius_matrix_with_precision`, and
the precision-information functions. The polynomial overloads of
`L_polynomial` and `zeta_function` forward it.

- `AKRPrecision()` applies to smooth projective hypersurfaces over a prime
  field. It uses the certified series selector with the original AKR
  lattice bound and skips the tabulated minimum series lengths.
  [Abbott–Kedlaya–Roe, Theorem 3.4.6](https://arxiv.org/abs/math/0601508)
- `AKRToricPrecision()` applies to nondegenerate projective hypersurfaces
  and to smooth double covers in odd characteristic $p > 2n+1$, where
  $n$ is the base dimension. Both cases require a prime field, a defining
  degree prime to $p$, and $p \ge 2(w+1)+\max_m r_m$, where $w$ is the weight
  and $r_m$ is the requested relative precision at pole order $m$.
  [Costa–Harvey–Kedlaya](https://arxiv.org/abs/1806.00368),
  [`N_vector.cpp`](https://github.com/edgarcosta/ToricControlledReduction/blob/74cda9e8148cd8e9a3928fc15a558c9a70b67cc1/hypersurface/N_vector.cpp),
  [`working_precision.cpp`](https://github.com/edgarcosta/ToricControlledReduction/blob/74cda9e8148cd8e9a3928fc15a558c9a70b67cc1/hypersurface/working_precision.cpp)
- `CostaPrecision()` applies over a prime field to projective hypersurfaces
  of degree greater than one and double covers with positive base dimension
  $n$ and $p > 2n+1$. The defining degree must be prime to $p$.
  It uses the pole-denominator bound and honors the tabulated minimum lengths
  on projective paths that use them.
  [Automatic precision estimates](@ref)

`:auto` chooses `CostaPrecision()` when its hypotheses hold. For other
projective inputs, it uses the AKR estimate with any available table floors.
Double covers outside the automatic domain can use an applicable theorem
or the [experimental explicit precision inputs](@ref "Cyclic covers (experimental)").

An explicit theorem raises `ArgumentError` if a hypothesis fails.
It also raises `ArgumentError` when combined with `series_precision`,
`algorithm_precision`, or `precision_info`. A `relative_precision` request
on a double-cover zeta computation sets a lower bound on the automatic
relative precisions passed to the chosen theorem. Positive `verbose` prints
the theorem used.

```julia
f = DeRham.fermat_hypersurface(3, 3, 7)
zeta_coefficients(f; precision_theorem = AKRPrecision())
```

```@docs
DeRham.PrecisionTheorem
DeRham.AKRPrecision
DeRham.AKRToricPrecision
DeRham.CostaPrecision
DeRham.applies
DeRham.calculate_precision_information
DeRham.precision_information
```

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
