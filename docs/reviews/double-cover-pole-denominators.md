## Result record

- **assignment** — dr-btg9j.1, adapt Costa's pole-denominator argument to the Batyrev–Cox presentation of a double cover.
- **result_status** — Proved on the domain stated below.
- **epistemic_status** — Algebraic proof in ordinary mathematical prose. The numerical checks are separate, and independent review is pending.
- **assumptions** — An unramified Witt DVR, a smooth lifted divisor, unit ambient weights and unit defining degree. The coordinate bound with exponent $e_a$ uses $p\ge a$. The double cover uses $p\nmid 2w$ for branch degree $2w$.
- **dependencies** — Costa's pinned Appendix A, Batyrev–Cox arXiv:alg-geom/9306011v1, and the DeRham.jl sources and beads listed below.
- **checks_performed** — Source and checksum verification, first and terminal pole checks, integer valuation counts, Jacobian dimensions, and an exact Fermat reduction.
- **findings** — In ambient dimension $a$, scaling an integral form of defining-equation pole at most $m$ by $p^{e_a(m)}$ puts its class in the Batyrev–Cox coordinate lattice. For a double cover of $\mathbf P^n$ use $a=n+1$. Residue identifies this lattice with the generic image of the integral anti-invariant de Rham lattice.
- **open_obligations** — No proof obligation remains within the stated domain. Independent review is already queued. JJ owns the separate comparison with the DeRham.jl frontend basis.

## Statement and conventions

Let $p$ be prime, $k=\mathbf F_q$ of characteristic $p$, $R=W(k)$ and $K=R[1/p]$, with $v_p(p)=1$. In this report $a$ is the dimension of the **ambient** weighted projective space, $a\ge1$. Let $S=R[z_0,\ldots,z_a]$ with weights $w_i$ all equal to one or of the form $(1,\ldots,1,w)$ with $a\ge2$. Put $\sigma=\sum_i w_i$ and use
$$
\mathcal P=[(\mathbb A_R^{a+1}\setminus\{0\})/\mathbf G_m],
\qquad E=\sum_i w_i z_i\partial_{z_i},
\qquad V=dz_0\wedge\cdots\wedge dz_a,
\qquad \Omega_w=\iota_E V .
$$
The action in this quotient has weights $w_i$. We use the smooth weighted projective stack as an integral model for the quotient differential forms. Assume $p\nmid w_i$ for all $i$. Let $f\in S_D$ have degree $D>\max_i w_i$, with each $w_i\mid D$ and $p\nmid D$. Suppose that $\mathcal Y=(f=0)$ is a smooth relative effective Cartier divisor in $\mathcal P$, and let $\mathcal U=\mathcal P\setminus\mathcal Y$. These hypotheses cover ordinary projective space and the double covers specified below.

For an integer $m\ge1$, write $L_m$ for the image in $H^a_{\mathrm{dR}}(\mathcal U_K/K)$ of
$$
\Gamma(\mathcal P,\Omega_{\mathcal P/R}^a(m\mathcal Y))
   =\{g\Omega_w/f^m:g\in S_{mD-\sigma}\}.
$$
We set $S_t=0$ for $t<0$. The equality of forms follows from the determinant of the weighted Euler sequence below, or by pulling back to the slices $z_i=1$. The parameter $m$ counts poles along the divisor $f=0$. Multiplying the numerator by $f$ places a form of pole at most $m$ in the section space at $m+1$. The finite $R$-module $L_m$ is a lattice in its $K$-span, which can be a proper subspace for $m<a$.

Put $J=(\partial_{z_0}f,\ldots,\partial_{z_a}f)$, and for $1\le h\le a$ choose monomials $B_h\subset S_{hD-\sigma}$ whose reductions give a $k$-basis of $(S/(p,J))_{hD-\sigma}$. The classes $[g\Omega_w/f^h]$ for $g\in B_h$ and $1\le h\le a$ form a $K$-basis, as proved below. Their $R$-span is $\Lambda_{\mathrm{BC}}$. An overall orientation sign in $\Omega_w$ leaves this lattice unchanged.

Define the nonnegative integer exponent
$$
e_a(m)=\sum_{j\ge1}\min\left(a-1,\left\lfloor\frac{m-1}{p^j}\right\rfloor\right).
$$
For **every** $m\ge1$ we have
$$
p^{e_a(m)}L_m\subseteq L_a,\qquad
p^{e_a(m)+v_p((a-1)!)}L_m\subseteq\Lambda_{\mathrm{BC}}.
$$
If $p\ge a$, then $L_a=\Lambda_{\mathrm{BC}}$ and the coordinate estimate uses exactly $e_a(m)$, without a lattice correction. The result is an upper bound on loss in digits to base $p$. For example, a coefficient in $p^bR$ times any such integral input contributes a vector in $p^{b-e_a(m)}\Lambda_{\mathrm{BC}}$ when $p\ge a$, with negative exponents interpreted in $K$.

## Integral pole reduction

### Weighted charts and the local integration

On $z_i\ne0$ the quotient is the slice $z_i=1$ modulo $\mu_{w_i}$. An intersection of standard charts is given on this slice by inverting the corresponding remaining coordinates. The slice cover is étale on the stack since $w_i\in R^\times$. Sections of relative forms on the intersection are the invariant sections on this affine slice. Invariants are exact, since a module with the diagonalizable action splits into character degrees and invariants are its degree-zero part. The invariant projection commutes with $d$ and preserves poles along the invariant equation $t=f/z_i^{D/w_i}$. These charts and their intersections are acyclic for quasi-coherent sheaves by the affine slice and exact invariants. They can therefore be used for the Čech complexes below.

Work on one such slice with ring $A$ and write $B=A/(t)$. If the intersection misses the divisor there is nothing to reduce. Otherwise $t$ is regular and $B$ is smooth over $R$. Formal smoothness lifts $B$ successively to $A/(t^j)$ along the square-zero transition kernels. The lift identifies the $t$-adic completion with $B[[t]]$ by expansion in powers of $t$, using $(t^j)/(t^{j+1})\cong B$ at each step. Completed relative forms accordingly decompose into tangential forms and forms with $dt$.

For a form $\alpha$ of finite pole whose differential is logarithmic over $K$, the terms of negative $t$-weight have the shape
$$
t^{-r}\bigl(A_r+(dt/t)\wedge B_r\bigr),\qquad r>0.
$$
The coefficient of $t^{-r}dt/t$ in $d\alpha$ is $-r A_r-d_B B_r$. It vanishes, so that the displayed term is $d(-t^{-r}B_r/r)$. For an input written as a sum of integral numerators divided by scalars, compute these $B_r$ separately on the numerators, using the same splitting. Only the sum is required to have logarithmic differential. A numerator with ordinary pole at most $s$ gives $B_r$ only for $1\le r<s$, since $dt/t$ already accounts for one pole. Each primitive thus appends the denominator $r$ and has ordinary pole at most $r$. Its principal part lifts algebraically on the slice because $t^{-r}\Omega^i_{A/R}/\Omega^i_{A/R}$ is killed by $t^r$ and agrees with its completion. Changing a lift adds a regular form, whose derivative is regular. The quotient of pole-bounded forms by logarithmic forms is killed by a power of $t$, so vanishing modulo logarithmic forms is detected by the completion. The residue after subtraction is the coefficient of $dt/t$ at $t$-weight zero of the original input. A principal-part derivative or a regular derivative has zero contribution there. This gives an integral residue contribution for each integral numerator, with only its original scalar denominator. Project the algebraic primitives to the invariants term by term. Since the input on the chart is invariant, the result is logarithmic with the same bounds, and the residue is the invariant projection of that residue on the slice.

### Čech integration and the residue bound

Use bidegree $(c,b)$ for intersection degree $c$ and form degree $b$, and total differential $T=\delta+(-1)^c d$. Start with the restrictions of $\omega=g\Omega_w/f^m$ in $(0,a)$. They are closed. After processing the lower intersection degrees, the cocycle identity gives a logarithmic differential for the incoming $c$-component. Subtract the total boundary of its local primitive with sign $(-1)^c$. This leaves a logarithmic $c$-component and creates the signed restrictions of the primitives in degree $c+1$. Each incoming summand in degree $c>0$ consequently has denominator $r_1\cdots r_c$ and ordinary pole at most $r_c$, where
$$
m>r_1>\cdots>r_c\ge1 .
$$
Changing an equation of the divisor multiplies it by a unit on an overlap and preserves the ordinary pole bound. The incoming component at $c=a$ is a function. If its derivative is logarithmic, its negative Laurent coefficients vanish because the normal derivative multiplies each by a nonzero integer over $K$. This gives a logarithmic total cocycle $\rho$ representing $[\omega]$ on the generic complement.

With residue defined by $(dt/t)\wedge\beta\mapsto\beta|_{\mathcal Y}$, the terminal function has zero residue. At $c\le a-1$ the residue uses only the incoming denominators. Among subsets of at most $a-1$ distinct integers in $[1,m-1]$, the largest possible sum of $p$-valuations is obtained by taking the $a-1$ largest valuations or all available values. At threshold $j$, the number selected with valuation at least $j$ is $\min(a-1,\lfloor(m-1)/p^j\rfloor)$. The sum of these thresholds is $e_a(m)$. It follows that $p^{e_a(m)}\operatorname{Res}\rho$ is integral on every intersection.

### Integral lifting and the ambient obstruction

For a smooth divisor the residue sequence of complexes has terms
$$
0\longrightarrow\Omega^\bullet_{\mathcal P/R}
\longrightarrow\Omega^\bullet_{\mathcal P/R}(\log\mathcal Y)
\xrightarrow{\operatorname{Res}}i_*\Omega_{\mathcal Y/R}^{\bullet-1}
\longrightarrow0 ,
$$
where $i$ is the inclusion and the right-hand complex has differential $-d$. On each slice, smoothness supplies the regular-plus-$dt/t$ description and ordinary differentials surject onto divisor differentials. Invariants preserve exactness on each stack chart. Choose an integral logarithmic cochain $\lambda_0$ lifting the scaled residue, with zero terminal function, by wedging lifts with $dt/t$ on the slices and projecting to invariants. Then $\lambda_{0,K}-p^{e_a(m)}\rho$ is a regular ambient cochain. Hence $T\lambda_0$ is regular over $K$. Over $R$ it has zero residue because the relative differential forms of the smooth divisor are $R$-flat. Thus $T\lambda_0$ is an integral ambient cocycle, and its ambient class vanishes after inverting $p$.

The weighted Euler sequence on $\mathcal P$ is
$$
0\longrightarrow\Omega_{\mathcal P/R}^1
\longrightarrow\bigoplus_i\mathcal O(-w_i)
\xrightarrow{(w_i z_i)}\mathcal O\longrightarrow0 .
$$
Indeed the map is contraction with the infinitesimal scaling vector field, surjective on each chart since $w_i$ is a unit. Its kernel is the horizontal cotangent bundle, as seen on the étale slices. The line-bundle Čech complex is graded Laurent monomials on the cone. For one monomial, the allowed intersections contain its set of negative exponents. An empty set contributes only $H^0$, a nonempty proper set gives an acyclic complex by the contraction inserting an index outside that set, and the full set contributes only in degree $a$. The full set has weighted degree at most $-\sigma$. In particular $\mathcal O(d)$ is acyclic in positive degrees for $d\ge0$, and $\mathcal O(-s)$ is acyclic in all degrees for $0<s<\sigma$.

Exterior Euler sequences now give $H^c(\mathcal P,\Omega^b)=R$ when $c=b$ and zero otherwise. Explicitly, for $1\le b\le a$ the middle term in the short exterior sequence from $\Omega^b$ to $\Omega^{b-1}$ is a direct sum of $\mathcal O(-\sum_{i\in I} w_i)$ with $|I|=b$. Each sum is strictly between $0$ and $\sigma$. The connecting maps thus identify the diagonal groups successively with $H^0(\mathcal O)=R$. A simultaneous $\delta$- and $d$-closed representative for the degree-two generator is
$$
h_{ij}=\frac1{w_j}d\log z_j-\frac1{w_i}d\log z_i .
$$
For the exterior sequences, take the local Euler splitting $e_i/(w_i z_i)$ and wedge it with a lift of the preceding cocycle. Its Čech boundary wedges that cocycle with the difference of the splittings. This gives the representative $h_{i_0i_1}\wedge\cdots\wedge h_{i_{b-1}i_b}$ for the $b$-fold connecting image, up to sign. The Hodge-to-de Rham spectral sequence supported on the diagonal has no differentials and has just one term per even total degree. Therefore $H_{\mathrm{dR}}^{2b}(\mathcal P/R)=Rh^b$ and the odd groups vanish. In particular $H_{\mathrm{dR}}^{a+1}(\mathcal P/R)$ is torsion-free, and localization of the chart complex commutes with cohomology. This kills the obstruction integrally, so subtract an integral ambient primitive from $\lambda_0$ to obtain a logarithmic cocycle $\lambda$.

On the generic complement the units $f/z_i^{D/w_i}$ give closed local forms $-D^{-1}d\log(f/z_i^{D/w_i})$ whose differences are $h_{ij}$. Thus $h$ restricts to zero. Since $a>0$, all of $H_{\mathrm{dR}}^a(\mathcal P_K/K)$ restricts to zero, whether $a$ is odd or even. The regular cocycle $\lambda_K-p^{e_a(m)}\rho$ therefore represents zero on $\mathcal U_K$. In particular $\lambda$ represents the scaled class there.

### A single global top form of pole at most $a$

The logarithmic complex maps to the complex $C^b=\Omega^b_{\mathcal P/R}(b\mathcal Y)$, since $d$ increases ordinary pole order by at most one. To see that each $C^b$ has vanishing higher cohomology, twist the exterior Euler resolution of $\Omega^b$ by $bD$. Its line bundles have nonnegative twists since $D\ge w_i$ for every $i$. Their global sections form the corresponding segment of the degree-$bD$ Koszul complex on $(w_i z_i)$. The variables with these unit factors are a regular sequence, and the only final Koszul quotient is $R$ in degree zero. Hence for $b>0$ this segment is exact after its leftmost term, which gives the asserted acyclicity. The case $b=0$ is $\mathcal O$.

In the $C^\bullet$ Čech complex the component of $\lambda$ in the largest positive intersection degree is $\delta$-closed, hence a $\delta$-boundary by this acyclicity. Subtract the corresponding total boundary and continue. What remains glues to an integral $\eta\in \Gamma(\mathcal P,\Omega^a(a\mathcal Y))$. Its class on $\mathcal U_K$ is $p^{e_a(m)}[\omega]$. There is also a global primitive for the difference there. Indeed $\mathcal U_K$ is the quotient of the affine slice $f=1$ by $\mu_D$, by normalizing $f$ to $1$ after choosing a $D$-th root locally. Invariants on this slice are exact, so the global de Rham complex computes the cohomology. This proves the bounded-representative assertion and shows that the image of any integral logarithmic class admits such a representative.

## Coordinates and comparison with Batyrev–Cox

### Integral Jacobian lifting

Over each of $k$ and $K$ the $f_i=\partial_{z_i}f$ have no common nonzero zero over an algebraic closure. The weighted Euler identity $\sum_i w_i z_i f_i=Df$ puts any such zero on the divisor. The pullback divisor on the punctured cone is smooth, since that cone maps to the stack by a smooth $\mathbf G_m$-torsor. The Jacobian criterion excludes the zero there. Hence the $f_i$ form a homogeneous system of parameters and a regular sequence in the polynomial ring over each field. The weighted Hilbert series in both cases is
$$
\prod_i\frac{1-u^{D-w_i}}{1-u^{w_i}},
$$
of top degree $(a+1)D-2\sigma$. This follows from the regular sequence by multiplication in each degree, and each ratio is a polynomial because $w_i\mid D$. In each relevant degree, Nakayama's lemma on the finite $R$-module $(S/J)_t$ shows that the chosen monomials span over $R$. The equal dimensions over $k$ and $K$ prove independence over $K$, and then over $R$.

For a polynomial vector field $G=\sum_i G_i\partial_{z_i}$ with $\deg G_i=\ell D-\sigma+w_i$, the identity of descended forms is
$$
d\left(\frac{\iota_E\iota_G V}{f^\ell}\right)
=\left(\frac{\ell\,G(f)}{f^{\ell+1}}
          -\frac{\operatorname{div}G}{f^\ell}\right)\Omega_w.
$$
The form $\iota_GV/f^\ell$ has weight zero, so Cartan's formula gives $d\iota_E=-\iota_E d$ on it. Applying $d$ before contraction gives the displayed terms and sign. The primitive descends because it is horizontal and invariant. Equivalently, its restrictions to the slices agree under the quotient transitions.

At a pole $h$ decompose the numerator into the chosen monomials and $\sum_i G_i f_i$ over $R$. At $h\ge2$ the latter numerator is represented at pole $h-1$ by $\operatorname{div}G/(h-1)$. At $h=1$, the numerator degree $D-\sigma$ is smaller than every $D-w_i$, so there is no Jacobian term. At poles $h>a$ the quotient piece is zero by the top degree above. This proves spanning over $K$ and, at $h\le a$, shows that at worst the denominators from the Jacobian step divide $(a-1)!$. If $p\ge a$, every such divisor is a unit. As the chosen representatives are themselves in $L_a$, we get $L_a=\Lambda_{\mathrm{BC}}$ in this range. Also $e_a(h)=0$ for $1\le h\le a$ in this range, so the construction of $\lambda$ puts each basis class in the image of integral log de Rham cohomology. Together with the single-top-form step this identifies the image of integral log de Rham cohomology with $\Lambda_{\mathrm{BC}}$.

### Independence over $K$ and the graded convention

Here is a direct characteristic-zero check of independence for these lifts. Any exact global top form on $\mathcal U_K$ has a global primitive $\psi$ by the affine slice description. Pull it to the cone $f\ne0$. The pullback has weight zero and is horizontal. With $\nu=df/(Df)$ one has $\iota_E\nu=1$, so $\psi=\iota_E(\nu\wedge\psi)$. Clearing powers of $f$ gives the displayed primitive shape for some $\ell\ge1$. If $d\psi$ has pole at most $h$ and $\ell\ge h$, the derivative identity gives $f\mid G(f)$. Subtracting $G(f)E/(Df)$ from $G$ is polynomial, leaves $\psi$ unchanged and makes $G(f)=0$. The Koszul complex for the $f_i$ then gives $\iota_G V=df\wedge\theta$ with $\theta$ polynomial, homogeneous of weight $(\ell-1)D$. For $\ell>1$ use
$$
\frac{df\wedge\theta}{f^\ell}
=\frac1{\ell-1}\left(
 \frac{d\theta}{f^{\ell-1}}-d\!\left(\frac{\theta}{f^{\ell-1}}\right)\right).
$$
Contracting with $E$, the second term is exact by the weight-zero Cartan identity, so $d\psi$ has a primitive of pole at most $\ell-1$. At $\ell=1$, the weight-zero polynomial $\theta$ is either zero or, for $a=1$, constant. The resulting primitive has zero derivative. For a primitive of pole $\ell<h$, the derivative identity puts the numerator of $d\psi$ at pole $h$ in $J$. The numerator also lies in $J$ when the remaining derivative is zero. In forming the common denominator, terms of lower pole acquire a factor of $f\in J$. A relation among chosen classes at its highest pole would therefore give a relation among $B_h$ in the Jacobian quotient. This is impossible unless all the coefficients at that pole vanish. The same argument identifies the associated pole-graded piece over $K$ with $(S_K/J_K)_{hD-\sigma}$.

For the ordinary projective weights and the normalized weights $(1,\ldots,1,w)$ with $a\ge2$, the Batyrev–Cox lattice of rays is $\mathbb Z^{a+1}/\mathbb Z(w_0,\ldots,w_a)$ and the coordinate images are primitive. In the weighted case, after eliminating one weight-one coordinate, every remaining coordinate image is a basis vector, and the eliminated one has a coefficient of absolute value one on another weight-one coordinate. The signed maximal minors of the ray matrix give the primitive weight relation. Consequently the Batyrev–Cox volume form is $\Omega_w$ up to orientation sign. Over characteristic zero the quotient-chart forms used here are their orbifold forms. In their notation, $d_{\mathrm{BC}}=a$, $\beta=D$, $\beta_0=\sigma$, and pole $h$ contributes to $\operatorname{Gr}_F^{a-h+1}H^a(\mathcal U_K)$ and, after residue, to primitive type $(a-h,h-1)$ in characteristic-zero Hodge notation. This is the grading in Theorems 10.6 and 10.13 and Remark 10.14. For this grading comparison, take the subfield of $K$ generated over $\mathbb Q$ by the coefficients of $f$ and embed it in $\mathbb C$. The pole filtration, the form-degree filtration of the logarithmic Čech complex, and the residue maps commute with field extension. This follows by exactness of scalar extension on chart modules, their invariants, and the resulting images in cohomology. Faithful field extension thus transports the grading statement to $K$. The $R$-lattice calculation is supplied by the integral reductions above. [Batyrev–Cox, §9 and §10](https://arxiv.org/pdf/alg-geom/9306011)

### The primitive summand and the double cover

For ordinary projective space all weights are one, so $\sigma=a+1$, the numerator degrees are $hD-(a+1)$, and $a$ is the usual terminal pole. The representative bound recovers Costa's Theorem A.1. With $p\ge a$ and $p\nmid D$ the coordinate argument uses precisely the units $1,\ldots,a-1$, giving the same conclusion as Corollary A.3 in its stated range $p>a$ and also at $p=a$ if the other hypotheses hold. The linear ordinary hypersurface, if included, has zero complement cohomology in positive degrees and a zero lattice. [Costa, Appendix A](https://files.mathagents.org/edgar-costa/9de5868af5ca319593bf36f43baea9c512b143af/docs/notes/appendix-pole-denominators.html)

For the double cover take $a=n+1$, $n\ge1$, $z=(x_0,\ldots,x_n,y)$ of weights $(1,\ldots,1,w)$, and $f=y^2-F(x)$ of degree $D=2w$. Assume $p\nmid 2w$ and that the branch hypersurface of the reduction of $F$ is smooth. The weighted vertex is disjoint from $\mathcal Y$, which on the charts $x_i\ne0$ is the usual smooth double cover with transverse equation. Where $y\ne0$ the $y$-derivative is a unit locally, and where $y=0$ the branch is smooth. Smoothness of the reduction and the absence of generic critical points follow also from the proper projective critical locus of the branch, using the unit-degree Euler identity. The algebraic double cover is finite flat of degree two over $\mathbf P^n_R$ on the $x_i$ charts. Its divisor Jacobian ring is
$$
S/J=R[x_0,\ldots,x_n]/(\partial_{x_0}F,\ldots,\partial_{x_n}F).
$$
Indeed $2y=0$ in the quotient and $2$ is a unit. Thus the Batyrev–Cox representatives can be chosen with numerators in the $x_i$ alone, of degree $2wh-(n+1+w)$ at $1\le h\le n+1$. Each is anti-invariant for the involution $y\mapsto-y$ since $\Omega_w$ changes sign and $f$ and the chosen numerators are fixed.

For the generic fiber, the logarithmic complex computes the complement cohomology. The inclusion into the meromorphic complex is a quasi-isomorphism in characteristic zero. A cocycle in the quotient by logarithmic forms has logarithmic differential, so the local principal-part integration makes it exact modulo logarithmic forms. This applies also in degree zero by the function calculation. The resulting residue sequence identifies $H^a(\mathcal U_K)$, since the ambient restriction is zero, with the kernel of the Gysin map $H^{a-1}_{\mathrm{dR}}(\mathcal Y_K)\to H^{a+1}_{\mathrm{dR}}(\mathcal P_K)$. The Batyrev–Cox primitive group is the quotient of $H^{a-1}(\mathcal Y_K)$ by the restricted ambient classes. For even $a$ the two surrounding ambient groups in degrees $a-1$ and $a+1$ vanish. For odd $a$, the residue boundary sends $1$ to the divisor class $\pm D h$, as seen by taking differences of the local $dt/t$ lifts. On the restricted ambient line the boundary multiplies this class by $h^{(a-1)/2}$, giving $\pm D h^{(a+1)/2}$ and hence an isomorphism onto the ambient line in degree $a+1$. This calculation also explains why the ambient term in Batyrev–Cox Proposition 10.11 disappears for these weighted projective spaces. Thus in either parity the kernel maps isomorphically to their primitive quotient. In cohomology theories with Tate twists, the residue carries the usual divisor twist. Here it is the algebraic de Rham map normalized by $\operatorname{Res}(dt/t)=1$. [Batyrev–Cox, Proposition 10.11 and Remark 10.14](https://arxiv.org/pdf/alg-geom/9306011)

Since the whole displayed complement basis for the double cover is anti-invariant and the ambient cohomology is fixed by the involution, the primitive quotient is exactly the anti-invariant middle cohomology under residue. The same residue sequence over $R$ gives an isomorphism on anti-invariants from logarithmic hypercohomology in degree $a$ to $H^{a-1}_{\mathrm{dR}}(\mathcal Y/R)^-$, because the projector $(1-\iota^*)/2$ is integral and the ambient groups have zero anti-invariants. Taking images in the generic fiber proves the lattice assertion in the result record when $p\ge a$. The source and target comparison here uses de Rham residues with this normalization.

For this cover the exponent is
$$
e_{n+1}(m)=\sum_{j\ge1}\min\left(n,\left\lfloor\frac{m-1}{p^j}\right\rfloor\right),
\qquad m\ge1,\quad p\ge n+1,\quad p\nmid 2w.
$$
Here $m$ is the exponent of $f=y^2-F$ in a Batyrev–Cox representative. The frontend's odd power $2h-1$ is a separate convention. The scope of this report ends at the Batyrev–Cox lattice.

## Precision use and checks

To evaluate $e_a(m)$ in integer arithmetic, start with $q_0=m-1$ and repeatedly take $q_{j+1}=\lfloor q_j/p\rfloor$. Sum $\min(a-1,q_j)$ for $j\ge1$ until $q_j=0$. The function is nondecreasing in $m$ and, for $m\ge2$, is bounded by $(a-1)\lfloor\log_p(m-1)\rfloor$. This supplies a pointwise loss and a logarithmic envelope for an all-tail precision certificate. In the existing projective contract, the series precision $N_h$ counts retained terms and the working precision $M$ fixes the modulus $p^M$. The loss on a term must be applied at that term's actual pole and the omitted-tail condition must hold at every omitted index. The bound supplies only the Batyrev–Cox loss input for the double cover.

At the first pole $m=1$, the sum is empty and the first Jacobian differential degree lies strictly above the numerator degree. At the terminal pole $m=a$ the sum is zero under $p\ge a$. Reduction from that pole divides only by integers in $[1,a-1]$, an empty range for $a=1$. A zero dimension at either endpoint means that there is no basis block there. For $m\le ap$, the cap in each summand has no effect, so $e_a(m)=v_p((m-1)!)$. The first improvement over the factorial occurs at $m=ap+1$. If $p>a$, the factorial loss there is $a$ and $e_a(ap+1)=a-1$.

The following are small indexing and dimension checks. They do not enter the proof.

| Case | $a,p,D$ | Degrees at first through terminal pole | Jacobian dimensions | Some values of $e_a(m)$ |
| --- | --- | --- | --- | --- |
| Three points in $\mathbf P^1$ | $1,5,3$ | $1$ | $2$ | $e_1(m)=0$ for every $m$ |
| Plane quartic | $2,3,4$ | $1,5$ | $3,3$ | $e_2(1),e_2(2),e_2(4),e_2(7)=0,0,1,1$ |
| Double cover of $\mathbf P^1$ branched at four points | $2,3,4$ | $0,4$ | $1,1$ | $e_2(1),e_2(2),e_2(4),e_2(7)=0,0,1,1$ |
| Double sextic of $\mathbf P^2$ | $3,5,6$ | $0,6,12$ | $1,19,1$ | $e_3(1),e_3(3),e_3(11),e_3(16)=0,0,2,2$ |

For a double cover where the first gain over the factorial is attained, use $a=2$, $p=5$ and $f=y^2-x_0^6-x_1^6$ with weights $(1,1,3)$. At pole $11$ the numerator $x_0^{37}x_1^{24}$ has the required degree $61$. Reduce six times in $x_0$ and four in $x_1$, giving the pole-one numerator $x_0$. A step from pole $s$ reducing an $x_i$ exponent $u\ge6$ by six contributes $-(u-5)/(6(s-1))$. The total coefficient is
$$
\frac{\prod_{j=0}^{5}(2+6j)\prod_{j=0}^{3}(1+6j)}{6^{10}\,10!}.
$$
The numerator has $5$-valuation one (only the factor $20$), and the denominator has valuation two. The coordinate therefore has valuation $-1=-e_2(11)$, while $v_5(10!)=2$. Exact fraction arithmetic gives $22477/765275040$. A separate integer check compared the threshold sum to the maximum over subsets in 440 small cases and enumerated the monomials for the four examples in the table.

## Source pins

- Edgar Costa, Appendix A, Theorem A.1, Lemma A.2, Corollary A.3 and Example A.4. The pinned HTML in receipt directory double-cover-pole-bound.jiV9b9 has SHA-256 **a9c40f38efa9315fba99e72131b822fb558f2d2771714dcddb94fa9462066291**. [Pinned Appendix A](https://files.mathagents.org/edgar-costa/9de5868af5ca319593bf36f43baea9c512b143af/docs/notes/appendix-pole-denominators.html)
- Victor V. Batyrev and David A. Cox, *On the Hodge Structure of Projective Hypersurfaces in Toric Varieties*, arXiv:alg-geom/9306011v1, §5–6 and §9–10, particularly Theorems 9.7, 10.6 and 10.13, Proposition 10.11 and Remark 10.14. [ArXiv v1](https://arxiv.org/abs/alg-geom/9306011v1)
- DeRham.jl main inspected at **4aea2842b3ee5110c5ba12da31f7f6cb542c56a9**. Read docs/src/experimental/double_covers.md, src/frontends/DoubleCover.jl, src/precision/PrecisionEstimate.jl and src/quotients/CohomologyQuotient.jl. The historical path src/presentations/CohomologyPresentation.jl was read at the dr-k2j9j.7 landing commit **e061cd07f1b9378b8db80f50d587d81bed5d506c**. The dr-k2j9j epic and dr-k2j9j.7 establish the frontend conventions. The dr-eevm epic and current precision source establish the all-tail $N$ and working-modulus $M$ contract.
- Assignment and scope record dr-btg9j.1.
