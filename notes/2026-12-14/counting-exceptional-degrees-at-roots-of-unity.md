# Counting exceptional degrees at roots of unity

A degree below a chosen Mahler threshold leaves a singularity at **every root of unity of that degree** in one power series with computable nonnegative integer coefficients. This gives a numerical cutoff from the width of an arc, or from the leading polynomial of a differential equation for the series. At threshold $6/5$ the series can be evaluated exactly for a class of integral symmetric matrix realizations of unbounded size. The corresponding estimate for the full series remains open.

## A series built from integer determinants

Fix a rational $T>1$. At each even $d\ge8$ take the monic irreducible reciprocal integer polynomials $P$ of degree $d$ with constant term one, coefficient magnitudes at most $2^{d+1}$, and no quotient of distinct roots a root of unity. Take the empty list at every other degree. Write $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$ for the Gram determinant ratio of the coefficient vectors of the first $k$ shifts of $P$, with $\Delta_0=1$. Let $b_{d,j}$ be one if some polynomial on the degree list satisfies $R_{jd^2}(P)<T^2$, and zero otherwise. Define

```math
 F_T(z)=\sum_{d,j\ge1} b_{d,j}\binom j2 z^{dj}.
```

The coefficient of $z^n$ requires only the divisors $d$ of $n$, with $j=n/d$. It is at most $n^2\sum_{d\ge1}d^{-2}/2<n^2$, so the series converges for $|z|<1$. The ratios decrease to $M(P)^2$, where $M(P)$ is the product of $\max(1,|\alpha|)$ over the roots. Thus the ones in each row start at a single index, if they occur. Write $b_d=\lim_{j\to\infty}b_{d,j}$. This bit equals one exactly when the list contains a polynomial with $M(P)<T$. Equality with the threshold contributes zero. [Finite admissibility tests and proof of the ratio limit](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## The cutoff from the singularities

At every primitive $`m`$th root of unity $\zeta$ one has

```math
 \lim_{r\uparrow1}(1-r)^3F_T(r\zeta)
   =\sum_{m\mid d}\frac{b_d}{d^3}.
 \tag{1}
```

For fixed $d$ with $b_d=1$, its row differs from $z^{2d}/(1-z^d)^3$ by a polynomial. Its contribution to the limit is $d^{-3}$ when $\zeta^d=1$ and zero otherwise. The absolute value of each scaled row, at any angle, is bounded by

```math
  (1-r)^3\frac{r^{2d}}{(1-r^d)^3}
   \le \frac{r^{(d+3)/2}}{d^3}\le\frac1{d^3}.
```

Here $1+r+\cdots+r^{d-1}\ge d r^{(d-1)/2}$ by the arithmetic-geometric mean inequality. Dominated convergence proves (1) and gives zero at every irrational angle. The positive terms in (1) prevent cancellation at a root of unity. In fact $m^3$ times the limit lies below $1/4$ if $b_m=0$, and is at least one if $b_m=1$, since $\sum_{k\ge2}k^{-3}<1/4$.

* If $(1-r)^3F_T(re^{2\pi i\theta})\to0$ at every rational angle in one open arc of length $w$ **in turns**, every exceptional degree satisfies $d\le\lfloor1/w\rfloor$. For $d>1/w$ the spacing $1/d$ puts a $`d`$th root inside that arc. Holomorphic continuation across that arc suffices. For example, the arc $1/72<\theta<1/24$ gives $d\le36$ and avoids the known tenth and eighteenth roots. The zero limit at irrational angles alone holds for all choices of the determinant rows.
* Suppose a linear differential equation with polynomial coefficients for $F_T$ has nonzero leading polynomial $p(z)$. Every $`d`$th root for an exceptional degree is a singular point by (1), so it must be a zero of $p$. A solution extends through each ordinary point of the equation. This proves the effective cutoff $d\le\deg p$. In particular a verified recurrence for the coefficients can be converted to such an equation. A fitted recurrence needs an independent proof that it holds at every required index.
* At $T=6/5$, the exhaustive low-degree census gives only 10 and 18 through degree 55. Their root sets together contain 26 points. Adding any even $d\ge56$ raises the number of distinct points to at least 72. By inclusion-exclusion the new total is $26+d-\gcd(d,10)-\gcd(d,18)+\gcd(d,2)$. For $d\ge72$ the $`d`$th roots alone suffice, and among $56,58,\ldots,70$ the minimum is 72 at $d=60$. Thus a proved equation with $\deg p\le71$ would settle the catalogue at this threshold. [Published census](https://doi.org/10.1080/10586458.2008.10128872) · [Exact threshold checks](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

These criteria apply to every rational threshold. At one fixed threshold they can prove more than the existence of some positive gap. If the exceptional degrees are finite, $F_T$ is rational by the row formula. Its reduced denominator, normalized at zero, is exactly the least common multiple of $(1-z^d)^3$ over those degrees. Formula (1) preserves the leading coefficient at each triple pole, including shared poles. If the degrees are unbounded, their roots of unity are dense and (1) gives a natural boundary. Thus at $6/5$ the known degrees give denominator degree $78$, while any additional degree forces either a natural boundary or denominator degree at least $216$. A proved eventual constant-coefficient recurrence of order at most $215$ would therefore exhaust the catalogue. Establishing a recurrence or the required arc estimate for the unrestricted series is open.

## One interior sample per degree

The determinant gap itself can be tested with less boundary information. For each $m\ge4$ put $\delta=m^{-6}$ and define the real number

```math
 S_m=(m\delta)^3\mathop{\mathrm{Re}}F_T\!\left(e^{-\delta+2\pi i/m}\right).
```

There is a uniform separation

```math
 \begin{aligned}
 b_{m,1}=1 &\quad\Longrightarrow\quad S_m\ge e^{-2/m^5}-\frac1{2m^2}>\frac9{10},
 \\ b_m=0 &\quad\Longrightarrow\quad S_m<\frac14+\frac1{2m^2}.
 \end{aligned}
 \tag{2}
```

For $m\nmid d$, the sequence $a_j=b_{d,j}\binom j2 e^{-\delta dj}$ is nonnegative and unimodal, since the uncut binomial times the exponential is unimodal and the row cuts off only an initial segment. Its total variation, including the initial jump, is at most $2\max a_j\le 1/(\delta d)^2$, using $\sup_{u\ge0}u^2e^{-u}=4/e^2$. Summation by parts and $|1-e^{2\pi i d/m}|\ge4/m$ bound the absolute contribution of all these rows to $S_m$ by $m^4\delta\sum_{d\ge1}d^{-2}/4<1/(2m^2)$.

The rows $d=km$ contribute nonnegative real numbers at this sample. Each scaled row contributes at most $k^{-3}$ by $1-e^{-v}\ge ve^{-v/2}$. If $b_{m,1}=1$, the entire row $d=m$ contributes at least $e^{-2m\delta}$ by $1-e^{-v}\le v$. Removing this row leaves at most $\sum_{k\ge2}k^{-3}<1/4$ from all remaining multiples. This proves (2).

Consequently, an effective bound $S_m\le9/10$ for all even $m>D$ gives $R_{d^2}(P)\ge T^2$ above $D$. Taking the minimum with the finite list through $D$ gives a uniform margin. A polynomial with $M(P)$ just below $T$ may first pass the determinant test at a later index. The two implications in (2) deliberately distinguish that possibility. The estimate for rows other than $d=m$ is unconditional. Controlling the row $d=m$ at these samples for the full determinant list is still open.

There is also an unconditional saving of a whole power at every badly approximable angle. If $`\|n\theta\|\ge c/n`$ for all $n\ge1$, where $`\|\cdot\|`$ denotes distance to the nearest integer, the same summation by parts gives

```math
 |F_T(e^{-t+2\pi i\theta})|
 \le \frac{1}{4t^2}\sum_{d\ge1}\frac{1}{d^2\|d\theta\|}
 =O_c(t^{-2}).
```

On $D\le d<2D$ the points $d\theta$ modulo one are mutually separated by at least $c/(2D)$ and have at least that distance from zero. Ordering by distance to zero gives $`\sum 1/\|d\theta\|=O_c(D\log(2D))`$ on the block. Summing $\log(2D)/D$ at dyadic $D$ proves convergence. This estimate holds for every choice of monotone binary rows. Extending subcubic pointwise control to the rational angles of the specified arc is where the arithmetic of the determinants enters.

## An exact answer on an infinite class

For a symmetric integral $h$ by $h$ matrix $A$, let $R_A(X)=X^h\det((X+X^{-1})I-A)$. Restrict the source list to polynomials $P$ dividing some $R_A$ with $M(R_A/P)\le13/12$. At $T=6/5$ the resulting series is exactly

```math
 F^{\mathrm{mat}}_{6/5}(z)=
 \frac{z^{20}}{(1-z^{10})^3}
 +\frac{z^{36}}{(1-z^{18})^3}-z^{36}.
 \tag{3}
```

Indeed, if $M(P)<6/5$, multiplicativity gives $M(R_A)<13/10$. An indecomposable block containing $P$ is noncyclotomic and also has measure less than $13/10$. McKee and Smyth classify every such block. The largest in their Table 2 has 14 rows, so $\deg P\le28$ independently of $h$. The low-degree census leaves just the degree-ten polynomial $L$, the degree-eighteen polynomial $S$, and their reflections $L(-X),S(-X)$. [McKee and Smyth, Theorem 4 and Table 2](https://arxiv.org/pdf/0907.0371#page=5) · [Census and the two polynomials](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

Both degrees occur. For $L$, use the adjacency matrix of the graph with edges $12,23,34,45,53$ and diagonal entry $-1$ at vertex five. For $S$, use the tree with three arms of edge lengths $1,2,5$ and diagonal entry $+1$ at the tip of the longest arm. All other diagonal entries are zero and all edges have weight one. Their trace characteristic polynomials, respectively, are

```math
 Y^5+Y^4-5Y^3-5Y^2+4Y+3,\qquad
 Y^9-Y^8-8Y^7+7Y^6+20Y^5-14Y^4-17Y^3+8Y^2+4Y-1.
```

Substitution gives $L$ and $S$ exactly, and negating the matrices realizes their reflections. The integer determinant tests first pass at $j=2$ in degree ten and $j=3$ in degree eighteen. The degree bit counts sign partners together. Summing $\binom j2 z^{dj}$ after these two starting indices gives (3). The actual last degree below threshold in this class is **18**. Its defining representation requires real conjugate traces, since each $\alpha+\alpha^{-1}$ is an eigenvalue of a real symmetric matrix. Even for candidates with real traces, the complementary measure bound is a separate hypothesis. [Exact Gram comparisons at both degrees](verify_pisot_shift_minimum.gp)
