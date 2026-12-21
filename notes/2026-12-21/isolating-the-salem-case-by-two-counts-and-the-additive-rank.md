# Isolating the Salem case by two counts and the additive rank

At an $m$-bit prime $p$ take $`y\in\mathbb F_p^\times`$ of order at least $m$. Write

```math
 B_t=\sum_{i=0}^{t-1}\{0,y^i\},\qquad S_t=\ln |B_t|,\qquad B=B_m,\qquad s=S_m/m.
```

Let $R$ be the dimension over $`\mathbb F_p`$ of the functions $`g:B\to\mathbb F_p`$ with $g(0)=0$ preserving every equality $a+b=c+d$ among elements of $B$. Form the number

```math
             T=R-\frac{2S_m-S_{2m}}{\ln m}.
```

To select the case of two conjugates off the unit circle we will use $`|T-2|\le1/2`$. More generally for a fixed integer $k\ge1$ the test is

```math
 \boxed{\displaystyle |T-2k|\le\tfrac12
 \quad\Longleftrightarrow\quad
 m^{2R-4k-1}\le \left(\frac{|B_m|^2}{|B_{2m}|}\right)^2
                                      \le m^{2R-4k+1}.}               \tag{1}
```

It needs just two cardinalities and linear algebra in the prime field. Here are the quantities we estimate on the selected inputs.

```math
 \begin{gathered}
 K=\ln\frac{|B+B|}{|B|},\qquad f_j=\ln\frac{|B+y^j B|}{|B|},
 \qquad r=1-1/m,
 \\ D=m\frac{\sum_{j=1}^m r^{j-1} f_j}{\sum_{j=1}^m j r^{j-1}}-f_m,
 \qquad f_m=S_{2m}-S_m .
 \end{gathered}
```

## Two ranges at every prime

Fix $\rho=(\ln2)/a$ with any sufficiently large integer $a$. Assume $s\le\rho$ and $m$ sufficiently large. All implicit constants below are absolute unless indicated.

**Theorem.** For a sufficiently small absolute $c>0$, whenever $K\le cm/\ln m$ there is a nontorsion algebraic unit $\beta$ reducing to $y$ of degree $d\le R$, with $H=\ln M(\beta)\le s$. Write $\nu$ for the number of conjugates on the unit circle, counting both members of every complex pair. Even before imposing (1),

```math
 \boxed{\begin{aligned}
    (R-d)\ln m+d\ln(2d)&\ll T\ln m,
       & 0\le R-\nu&\ll T,
    \\ K+D&\ll d\ln(2d),
       & D&\ge0 .
 \end{aligned}}                                                       \tag{2}
```

In particular, under (1) there are only two possibilities.

* If $K\le cm/\ln m$, then $K+D\ll k\ln m$ and, for fixed $k$,

```math
 \boxed{\displaystyle s\ge
      \left(\frac94-o(1)\right)
        \left(\frac{\ln\ln\ln m}{\ln\ln m}\right)^3.}                 \tag{3}
```

* Otherwise $K>cm/\ln m$ and $D\gg m/(\ln m)^2$.

Thus below any fixed coefficient less than $9/4$ in (3), the second alternative is forced. There are no exceptional primes in this claim.

## Exact meaning of the bounded values

As $m\to\infty$ on inputs satisfying (1) and $s\le\rho$, the set of limits of $s$ along sequences with **bounded** $D$ is exactly

```math
 \boxed{\displaystyle
 \{\,\ln M(\beta):\ \beta\text{ an algebraic unit},
          \ 0\lt\ln M(\beta)<\rho,\ d-\nu=2k\,\}.}                      \tag{4}
```

The same holds with bounded $K$. Each value is realized on a positive fraction of the primes at **every** sufficiently large bit length, with the fraction and starting length allowed to depend on the unit. At fixed $k$ and a fixed bound on $D$ or $K$, only finitely many minimal polynomials occur for large $m$.

For $k=1$ the right side consists exactly of logarithms of Salem numbers in this interval. Indeed the threshold excludes degree two by finiteness in bounded degree and bounded measure. A unit with a conjugate on the circle has a reciprocal minimal polynomial since conjugation gives the inverse of that conjugate. If just two conjugates lie off the circle, they must be real and reciprocal. Changing sign if needed, the expanding one is a Salem number and equals the measure.

Consequently a positive gap above one for Salem numbers is equivalent to divergence of the minimum $D$ on (1) for $k=1$ and $s\le\rho$ for some such $\rho$. An empty minimum counts as infinity. Divergence along an unbounded sequence of lengths after removing a vanishing proportion of primes at each length suffices. Indeed if a measure in (4) exists, the positive fraction realizing it prevents divergence. If none exists, any failure of divergence gives a bounded subsequence, on which $s$ has a converging subsequence. Bound (3) still tends to zero and leaves this assertion open.

## Recovering a unit from one doubling

We detail why the [lifting proof for the Freiman dimension](the-freiman-dimension-and-the-degree-at-small-abel-defect.md#why-the-rational-gcd-still-vanishes-at-this-prime) works under the stated condition on $K$. From its inequalities (1) and (4),

```math
        K\ge R\ln(3/2),\qquad D(f_m+D)\gg K^2.
```

Here $D\ge0$ by the [finite Tauberian inequality](an-integer-denominator-for-a-small-abel-average-at-double-length.md#a-finite-tauberian-inequality-for-subadditive-sequences). Since $`0\le f_j\le S_m`$ and $r^{m-1}\ge e^{-1}$, we have $`f_m+D\ll S_m\ll m`$. This proves the large-$`K`$ alternative.

For small $K$, let $q\cdot B$ denote a sum of $q$ copies. The digit estimate used in the same lifting proof gives

```math
 \ln|4m\cdot B_{2m}|\le 2S_m+8\lceil\log_2(4m+1)\rceil K
                                          <\ln p
```

by taking $\rho,c$ small enough. Therefore the saturation and polynomial Bézout argument there applies unchanged. Explicitly, the monic gcd of all nonzero rows of length $m$ with entries in $[-2,2]\cap\mathbb Z$ vanishing at $y$ has degree at most $R$ and vanishes at $y$. The rational span of the first $m$ shifts of those rows contains the gcd. Every integral point of that span vanishes at $y$, since otherwise reducing modulo a row basis would cover the field by a translate of $`4m\cdot B_{2m}`$. A nonzero binary difference exists, so the gcd has unit constant term.

Take an irreducible factor reducing to zero at $y$ and let $\beta$ be a root. Its degree satisfies $d\le R\le cm/(\ln(3/2)\ln m)$. If $\beta$ had order $q$, then $q\ge m$ and $`d=\varphi(q)\ge q/(1+\log_2 q)`$, impossible for small $c$. The binary and ternary partitions agree in both directions at length $m$ by construction. The [contracting volume bound and its converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $H\le s$. Now

```math
                      2mH+d\ln(4m)<\ln p .
```

The left side bounds the log absolute norm of every nonzero difference of two words of length at most $2m$ with digits from $`\{0,1,2\}`$. Such a norm cannot be divisible by $p$. All the counts used here thus agree with the counts at $\beta$.

## Why the degree becomes logarithmic

Write $P$ for the minimal polynomial. The [radial upper bound (2)](the-radial-contribution-and-the-largest-folded-minor.md#statements) with $m\ge d$ gives

```math
 \begin{aligned}
 S_m&\le mH+d\ln(1+m/d)+\tfrac12(d\ln d-\ln|\mathop{\mathrm{disc}}P|)
                            +O(d\ln(2+\ln d))
 \\ &\le mH+d\ln m-\tfrac12d\ln d+O(d\ln(2+\ln d)).
 \end{aligned}
```

Here we bounded each truncated radial length by $m$ and used the nonzero integral discriminant. By the [comparison of endpoint volumes (2)](two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#transfer-of-the-volume-ratio), $`f_m\ge mH-O(d)`$. Subtracting gives

```math
    T\ln m=R\ln m-S_m+f_m
         \ge (R-d)\ln m+\tfrac12d\ln d-O(d\ln(2+\ln d)).
```

By taking $\rho$ sufficiently small we may assume $d$ exceeds any fixed absolute constant. Indeed at bounded degree and measure the coefficients of $P$ are bounded, and each nontorsion unit has positive log measure. This absorbs the error into the degree term. Now the [uniform binary comparison (2)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives

```math
     (R-\nu)\ln m=T\ln m+O(d\ln(2d))\ll T\ln m .
```

For $0\le j\le m$, the mixed sumset at $\beta$ is contained in the ternary sums of length $m+j$. The upper bound of the same uniform count holds there with an extra $O(d)$, since the radii in the norm packing argument simply double. The binary lower bound at $m$ then gives

```math
     f_j\le jH+\nu\ln(1+j/m)+O(d\ln(2d))
           \le jH+O(d\ln(2d)),
```

where $`f_0=K`$. In the weighted average defining $D$ the linear part contributes exactly $mH$ before subtracting $`f_m`$, and the error contributes $O(d\ln(2d))$ since $\sum j r^{j-1}\gg m^2$. This proves (2).

Under (1), $d\ln(2d)\ll k\ln m$. On sequences with $s\to0$ we have $H\to0$ and $d\to\infty$. Apply the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) to obtain

```math
    s\ge H\ge\left(\frac94-o(1)\right)
                   \left(\frac{\ln\ln d}{\ln d}\right)^3 .
```

The expression involving $d$ is decreasing for large $d$, so $`d\ll_k\ln m`$ suffices for (3). Every sequence violating (3) would have $s\to0$.

## From bounded defect to fixed degree and back

Suppose (1) holds and $D$ stays bounded. The large-$`K`$ alternative is impossible. Thus $d-\nu\le R-\nu\ll k$. If the degree tends to infinity along a subsequence, eventually $\nu\ge d/2$. All these conjugates belong to the closed annulus of radii $e^{-1/m}$ and $e^{1/m}$. The [sliding basis cube bound (2)](sliding-a-basis-cube-through-the-two-binary-rows.md#a-bound-at-the-given-length) gives $D\gg d/\ln(2d)$, a contradiction. With bounded $K$ the degree bound follows already from $K\ge R\ln(3/2)$.

We can therefore pass to a fixed minimal polynomial. By the [integral binary relation theorem](the-integral-lattice-of-binary-differences-at-a-fixed-unit.md), $R=d$ for every sufficiently large $m$ at that polynomial. The uniform binary comparison now gives

```math
          T=d-\nu+O_\beta(1/\ln m),\qquad s\longrightarrow H .
```

Thus (1) forces the integer $d-\nu$ to equal $2k$. Also $`H<\rho`$, since the measure is an algebraic unit up to sign, being a product of conjugates, and $M(\beta)^a=2$ is impossible.

Conversely fix any unit from (4). Use the [positive fraction of primes with a large-order reduction](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). At every sufficiently large length there are such reductions with order greater than $\sqrt p$. The norm inequality above holds for each reduction since the unit is fixed. The same rank theorem gives $R=d$, so both limits in the last display hold and (1) is eventually satisfied. Also $s\le\rho$ eventually. The mixed upper bound and endpoint lower bound give bounded $K$ and $D$, proving (4).

The test can even use just the partition of binary words of length $m$ and the count at $2m$. Replace $R$ by the codimension over $`\mathbb F_p`$ of the span of the **single** binary differences with zero reading. This can only increase $R$, which preserves (2) since the increase in $T$ is identical. For a fixed unit the same integral relation theorem shows that this codimension also eventually equals $d$. The small-$`K`$ lifting argument continues to use the original rank internally, so (3) and (4) apply unchanged.

## Exact isolation at a single prime

For $k=1$ there is a stronger conclusion. Keep $K\le cm/\ln m$ and only the **upper** cutoff $T\le5/2$. Already at this prime, for every sufficiently large $m$,

```math
 \boxed{\displaystyle
    R=d,\qquad d-\nu=2,\qquad
    (T-2)\ln m\asymp d\ln(2d).}                                      \tag{5}
```

In particular the measure of the lift is a Salem number. The conclusion allows both $D$ and the degree to grow.

To prove this put $h=d-\nu$. By (2), $h=O(1)$ and $d\ln(2d)\ll\ln m$. Decrease $\rho$ once so $d$ exceeds the absolute bound on $h$. The minimal polynomial is reciprocal since it has a root on the unit circle. Thus $h$ is even and positive. Pair the roots off the circle by $z\leftrightarrow1/\bar z$.

We now keep the losses that were discarded in the radial upper bound. For each root $`z_i`$ set $`u_i=|\ln|z_i||`$ and

```math
       L_i=\ln\frac{m+d}{d+\min(m,1/u_i)}
```

with $1/0=+\infty$. Repeating the subtraction above gives

```math
 T\ln m\ge (R-d)\ln m+\tfrac12d\ln d+\sum_i L_i
                              -O(d\ln(2+\ln d)).                      \tag{6}
```

There are two useful lower bounds on the sum. First, at least one expanding root has $`u_i\ge H/d`$. The [degree bound](the-second-term-in-the-fourth-root-bound.md) implies $\ln(1/H)=O(\ln(2d))$. Thus this root and its partner contribute at least $2\ln m-O(\ln(2d))$ together.

Second, for the $h/2$ disjoint pairs, subtract one row of the Vandermonde matrix from the other in each pair. By the [row norm estimate](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) and $`|z_i-1/\bar z_i|=2\sinh u_i\ll u_i`$, Hadamard gives

```math
  1\le|\mathop{\mathrm{disc}}P|^{1/2}
       \le d^{d/2}(C d)^{h/2}e^{2dH}
                    \prod_{\text{one per pair}}u_i.
```

Here the determinant is on just the $d$ roots of $P$, because of reciprocity. It follows that $`\sum_{u_i>0}\ln(1/u_i)\le d\ln d+O(d+h\ln(2d))`$. Each such $`L_i`$ is at least $`\ln m-\ln(d+1)-\ln(1/u_i)`$ since $`u_i\le H<1`$. Therefore

```math
              \sum_i L_i\ge h\ln m-d\ln d-O(d+h\ln(2d)).
```

Average the two lower bounds in (6). The terms in $d\ln d$ cancel. Since $d\ln(2+\ln d)=o(\ln m)$ uniformly here, we get

```math
                 T\ge R-d+1+h/2-o(1).
```

The right side before the error is an integer at least two. The cutoff forces $R=d$ and $h=2$. Returning to the first lower bound alone in (6) gives $(T-2)\ln m\gg d\ln(2d)$ for sufficiently large $d$. The matching upper bound follows from the uniform binary comparison. This proves (5).

## A minimum using just ordinary sums and rank

Minimize $s$ at each bit length subject to $s\le\rho$, $K\le cm/\ln m$ and $T\le5/2$, with an empty minimum interpreted as infinity. Then

```math
 \boxed{\displaystyle
      \lim_{m\to\infty}\min s
     =\inf\{\ln\lambda:\lambda\ \text{Salem},\ 0\lt\ln\lambda<\rho\}.} \tag{7}
```

Indeed every retained input has $s\ge H$ with $e^H$ Salem by (5). Conversely each fixed Salem number in range gives inputs with $s$ tending to its logarithm at every sufficiently large length by the realization above. No exchange of a degree limit and a width limit is required.

Even $T\le 2+w(m)/\ln m$ gives the same limit for any $w(m)\to\infty$ with $w(m)\le(\ln m)/2$. Each fixed unit still eventually passes, while the degree on the retained inputs satisfies $d\ln(2d)\ll w(m)$ by (5). This explains why a slowly widening test can give a slowly decaying lower bound without providing a fixed positive gap.
