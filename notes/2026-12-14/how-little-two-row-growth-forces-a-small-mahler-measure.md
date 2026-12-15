# How little growth in two binary rows forces a small Mahler measure

For $z$ in a field, let $\Sigma_m(z)$ be the distinct sums of subsets of $1,z,\ldots,z^{m-1}$, including zero. At a prime $p$ put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have order at least $n$. Take $m=\lfloor a/5\rfloor\ge1$ and $B=\Sigma_m(x^5)$. Choose any $`j\in\{1,2,3,4\}`$. The two sets $B$ and $x^jB$ use only original positions, respectively at offsets zero and $j$ modulo five.

If

```math
                           |B+x^jB|^{500}\le |B|^{501},               \tag{1}
```

then the equality partition of the original powers lifts to a reciprocal nontorsion unit $\alpha$ with $1<M(\alpha)<23/20$, and $m\ge16379$. Consequently (1) is impossible at every eligible prime with $5\le a\le81894$. A proof that (1) never occurs at any sufficiently large eligible prime would imply $M(\alpha)>(5/4)^{1/5}$ for every nontorsion algebraic unit. On positive Salem numbers the two-row comparison itself has the exact threshold $2^{501/2500}$. The unrestricted prime comparison is open.

## An estimate uniform in the scalar and the degree

First let $\beta$ be a nontorsion algebraic unit, $B=\Sigma_m(\beta)$ and $c$ any nonzero scalar in a number field containing $\beta$. Define

```math
 u=\frac{\log|B|}{m},\qquad v=\frac1m\log\frac{|B+cB|}{|B|},
 \qquad M=M(\beta),\qquad \Theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}.
```

For any integer $s\ge1$, the $s$-fold sumset $sB$ satisfies

```math
 G_s(M):=\log\frac{\Theta(1/s)}{\Theta(M^2/s)}
   =\log M+\log\frac{\Theta(\pi^2s)}{\Theta(\pi^2s/M^2)}
   \ \le\ \frac{\log|sB|}{m}\ \le\ u+sv .                            \tag{2}
```

The lower bound follows from a Gaussian upper bound on the collision probability for $s$ independent fair words. The powers of their one-site Fourier factor are bounded by a periodic Gaussian. Integration leaves the coefficient lattice of multiples of the minimal polynomial. Its Gram–Schmidt lengths are at least $M$ by Jensen's inequality, which gives the theta quotient. The second expression for $G_s$ is Poisson summation. For the upper bound apply the Plünnecke inequality with base set $cB$ and summand $B$. The use of the scalar costs only the measured growth $v$. [Fourier calculation at each finite width](how-many-sums-of-several-binary-rows-survive-alignment.md#the-complementary-fourier-estimate-near-measure-two) · [Petridis, Plünnecke estimates](https://arxiv.org/abs/1101.3507)

For $s=2^j-1$, $j\ge2$, the upper bound improves to

```math
                      G_{2^j-1}(M)\le u+(4j-5)v.                     \tag{3}
```

To see this, $D_j=(2^j-1)B$ has digits from $0$ to $2^j-1$, so it equals the sum of the scalar dilates $2^i\cdot B$ for $0\le i<j$. Start with $D_2=3B$ and (2). To append the next dilate to a sum ending in $U$, write the current sum as $X+U$ and the next dilate as $V=2\cdot U$. Ruzsa's triangle inequality gives

```math
      |X+U+V|\le |X+U|\,\frac{|-U+U+V|}{|U|}.
```

Complementation of all bits makes $-U$ a translate of $U$. Also $2\cdot U\subseteq U+U$, so the numerator is at most $|4U|=|4B|$. Each additional plane thus costs a factor at most $e^{4mv}$ by (2). [Digit-plane argument for power rows](../2026-12-09/what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

For $0<\delta\le1$, choose the least $j\ge2$ with $2^j-1\ge\log(16/\delta)$. Then for every $c\ne0$ and every $m$,

```math
    M\ge2+\delta\quad\Longrightarrow\quad |B+cB|>|B|^{1+\epsilon},
    \qquad
    \epsilon=\frac{\log(1+\delta/4)}{(4j-5)\log2}.                   \tag{4}
```

Indeed $G_s$ increases with $M$ by its first expression. At $M_0=2+\delta$ one has $\exp(-\pi^2s/M_0^2)\le\delta/16$. The denominator in the Poisson expression is at most $1+2\delta/15$, and $M_0/(1+2\delta/15)>2+\delta/2$. Now apply (3) and $u\le\log2$. The margin in (4) is at least a constant times $\delta/(1+\log\log(16/\delta))$.

Two is the exact limiting threshold for a uniform assertion over **all** nonzero scalars. For $l\ge1$, the unique positive root $\beta_l>2$ of $X^l(X-2)-1$ satisfies $\beta_l-2=\beta_l^{-l}$. It is the sole exterior root. On the unit circle apply Rouché to $X^l(X-2)-t$, $0<t<1$, and let $t\uparrow1$. At $t=1$ a unit-circle root would have to be $1$, which fails the equation. Any monic factor with all roots strictly inside would have a nonzero integer constant of modulus less than one, so the polynomial is irreducible and $M(\beta_l)=\beta_l\to2$. All $2^m$ binary sums are distinct by comparison of the largest differing power to its predecessors. For $c=1$, each conjugate coordinate of a two-row word is bounded by $2m\max(1,|\sigma\beta_l|)^{m-1}$. The integral norm separates distinct words in boxes of fixed small side, giving $\log|B+B|\le m\log\beta_l+O_l(\log(2m))$. No one positive margin works throughout this sequence.

There is a finite-width relative estimate even when $u$ is small. If $0<\eta=v/u\le1/10$, set $j=\lceil\log_2(11+2\log(1/\eta))\rceil$. Then

```math
                   \frac{\log M}{u}
              \le \frac{1+(4j-5)\eta}{1-\eta}.
```

Indeed the two-row bound at exponent $5/4$ gives $M<263/100<3$ for these $\eta$. Put $s=2^j-1$. In the Poisson expression for $G_s(M)$ the logarithmic loss from $\log M$ is the integral over $0\le y\le\log M$ of $-2t\Theta'(t)/\Theta(t)$ with $t=\pi^2s e^{-2y}>s$. For $t\ge s\ge3$, the integrand is at most $8t e^{-t}\le8s e^{-s}$, since $\sum_{n\ge1}n^2e^{-3(n-1)}<2$. The choice $s\ge 10+2\log(1/\eta)$ gives $8s e^{-s}<\eta$. Apply (3) to finish. [Measure bound at exponent five fourths](../2026-12-13/a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md)

For a fixed $\beta$, there is also an exact criterion for zero gain in the exponential rate. Write $g=\lim_m m^{-1}\log|\Sigma_m(\beta)|$ and $g_c=\lim_m m^{-1}\log|\Sigma_m(\beta)+c\Sigma_m(\beta)|$. Both limits exist by concatenation. For $c\in\mathbb Q(\beta)^\times$ the embedding-box argument, after clearing the fixed denominator of $c$, gives $g\le g_c\le\log M$. If $g_c=g$, (2) gives $G_s(M)\le g$ for each $s$, and $G_s(M)\to\log M$. Conversely $g=\log M$ forces $g_c=g$ for every such scalar. For $c\notin\mathbb Q(\beta)$ all pairs are distinct and $g_c=2g$.

## The prime-field test at stride five

A failure in (1) gives a collision between distinct pairs of row values, since $|B|\ge2$. At width $a$ the signed-resultant bound transfers the entire partition to a nontorsion unit $\alpha$. A collision between distinct pairs expresses $\alpha^j$ as a quotient of differences from $\Sigma_m(\alpha^5)$. Since $j$ is coprime to five, Bézout gives $\mathbb Q(\alpha)=\mathbb Q(\alpha^5)$. Thus $M(\alpha^5)=M(\alpha)^5$ and their degrees agree. [Every-prime lifting and the two-row field equality](../2026-12-13/a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#keeping-just-two-of-the-residue-classes)

Use $s=3$ in (2) at $\beta=\alpha^5$, $c=\alpha^j$. Failure gives $G_3(M(\beta))\le(503/500)\log2$. But for $M_0=(23/20)^5$ one has $3\pi^2/M_0^2>29/4$ and $e^{29/4}>1400$, so $e^{G_3(M_0)}>M_0/(1+2/1399)>2^{503/500}$. This proves the strict measure cutoff. At other fixed gains, (4) gives the more general inverse bound $M(\alpha)<(2+\delta)^{1/5}$ at any failure with exponent $1+\epsilon(\delta)$.

Smyth's nonreciprocal bound exceeds $23/20$. Removing a common exponent gcd from the minimal polynomial preserves its Mahler measure, and the primitive degree census below $23/20$ forces the remaining degree, and hence the original degree $d$, to be at least 56. The first $\min(d,m)$ sites in one row form an independent cube. The discrete Brunn–Minkowski estimate for this cube gives $|B+\alpha^j B|\ge(3/2)^{\min(d,m)}|B|$. If $m\le d$ this contradicts (1) since $|B|\le2^m$. Otherwise $2^m\ge (3/2)^{500d}$ gives $m\ge16379$. [Primitive degree census](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169) · [Cube addition inequality](../2026-12-13/overlapping-primitive-returns-and-rank-at-a-two-class-failure.md#a-rank-bound-calculated-from-the-signed-returns-at-the-prime)

## What universal success at five would prove

Suppose a nontorsion unit has logarithmic measure at most $\log(5/4)/5$. As in the prime-field reduction, take the class norm over root-of-unity quotients to obtain a nontorsion unit $\alpha$ of no larger measure whose powers all generate its field. Put $h=5\log M(\alpha)\le\log(5/4)$, and $\beta=\alpha^5$. Write $g$ for its single binary row rate. Splitting an even width into its odd and even sites and using the two-row Fourier estimate at the prescribed scalars $1,\beta$ gives

```math
             g\ge \tfrac12 G_2(e^{2h})>\frac{500}{501}h .             \tag{5}
```

Here the power-field condition gives $M(\beta^2)=e^{2h}$. For the strict inequality, put $y=2h$ and $D(y)=\log\Theta(2\pi^2 e^{-2y})-\log\Theta(2\pi^2)$. Its derivative is $`2t\,\mathbb E_t[k^2]`$ at $t=2\pi^2e^{-2y}$ with weights proportional to $e^{-tk^2}$. Throughout this interval $t\ge2\pi^2(4/5)^4>8$. There $\mathbb E_t[k^2]<1/2$, by bounding the numerator by $2\sum_{k\ge1} k^2e^{-8k}$. Since $\mathop{\mathrm{Var}}_t(k^2)\ge\mathbb E_t[k^2](1-\mathbb E_t[k^2])$, the derivative of $t\mathbb E_t[k^2]$ in $t$ is negative. Thus $D$ is convex and $D(y)/y$ is bounded by its value at $y_0=2\log(5/4)$. At that endpoint $D(y_0)\le2/(e^8-1)<y_0/501$, using $y_0\ge2/5$. This proves (5).

Both rows together fit in $\Sigma_{5m}(\alpha)$ with $\log|\Sigma_{5m}(\alpha)|\le mh+O_\alpha(\log(2m))$. Equation (5) forces (1) for every sufficiently large native width. At completely splitting primes the signed partitions agree eventually by the norm bound $a^d M(\alpha)^a<p$. Each scalar reduction has order at least $n$ eventually, since for $j\le n$ the nonzero norm of $\alpha^j-1$ has absolute value at most $2^d M(\alpha)^j<p$. Thus the failures occur on a positive proportion of primes. In fact the proof gives simultaneous failures at all four offsets. It suffices that at least one offset passes at every eligible multiplier on a relative-density-one set of primes. [Class norm and transfer](../2026-12-13/a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#why-a-fixed-number-of-residue-classes-suffices)

For a positive Salem number $\alpha$, let $q=\alpha^5$. If $q>2^{501/500}$, the real two-row bound $|B+\alpha^j B|\ge\min(3,q)^m$ at every offset gives strict success at every native width. If $q<2^{501/500}$, the one-row exponential rate is $\log\min(2,q)$, by real interval coverage below two and separation above it, with the upper bound supplied by the conjugate lattice. The full word has rate at most $\log q$ per row site. Hence (1) holds at every sufficiently large native width and transfers to completely splitting primes as above. Equality of $q$ with the threshold would imply $\alpha^{2500}=2^{501}$, impossible for a unit. This identifies the Salem threshold without assuming where the smallest Salem number lies. [Real bound at arbitrary offsets](how-many-sums-survive-at-fixed-offsets-of-a-real-power.md) · [Two-row covering and separation](../2026-12-13/a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#keeping-just-two-of-the-residue-classes)

```python
from fractions import Fraction as F
from math import factorial

M = F(23, 20)**5
assert 3 * F(314, 100)**2 / M**2 > F(29, 4)
assert sum(F(29, 4)**j / factorial(j) for j in range(16)) > 1400
assert (M / (1 + F(2, 1399)))**500 > 2**503
assert 2**44378 < 3**28000 < 2**44379
assert 2 * F(314, 100)**2 * F(4, 5)**4 > 8
assert sum(F(8)**j / factorial(j) for j in range(16)) > 2700
```
