# When reducibility decides the critical Gram test for seven-term words

Put $B(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y$, $F_n=B(X,X^n)$ and $L=M(B)=1.255433866\ldots$, the Mahler measure on the two-torus. Let $C_n$ be $F_n$ with its cyclotomic factors removed. For a monic polynomial $P$ of degree $d$, write $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$ for the ratio of successive Gram determinants of its coefficient shifts, and $R(P)=R_{d^2}(P)$. The following equivalences hold at every sufficiently large $n$.

* $C_n$ is reducible over $\mathbb Q$.
* Some noncyclotomic irreducible factor $P$ of $F_n$ has $R(P)\le L^2$.
* Some such factor has $R(P)<(9/8)^2$.

In fact the whole $C_n$ always has $R(C_n)>L^2$ eventually. If $C_n$ splits, every one of its irreducible factors has $\sqrt{R(P)}<5/4$ eventually. Thus at the critical threshold either every individual factor passes the upper-bound test or none does. For the intermediate threshold $36/25$, existence of even one factor passing is likewise equivalent to reducibility. The eventual reducibility pattern of $C_n$ is open. [Boyd and Mossinghoff, *Small Limit Points of Mahler's Measure*](https://doi.org/10.1080/10586458.2005.10128936) · [Factor-degree estimates and cyclotomic list](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md)

## The finite-index correction changes the outcome at the limit

The specialization has $\log M(F_n)=\log L+O(n^{-3/2})$. In fact the difference is negative with magnitude at least a fixed multiple of $n^{-3/2}$ on a positive-density subset of the indices, and positive with the same lower bound on another. Removing cyclotomics preserves the measure. Their only possible irreducible factors are $\Phi_7,\Phi_{12},\Phi_{30}$, each simple, so $d_n=\deg C_n=2n+O(1)$. [Signed oscillation of the specialization](../2026-12-13/oscillation-at-the-seven-term-mahler-limit.md) · [Cyclotomic and multiplicity checks](../../research/lehmer-mahler-measure/verify_boyd_cyclotomic_factors.gp)

At $X=e^{i\theta}$, after a monomial is removed the seven-term word equals

```math
           1+2\cos\theta+4\cos(\theta/2)\cos((n+1/2)\theta).
```

For $|\theta|\le\pi/2$ the ratio of the first two terms together to $4\cos(\theta/2)$ is $\cos(\theta/2)-1/(4\cos(\theta/2))$, strictly between zero and one. At consecutive points $\theta=j\pi/(n+1/2)$ in this interval the signs alternate. This gives at least $n-1$ distinct circle roots, of which at most $6+4+8=18$ disappear on division. Write $s_n\ge n-19$ for the number of distinct circle roots retained.

The projection estimate for $s$ circle roots of a polynomial of degree $d$ gives, at $N=k+d-1$,

```math
       \log\sqrt{R_k(P)}-\log M(P)
          \ge -\tfrac12\log(1-s/(2N+1))\ge\frac{s}{2(2N+1)} .
```

The estimate is uniform in all root spacings. At $P=C_n$ and $k=d_n^2$ the surplus is at least a fixed positive constant times $1/n$. Consequently $\log\sqrt{R(C_n)}\ge \log L+c/n$ for some $c>0$ and all sufficiently large $n$, including every large index where $M(C_n)<L$. [Circle-root projection bound and proof](the-critical-determinant-degree-cutoff-for-pisot-shifts.md#the-contribution-of-one-root-on-the-circle)

## Testing the individual factors

If $C_n$ is irreducible, the preceding strict comparison handles its only factor. If it is reducible, one of its factors has $M(P)\le M(C_n)^{1/2}$ by multiplicativity. The factor degrees tend to infinity uniformly over the noncyclotomic factors. They are eventually reciprocal and have no root-of-unity quotient of distinct roots, so they occur on the original admissible list. For the bounded measures here the finite Gram error $\log\sqrt{R(P)}-\log M(P)=O(\log d/d)$ tends to zero uniformly. Thus the smallest factor measure supplies $\sqrt{R(P)}\le\sqrt L+o(1)<9/8$. This proves all three equivalences. The weaker numerical cutoff $6/5$ lies strictly between $9/8$ and $L$. [Own-degree error estimate](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Degrees and admissibility for these factors](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md#each-irreducible-factor-and-each-oriented-block-sees-both-arcs)

For the assertion about every factor, the uniform lower limit of the individual measures is greater than $L^{1/14}$. At each split index the complementary factor therefore has measure at least $L^{1/14}-o(1)$. This gives $\sqrt{R(P)}\le L^{13/14}+o(1)<5/4$ for each factor there. The rational enclosure below suffices for both comparisons. [Uniform factor lower bound](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md#the-limiting-degree-fraction)

No two different indices share a nontorsion root. At a common root $x$, the values $x^n,x^{n'}$ solve the same quadratic $B(x,Y)=0$. If they differ their product is $1/x$, and if they agree then $x^{n-n'}=1$. Both alternatives give torsion. Consequently infinitely many split indices are equivalent to infinitely many **distinct** admissible factors on this family passing the original $36/25$ determinant test. A single split at a small index has no bearing on that equivalence. [Defining quadratic and factorization data](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md)

There is also an obstruction to a uniform upper bound on two-row growth. At every fixed $T>L$, every large $C_n$ supplies admissible factors $P$ of growing degree $d$ with $R(P)<T^2$, since $M(P)\le M(C_n)$ and the own-degree error tends to zero. At every such $P$, the Abel quotient of the minimum two-row count by the one-row count has limit inferior at least $2^d$. Thus no degree-independent upper bound for that quotient exists on the full marked list at any $T>L$. At $T=L$ the presence of arbitrarily large marked degrees from this family is exactly the factorization question above. The smaller threshold $T=6/5$ is still open on the unrestricted list. [Abel quotient and degree cutoff](the-sharp-degree-cutoff-for-bounded-two-row-growth.md#why-the-error-has-a-larger-radius-of-convergence)

## How far the index can move before the signs return

The same computation works with a prescribed index $k_n$ on the entire cyclotomic-free polynomial. If $k_n=o(n^{5/2})$, the lower bound proportional to $n/(k_n+n)$ dominates the $O(n^{-3/2})$ oscillation. Hence $R_{k_n}(C_n)>L^2$ eventually. In the opposite direction assume $k_n/(n^{5/2}\log n)\to\infty$. For squarefree $P$ the complementary Gram bound at general $k$ gives

```math
 0\le \log\sqrt{R_k(P)}-\log M(P)
   \le \frac{(d-1)\log M(P)+(d/2)\log(k+d)}{k}.
```

The required $C_n$ are eventually squarefree. A repeated nontorsion root $x$ gives a common zero of $B$ and $XB_X+nYB_Y$ at $(x,x^n)$. The latter has zero constant coefficient and degree at most four, and cannot contain the absolutely irreducible $B$ of degree four as a factor. Bézout bounds $[\mathbb Q(x):\mathbb Q]$ by 16, excluded by the growing factor degrees. With $d_n=2n+O(1)$ the right side of the Gram bound is $o(n^{-3/2})$: the function $\log(k+d_n)/k$ decreases for $k\ge1$ at these degrees, and one may first compare at any fixed large multiple of $n^{5/2}\log n$. The two positive-density sets in the specialization estimate now have the respective strict signs for $R_{k_n}(C_n)-L^2$. In particular for $k_n=\lfloor n^a\rfloor$ the threshold exponent separating these two proved behaviors is $a=5/2$. These estimates leave the borderline scale undecided. [General Gram bound by complementary minors](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Positive-density sign margins](../2026-12-13/oscillation-at-the-seven-term-mahler-limit.md#restriction-to-the-circle-and-the-signs-of-the-error)

## A rational check of the thresholds

Here is a certificate for $6/5<L<81/64=(9/8)^2$. At a fixed first torus angle $\theta\in[-\pi,\pi]$, put $u=2\cos(\theta/2)$. After removing a phase, the Laurent polynomial in the second variable has equal leading and trailing coefficient $u$ and middle coefficient $u^2-1$. Jensen's formula and the zero mean of $\log u$ leave an excess $\mathop{\mathrm{arcosh}}((1-u^2)/(2u))$ for $0<u<\sqrt2-1$, zero otherwise. Integrating its level sets, the level $v>0$ occurs when $u\le \sqrt{1+\cosh^2v}-\cosh v$. Substituting $t=e^{-v}$ gives

```math
       \log L=\frac{2}{\pi}\int_0^1 \frac{\arcsin(t/D(t))}{t}\,dt,
       \qquad D(t)=1+t^2+\sqrt{1+6t^2+t^4}.
```

The largest arcsine argument is $(\sqrt2-1)/2<21/100$ by the level-set formula. On this interval $z\le\arcsin z\le41z/40$ by bounding its derivative. The function $D$ increases, so the right and left endpoint sums of $1/D$ give lower and upper bounds after these multipliers are applied. Using $3.14<\pi<22/7$, the following integer square roots and rational operations certify $11/50<\log L<117/500$. Now $\log(6/5)<1/5$, and $\log(81/64)>2(81/64-1)/(81/64+1)=34/145>117/500$. This also certifies $L^{13/14}<5/4$.

```python
from fractions import Fraction
from math import isqrt

n = 64

def inverse_denominator(i, upper_rounding):
    root = isqrt(n**4 + 6*n*n*i*i + i**4)
    return Fraction(n*n, n*n + i*i + root + upper_rounding)

lower = Fraction(7, 11*n) * sum(inverse_denominator(i, 1) for i in range(1, n+1))
upper = Fraction(100, 157*n) * Fraction(41, 40) * sum(inverse_denominator(i, 0) for i in range(n))
assert Fraction(11, 50) < lower < upper < Fraction(117, 500) < Fraction(34, 145)
assert Fraction(81, 64)**13 < Fraction(5, 4)**14
```
