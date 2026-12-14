# How wide a six-term return must be for a small Mahler factor

Let a signed polynomial mean one whose nonzero coefficients are all $1$ or $-1$. Trim any initial monomial. Two consequences for the prime-field test in which $q+2$ is the minimum weight of a signed collision are as follows.

* Every nontorsion irreducible factor of a signed polynomial with at most five terms has logarithmic Mahler measure greater than $1/520$. Thus the $q=3$ stratum is empty for $1<T\le e^{1/520}$ at every sufficiently large prime.
* At $1<T\le 1+0.31/(70\cdot12!)$, a mark in the $q=4$ stratum requires a six-term relation $`X^m A\pm A^*`$, where $A$ is a signed trinomial of degree $D$, $`A^*(X)=X^D A(1/X)`$, and **$`m>4\cdot10^{15}D`$**. This applies to every minimum-weight relation that fits in the marked width. In particular its width must exceed $1+(4\cdot10^{15}+1)D$. A uniform positive gap for all larger ratios $m/D$ remains open. [Prime-field test and exact transfer](a-19-position-test-for-the-high-degree-mahler-count.md#each-fixed-alphabet-can-be-tested-separately) · [Six-term classification at this threshold](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md)

## A bound from the three highest terms

Let $W$ have $k\ge3$ signed terms, constant coefficient $\pm1$ and degree $N$. Let $D$ be the difference between the highest and the third highest exponent. For any monic irreducible noncyclotomic factor $f$, put $d=\deg f$ and $H=\ln M(f)$. All its roots are algebraic units. Whenever $0<H\le1/10$,

```math
 \frac{N}{D}\ge
 \frac{0.31(1-H)(1-3H)^2}
 {40\,k!\,H^2\ln(2e\sqrt{k-2}/H)}.                                    \tag{1}
```

The same bound holds for the width of the three lowest terms, by reversing $W$ and $f$. Thus it holds for the larger of the two end widths. No restrictions on internal gaps, repeated host factors, or exponent gcds are needed.

For every root $z$ of $W$ let $\ell_z=\max(0,\ln|z|)$. Count roots with multiplicity and put $U_W(u)=\sum_z\max(0,\ell_z-u/D)$ for $u\ge0$. After normalizing the leading sign, Jensen's identity on the circle of radius $r=e^{u/D}$ gives

```math
 U_W(u)=\frac1{2\pi}\int_{-\pi}^{\pi}\log|W(re^{it})|\,dt-N\log r.
```

Divide the polynomial inside the integral by $(re^{it})^N$. If $s$ is the drop to the second highest exponent, the two highest terms yield a binomial $B(t)=1\pm r^{-s}e^{-ist}$. The remainder has modulus at most $\epsilon=(k-2)e^{-u}$. The log mean of $|B|$ is zero, including $r=1$, by Jensen. For $0\le b\le1$ one has $|1-be^{it}|\ge |t|/\pi$ on $[-\pi,\pi]$. For $|t|\le\pi/2$ minimize the squared distance over $b$ to get the lower bound $|\sin t|$. On the rest of the interval the real part is at least one. Since $st$ modulo $2\pi$ is uniform, the triangle inequality gives

```math
 U_W(u)\le\int_0^1\log(1+\epsilon/v)\,dv
          \le 2\sqrt{k-2}\,e^{-u/2}.                                   \tag{2}
```

The last inequality uses $\log(1+x)\le\sqrt x$ for all $x\ge0$, obtained by integrating $1/(1+x)\le1/(2\sqrt x)$. Zeros of the binomial have measure zero and the displayed majorant is integrable.

Define $U_f$ using only the roots of the factor. It is bounded above by both $H$ and $U_W$. Integration of the two bounds, split at $u=2\log(2\sqrt{k-2}/H)$, gives

```math
 Q_f:=\sum_{f(z)=0}\ell_z^2
       =\frac2D\int_0^\infty U_f(u)\,du
       \le \frac{4H}{D}\ln(2e\sqrt{k-2}/H).                            \tag{3}
```

The disk-and-radial-slit inequality for a nontorsion irreducible unit gives $10dQ_f\ge(1-3H)^2$ at $H\le1/10$. Specifically, applying the integral-series capacity criterion to the conjugate squares and fourth powers yields $a(1-3H)-a^2/2\le5dQ_f$ for every $a>0$. Optimize at $a=1-3H$ in this range. If opposite roots occur, first write $f(X)=g(X^j)$ for the maximal dyadic substitution. The roots of $g$ have distinct squares, and $dQ_f=(d/j)Q_g$, $M(f)=M(g)$, so the same inequality descends. This argument uses neither the discriminant of the host nor an assumption that all its roots are simple. Independently, Dobrowolski's Lemma 1 gives $0.31d/(k!N)\le M(f)-1\le H/(1-H)$. Combining the two estimates with (3) proves (1). [Disk-and-slit derivation and dyadic reduction](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md#applying-the-integral-series-criterion) · [Dimitrov's integral-series criterion, §§2–5](https://arxiv.org/abs/1912.12545) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## Five and six terms

For $3\le k\le5$, at least one of the two end widths $D$ is at least $N/2$. Indeed the third site from below occurs at or beyond the third from above, counted by increasing exponent. Use that end in (1), so $N/D\le2$. Replacing $k$ by 5 weakens the bound. Its right side decreases with $H$ on $(0,1/10]$ because the numerator decreases while $H^2\ln(2e\sqrt{k-2}/H)$ increases. At $H=1/520$ the right side is strictly greater than two, giving the first claim. A two-term signed polynomial has only roots of unity. [Earlier five-term bound](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md)

In the residual six-term family the three exponents of the top trinomial span $D$ and the host has degree $N=m+D$ with $m>D$. In particular, writing $r=N/D\ge2$, an explicit square-root form valid for every such factor is

```math
                H>\frac{1}{2000\sqrt{r\log(2r)}}.                       \tag{4}
```

Only $H\le1/10$ needs checking. Set $L=\log(2r)>1$ and evaluate the increasing function $rH^2\ln(4e/H)$ at the right side of (4). There $\ln(4e/H)=\ln(8000e)+(\ln r+\ln L)/2<11L$. The result is at most $11/2000^2$, below the lower bound $0.31(0.9)(0.7)^2/28800$ given by (1). Formula (4) is uniform over the two trinomial exponents and all signs.

Use (1) itself for the small threshold, writing $h=0.31/(70\cdot12!)$. The prime-field test gives $H<\ln T\le\ln(1+h)<h$. The six-term classification makes the indicated top trinomial and its reversal necessary. Substituting $k=6$ and $H=h$ in (1), even the weaker estimate $\ln(4e/h)<30$ gives $N/D>4\cdot10^{15}+1$. This proves the claimed separation. These inequalities concern an individual factor even when the complementary factors absorb most of the host's measure.

The rational arithmetic for both thresholds is reproducible with standard Python. The positive exponential partial sum certifies $\ln(1040e\sqrt3)<17/2$ using $\sqrt3<26/15$. The second exponential comparison uses $e>8/3$.

```python
from fractions import Fraction as F
from math import factorial

c = F(31, 100)
h5 = F(1, 520)
assert F(26, 15)**2 > 3
assert sum(F(15, 2)**i / factorial(i) for i in range(30)) > 1040 * F(26, 15)
assert c*(1-h5)*(1-3*h5)**2 > 2 * 40 * factorial(5) * h5**2 * F(17, 2)

h6 = c / (70 * factorial(12))
assert F(8, 3)**29 > 4/h6
assert c*(1-h6)*(1-3*h6)**2 > (4*10**15 + 1) * 40 * factorial(6) * h6**2 * 30
assert F(11, 2000**2) < c * F(9, 10) * F(7, 10)**2 / (40 * factorial(6))
```
