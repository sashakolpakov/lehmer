# An explicit all-prime bound for ordinary binary words

Let $p$ be a prime, let $x$ be a nonzero residue modulo $p$, and choose $N$ independent fair bits $B_i$. Write $Y_N(x)$ for the number of possible values of their sum $Z_N=\sum_{i=0}^{N-1}B_ix^i$ modulo $p$, and $L_N(x)=-\log\max_y\Pr(Z_N=y)$. All logarithms are natural except $\log_2$. Put $`m=\min\{N,\lceil\log_2 p\rceil,\mathop{\mathrm{ord}}_p(x)\}`$. For every $N\ge1$,

~~~math
 \log Y_N(x)>\frac{\min\{m,\,3{,}000{,}000{,}000{,}000{,}000\}}{2002},
 \qquad
 L_N(x)>\frac{\min\{m,\,1{,}450{,}000{,}000{,}000{,}000\}}{2002}.       \tag{1}
~~~

In particular at the natural width $N=\lceil\log_2 p\rceil$ and order at least $N$, every such multiplier has more than $\exp(N/2002)$ distinct ordinary subset sums through three quadrillion bits. Beyond this range (1) gives a fixed lower bound. A positive exponential rate for all natural widths remains open. Older all-prime estimates give a rate of order $(\log\log N/\log N)^3$ for sufficiently large natural widths. [Asymptotic largest-atom estimate](../../research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

## Transfer from a short collision

It suffices to prove each inequality at width $n$ up to its stated ceiling, assuming $p>2^{n-1}$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. For larger $N$, adding independent bits can only decrease the largest atom and increase the support. For $n<256$, the first fair bit gives $L_n\ge\log 2>n/2002$. Also $\log Y_n\ge L_n$.

Suppose, towards a contradiction in either inequality, that $L_n\le n/2002$. Set $j=\lfloor L_n/\log 2\rfloor$. If the first $j+1$ bits took distinct values, their largest atom would be $2^{-(j+1)}<\exp(-L_n)$, which would persist as an upper bound after adding the remaining bits. Thus some nonzero difference of two such binary words vanishes at $x$. Strip its initial power of $T$ and choose its sign to obtain a monic polynomial $W$ of degree at most $j$, with constant term $\pm1$ and all coefficients in $`\{-1,0,1\}`$. At least one of its monic irreducible factors $F\in\mathbb Z[T]$ has $F(x)=0\pmod p$. Put $d=\deg F\le j$ and let $\alpha$ be a complex root of $F$.

The algebraic unit $\alpha$ is nontorsion. Indeed, if $F=\Phi_q$, then $q\le2\varphi(q)^2\le2j^2$. The first inequality follows by multiplying $\varphi(\ell^a)^2/\ell^a$ over the prime powers exactly dividing $q$. Each factor is at least one except for $2^1$, which gives $1/2$. For the $r$ distinct prime factors $\ell_i$ in increasing order, $\ell_i\ge i+1$ gives $q/\varphi(q)\le\prod_{i=1}^r(i+1)/i=r+1\le1+\log_2 q$. Here $n\le3\cdot10^{15}<2^{52}$, so $q<2^{105}$ and $q<106j<n$. Divisibility of $T^q-1$ by $F$ would imply $x^q=1\pmod p$, contrary to the order hypothesis.

Write $M=M(F)=\prod_{F(\beta)=0}\max(1,|\beta|)$. Multiplicativity, Jensen's inequality and Parseval give $`M\le M(W)\le\|W\|_2\le\sqrt{j+1}<2^{26}`$. At any width $w\le n$, a signed word difference $V$ coprime to $F$ has

~~~math
 0<|\mathop{\mathrm{Res}}(F,V)|=\prod_{F(\beta)=0}|V(\beta)|
       \le w^d M^{w-1}.
~~~

If this upper bound is less than $p$, the whole binary partition at width $w$ is identical at $x$ and $\alpha$. A collision at $x$ forces $p$ to divide the resultant, and a collision at $\alpha$ gives divisibility by $F$ over the integers. Under the assumed atom bound,
$d\log n\le52n/2002<n/8$, so $n^d<2^{n/4}$.

- If $M\le\sqrt2$, use $w=n$. The norm bound is less than $2^{3n/4}<p$.
- If $M>\sqrt2$, take $w=\lfloor n/64\rfloor$. The bound is less than $2^{n/4+26n/64}<p$. The finite native atom inequality gives $L_n(x)\ge L_w(\alpha)\ge w(1-M^{-2})/2>w/4\ge n/512$. This contradicts the assumed atom bound.

The native inequality used here holds at every width. The last Gram ratio $R_w$ is at least $M^2$ by Jensen and Parseval. The finite atom estimate is $L_w(\alpha)\ge w\psi(\sqrt{1-1/R_w})$, with $\psi(0)=\psi'(0)=0$ and $\psi''(u)=1/(1-u^2)\ge1$. [Finite native determinant and atom bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

## The height bound through degree 152 billion

For every nontorsion algebraic unit of degree $2\le d\le D=152{,}000{,}000{,}000$, one has $M^2>1001/1000$. Voutier gives $2\log M>4/(\log(3d))^3$ and $2\log M>\tfrac12(\log\log d/\log d)^3$. The first bound suffices for $d<32$. For $32\le d\le D$, the number $t=\log d$ lies between $\mathrm e$ and $103/4$. On that interval $\log t/t$ decreases. Since $\log(103/4)>649/200$, the second bound gives $2\log M>(649/5150)^3/2>1/1000>\log(1001/1000)$. No nontorsion unit has degree one. Exact arithmetic for the endpoints appears below. [Voutier's theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3) · [Earlier 150-billion cutoff](a-finite-stopping-rule-from-the-first-failing-degree.md#how-small-a-positive-value-must-be)

In the remaining transfer case $M\le\sqrt2$, the full partition agrees at $x$ and $\alpha$. If $d\le D$, the native inequality gives $L_n(x)>n(1-1000/1001)/2=n/2002$. It remains to handle $d>D$. With $u=n/d$ the short collision gives $u\ge2002\log2>1000$.

## Many distinct sums from consecutive bases

Every $d$ consecutive powers of $\alpha$ form a rational basis of $\mathbb Q(\alpha)$. There are $k=\lfloor u\rfloor$ disjoint bases among the first $n$ powers, and their subset sums have at least $(1+k)^d$ possible values. To see this, the number of distinct sums of a vector list over the rationals is at least the number of its linearly independent sublists. Induct on the list length. On adjoining a nonzero vector $v$, each occupied fiber of the quotient by its line gains at least one sum, as its finite subset cannot be invariant under translation by $v$. The projected list counts the independent sublists that can accompany $v$. A zero vector can be deleted. Among the disjoint bases, every independent ordered $i$-tuple has at least $k(d-i)$ possible extensions. Multiplying these counts, dividing by the factorial and summing over tuple lengths gives $(1+k)^d$. [Basis count on prime-field lifts](../2026-12-11/the-rank-of-binary-relations-for-consecutive-powers-in-a-prime-field.md)

In the support range, $u<3\cdot10^{15}/D<19737$. Since $\log u/u$ decreases for $u>\mathrm e$,

~~~math
 \frac{\log Y_n(x)}n
 \ge\frac{\log(1+\lfloor u\rfloor)}u
 \ge\frac{\log u}u
 >\frac{\log 19737}{19737}>\frac1{2002}.
~~~

This excludes $\log Y_n(x)\le n/2002$, which would imply the small-atom-exponent hypothesis used above.

## The largest atom from consecutive bases

In the atom range, $u<1.45\cdot10^{15}/D<9540$. Take $2h$ consecutive disjoint blocks of $d$ powers, with $h=\lfloor u/2\rfloor$. Identify $\mathbb Z[\alpha]$ with $\mathbb Z^d$ in power-basis coordinates. Every block is an integer basis because multiplication by the unit $\alpha$ is unimodular. Fourier inversion on the dual torus bounds the largest atom by the integral of the absolute value of the characteristic function. Discard the remaining bits, and apply Hölder with exponent $2h$ to each block. The unimodular change of variables for a block turns its $2h$-moment into a product of $d$ one-variable integrals. Thus

~~~math
 \exp(-L_n(x))\le
 \left(\int_0^1|\cos(\pi t)|^{2h}\,dt\right)^d
 =\left(4^{-h}\binom{2h}{h}\right)^d\le(3h+1)^{-d/2}.
~~~

The last inequality follows by induction from
$(2h+1)^2(3h+4)\le4(h+1)^2(3h+1)$. Since $u>1000$, one has $3h+1\ge3u/2-2\ge149u/100$. The function $\log(149u/100)/u$ is decreasing here. Consequently

~~~math
 \frac{L_n(x)}n\ge\frac{\log(149u/100)}{2u}
 >\frac{\log(149\cdot9540/100)}{2\cdot9540}>\frac1{2002}.
~~~

This completes (1).

## Exact numerical checks

The following rational comparisons certify the numerical endpoints. The bound $\mathrm e<2719/1000$ follows by summing its exponential series and bounding the tail geometrically.

```python
from fractions import Fraction as Q
from math import factorial

e_upper = Q(2719, 1000)
assert sum(Q(1, factorial(k)) for k in range(8)) + Q(9, 8*factorial(8)) < e_upper
assert sum(Q(103, 4)**k / factorial(k) for k in range(61)) > 152_000_000_000
assert e_upper**649 < Q(103, 4)**200
assert Q(649, 5150)**3 / 2 > Q(1, 1000)

assert Q(19737, 2002) < Q(987, 100)
assert e_upper**987 < 19737**100
assert Q(9540, 1001) < Q(191, 20)
assert e_upper**191 < 14200**20
assert 14200 < Q(149, 100)*9540
```

For example, at $p=31$, $x=3$ has order $30$ and its five bits have $24$ endpoints with largest atom $3/32$. At $p=127$ the same $x$ has order $126$ and its seven bits have $94$ endpoints with largest atom $3/128$. These counts follow by starting with mass $c_0(0)=1$ and iterating $c_{i+1}(y)=c_i(y)+c_i(y-x^i)$ on the residues.
