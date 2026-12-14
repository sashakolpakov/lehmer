# How many multipliers have nearly maximal growth at several consecutive doublings

For a prime $p$, let $n=\lceil\log_2 p\rceil$ and let $Y_m(x)$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$ in $C_p$. For $J\ge1$ and $1<s<2$, count the individual multipliers

```math
 N_{J,s}(p)=\#\left\{x\in\mathbb F_p^\times:
 \mathop{\mathrm{ord}}_p(x)>\sqrt p,\quad
 Y_{2m}(x)>Y_m(x)^s\ \text{for every }m=n,2n,\ldots,2^{J-1}n\right\}.
```

The following finite condition is equivalent to a uniform bound $Y_a(x)\ge e^{c a}$ for some $c>0$ at all sufficiently large primes and all multipliers of order at least $n$, where $a=\lfloor\log_2 n\rfloor$. It suffices that there exist fixed $J\ge1$, $1<s<2$ and $D>0$ such that

```math
 \liminf_{X\to\infty}
 \Pr_{X\lt p\le2X}\big[N_{J,s}(p)>D\ln p\big]=0.                     \tag{1}
```

Here the prime is uniform in the indicated dyad. Under failure of the uniform rate, the liminf is positive for **every** choice of $J,s,D$. Indeed, write $T=2^{J-1}$. Given any $\delta>0$ and any prescribed positive $\eta(p)\to0$, one may count only the multipliers satisfying all three conditions

```math
 \mathop{\mathrm{ord}}_p(x)>p^{1/2+\eta(p)},\qquad
 Y_{2Tn}(x)\lt p^\delta,\qquad
 Y_{2m}(x)>Y_m(x)^s\quad\text{for every integer }n\le m\le Tn.
                                                                    \tag{2}
```

For these multipliers the lower dyadic proportion with count exceeding $D\ln p$ is at least

```math
   \exp\!\left[-\left(\frac2{\ln2}+o(1)\right)
                       (\ln D)\ln\ln D\right] \qquad(D\to\infty).       \tag{3}
```

First take the dyadic liminf at fixed $D$. The unit used to prove (3) is fixed as $D$ grows. Even unconditionally, (1) fails for $J=1,2$ at **every** $1<s<2$, and for $J=3$ at every $1<s\le1.0673$. The general fixed-$`J`$ criterion remains open. [Previous fixed-number-of-doublings test](how-much-the-number-of-subset-sums-must-drop-on-joining-consecutive-blocks.md#a-test-involving-only-a-fixed-number-of-ordinary-sumsets)

## A single unit controls every short power preimage

Let $\gamma$ be a nontorsion unit whose class is primitive modulo roots of unity in the unit group of $K=\mathbb Q(\gamma)$. For a root $\beta^b=\gamma$, put $e=[K(\beta):K]$. The relative norm gives $N(\beta)^b=\gamma^e$, so primitivity implies $b\mid e$ and hence $e=b$. Write $s_j=Y_j(\gamma)$, using equality in $K$, and $h=\lim_{j\to\infty}\ln(s_j)/j$. Submultiplicativity makes this limit the infimum. Some conjugate of $\gamma$ has modulus greater than one, and a fixed stride there gives distinct binary sums, so $h>0$. Counting native endpoints in the lattice of embeddings gives $h\le\ln M(\gamma)$.

At width $m=kb+r$, $0\le r<b$, splitting positions modulo $b$ in the basis $1,\beta,\ldots,\beta^{b-1}$ gives the exact native logarithm

```math
                V_{m,b}=(b-r)\ln s_k+r\ln s_{k+1}.
```

Given $u>0$, choose $k_0$ so that $h\le\ln s_j/j\le(1+u)h$ at every $j\ge k_0$. Fix $0<c<1/(k_0+1)$ and use all exponents $1\le b\le cn$. Then $mh\le V_{m,b}\le(1+u)mh$ for **every** $m\ge n$, uniformly over these exponents. Let $y$ range over the scalar roots of $P(y^b)=0$, where $P$ is the minimal polynomial of $\gamma$. For any fixed $T\ge1$, at all primes outside a set of dyadic proportion tending to zero,

```math
 \ln Y_m(y)=\min\{\ln p,V_{m,b}\}+O_{P,c,T}(\ln\ln p)
 \qquad(n\le m\le 2Tn) .                                               \tag{4}
```

This holds simultaneously at all the indicated $b,y,m$. In the reduction estimate proving (4), sample uniformly from the distinct native sums of each width. A difference of unequal values has nonzero norm with log at most $b\deg(P)\ln(2m)+m\ln M(\gamma)$. Summing the excess collision probability over prime-root pairs in the dyad and then applying Markov over all widths and exponents gives (4). This uses the uniform law on endpoint values to estimate the support size. [Exact power-class formula and simultaneous reduction estimate (4)](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md#exact-equalities-and-support-size-after-reduction)

It follows that if

```math
                      s<\min\left(2,\frac{\ln2}{T h}\right),              \tag{5}
```

then **all** these preimages satisfy the last inequality in (2), after taking $u$ sufficiently small. Indeed for $n\le m\le Tn$ the ratio of logarithms is at least

```math
 \frac{1}{1+u}\min\left(2,\frac{\ln p}{Tnh}\right)-o(1).
```

Use (4) for the numerator and the native upper bound $(1+u)mh$ for the denominator. Here $m h\gg_P\ln p$, making the error uniform. If $2T(1+u)h<\delta\ln2$, the native upper bound also proves $Y_{2Tn}(y)<p^\delta$ for large $p$.

## Counting distinct multipliers in each dyad

For the fixed unit and fixed $c>0$, the short-preimage count over all scalar reductions $z$ of $\gamma$ is the number of distinct $y$ with $y^b=z$ for some $1\le b\le cn$. Its lower dyadic tail at $Dn$ is positive for every fixed $D$, with the estimate (3). To recall how repetition is handled, fix a reduction $z$ of order $q>cn$. The root sets for different $b$ over this $z$ are disjoint. If a primorial $K_0$ divides $(p-1)/q$, then for every $t\mid K_0$ and every $b=tv\le cn$ with $(v,p-1)=1$, there are $t$ distinct roots. A Kummer splitting count and a sieve on $p-1$ give a lower dyadic proportion at least $1/(2L)$ with at least a constant times $`cn\,\tau(K_0)/\ln(2L)`$ roots, where $L=[\mathbb Q(\gamma):\mathbb Q]K_0\varphi(K_0)$. Taking the first $k$ primes in the primorial gives $\tau(K_0)=2^k$ and $\ln L=(2+o(1))k\ln k$. Choosing $k=(\ln D+O(\ln\ln D))/\ln2$ with a sufficiently large positive correction proves (3). Replacing $Dn$ by $D\ln p$ has no effect on the leading tail constant. [Counting distinct roots and lower dyadic tail](../2026-12-09/how-one-low-rank-source-forces-arbitrarily-large-logarithmic-packets.md#supplying-the-required-primes-and-the-binary-bound)

All scalar reductions of this fixed unit have order greater than $p^{1/2+\eta(p)}$ outside a set of dyadic proportion tending to zero. For completeness let $v=\max((\ln X)^{-1/3},\sup_{X<p\le2X}\eta(p))$. The product of the nonzero norms of $\gamma^j-1$ through $X^{1/2-v}$ excludes $o(X/\ln X)$ primes. An order between $X^{1/2-v}$ and $(2X)^{1/2+v}$ requires a divisor of $p-1$ in this interval. Ford's shifted-prime divisor estimate excludes another $o(X/\ln X)$ primes. Every preimage has order at least that of its $`b`$th power. Intersecting this condition and (4) with the counting event preserves its lower dyadic proportion for each fixed $D$. [Ford, Theorems 1(v) and 6](https://arxiv.org/pdf/math/0401223) · [Application to orders on a dyad](how-many-multipliers-pass-the-plastic-cutoff-at-almost-every-prime.md)

If uniform positive growth fails, nontorsion units of arbitrarily small log Mahler measure exist. From any such unit one can take a primitive class generator in its own field with no larger log Mahler measure, by dividing its class in the free part of the unit group by its content. The degree cannot increase, and the absolute height is divided by that content. Choose this unit so both (5) and the $p^\delta$ bound hold. This proves (2)–(3). Conversely uniform positive growth gives some $\xi>0$ such that on density-one primes every multiplier of order greater than $\sqrt p$ has $Y_n(x)\ge p^\xi$. If all $J$ comparisons exceed the exponent $s$, then $Y_{2^Jn}(x)>p^{\xi s^J}$. Choose $J$ with $\xi s^J>1$. This proves (1), even with zero exceptional multipliers on those primes. [Breuillard–Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

For the unconditional cases take a primitive generator extracted from the degree-ten Salem unit $\tau=1.176280818\ldots$. Then $h\le\ln\tau$. Since $4\ln\tau<\ln2$, (5) works through $T=2$ at every $s<2$. At $T=4$ it still works through $s=1.0673$ because $\ln2/(4\ln\tau)>1.0673$. For rational checks, its defining polynomial is negative at one and positive at $1176281/10^6$, with just one real root greater than one. The integer inequality $1176281^{10673}<2^{2500}10^{6\cdot10673}$ verifies the last strict margin. The same prime-count tail applies here, using the fixed support rate of the degree-ten example. [Degree-ten polynomial and Salem root](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)
